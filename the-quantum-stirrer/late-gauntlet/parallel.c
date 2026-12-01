/* The independent double-precision split step, with independent row batches on Apple CPUs. */
#include <Accelerate/Accelerate.h>
#include <dispatch/dispatch.h>
#include <math.h>
#include <stdlib.h>

typedef struct {
    int n, logn, parts;
    double dx, dt, g, u;
    double *tr, *ti, *kr, *ki;
    FFTSetupD *fft;
    dispatch_queue_t queue;
} Parallel;

typedef struct {
    Parallel *s;
    double *f, *p, *re, *im;
    double h;
    int transposed, inverse;
} Stage;

void parallel_close(Parallel *s) {
    if (!s) return;
    if (s->fft) {
        for (int i = 0; i < s->parts; ++i)
            if (s->fft[i]) vDSP_destroy_fftsetupD(s->fft[i]);
    }
    free(s->fft); free(s->tr); free(s->ti); free(s->kr); free(s->ki); free(s);
}

Parallel *parallel_create(int n, double dx, double dt, double u, double g, int parts) {
    if ((n & (n-1)) || n < 16 || parts < 1 || parts > n) return NULL;
    Parallel *s = calloc(1, sizeof(*s));
    if (!s) return NULL;
    s->n=n; s->dx=dx; s->dt=dt; s->u=u; s->g=g; s->parts=parts;
    while ((1 << s->logn) < n) ++s->logn;
    s->fft=calloc(parts,sizeof(*s->fft));
    size_t bytes=(size_t)n*n*sizeof(double);
    s->tr=malloc(bytes); s->ti=malloc(bytes); s->kr=malloc(bytes); s->ki=malloc(bytes);
    if (!s->fft || !s->tr || !s->ti || !s->kr || !s->ki) { parallel_close(s); return NULL; }
    for (int i=0; i<parts; ++i) {
        s->fft[i]=vDSP_create_fftsetupD(s->logn,kFFTRadix2);
        if (!s->fft[i]) { parallel_close(s); return NULL; }
    }
    s->queue=dispatch_get_global_queue(QOS_CLASS_USER_INITIATED,0);
    const double dk=2*M_PI/(n*dx), scale=1./((double)n*n);
    for (int j=0; j<n; ++j) for (int i=0; i<n; ++i) {
        double x=dk*(i<n/2 ? i : i-n), y=dk*(j<n/2 ? j : j-n);
        double theta=-.5*dt*(x*x+y*y);
        s->kr[j*n+i]=scale*cos(theta); s->ki[j*n+i]=scale*sin(theta);
    }
    return s;
}

static void kick_rows(void *arg, size_t part) {
    Stage *b=arg; Parallel *s=b->s;
    int n=s->n, first=(int)part*n/s->parts, last=((int)part+1)*n/s->parts;
    double ih=1/(s->dx*s->dx);
    for (int j=first; j<last; ++j) {
        int row=j*n, up=((j+1)&(n-1))*n, down=((j+n-1)&(n-1))*n;
        for (int i=0; i<n; ++i) {
            int k=row+i;
            double f=b->f[k], f2=f*f, a=b->re[k], z=b->im[k], rho=a*a+z*z;
            double lap=(b->f[row+((i+1)&(n-1))]+b->f[row+((i+n-1)&(n-1))]
                       +b->f[up+i]+b->f[down+i]-4*f)*ih;
            b->p[k]+=b->h*(lap+f*(-1+f2*(1-1.08*f2)-2*s->g*rho));
            double w=-b->h*(s->u*(rho-1)+s->g*f2), ww=w*w;
            /* In this range the omitted terms are smaller than 2e-20.
               Larger rotations retain the full library sine and cosine. */
            double sn=w*(1+ww*(-1./6+ww*(1./120-ww/5040)));
            double cs=1+ww*(-.5+ww*(1./24+ww*(-1./720+ww/40320)));
            if (fabs(w)>.02) { sn=sin(w); cs=cos(w); }
            b->re[k]=a*cs-z*sn;
            b->im[k]=a*sn+z*cs;
        }
    }
}

static void transform_rows(void *arg, size_t part) {
    Stage *b=arg; Parallel *s=b->s;
    int n=s->n, first=(int)part*n/s->parts, last=((int)part+1)*n/s->parts;
    double *re=b->transposed?s->tr:b->re, *im=b->transposed?s->ti:b->im;
    if (!b->transposed && !b->inverse)
        for (int k=first*n; k<last*n; ++k) b->f[k]+=s->dt*b->p[k];
    DSPDoubleSplitComplex w={re+first*n,im+first*n};
    vDSP_fftm_zipD(s->fft[part],&w,1,n,s->logn,last-first,b->inverse?FFT_INVERSE:FFT_FORWARD);
    if (b->transposed && !b->inverse) {
        for (int k=first*n; k<last*n; ++k) {
            double a=re[k], z=im[k], c=s->kr[k], v=s->ki[k];
            re[k]=a*c-z*v; im[k]=a*v+z*c;
        }
        vDSP_fftm_zipD(s->fft[part],&w,1,n,s->logn,last-first,FFT_INVERSE);
    }
}

/* Work in 16 by 16 cache tiles. Each task owns its destination rows. */
static void transpose_rows(void *arg, size_t part) {
    Stage *b=arg; Parallel *s=b->s;
    int n=s->n, first=(int)part*n/s->parts, last=((int)part+1)*n/s->parts;
    const double *ar=b->transposed?s->tr:b->re, *ai=b->transposed?s->ti:b->im;
    double *br=b->transposed?b->re:s->tr, *bi=b->transposed?b->im:s->ti;
    for (int y=first; y<last; y+=16) for (int x=0; x<n; x+=16) {
        int ey=y+16<last?y+16:last;
        for (int j=y; j<ey; ++j) for (int i=x; i<x+16; ++i) {
            br[j*n+i]=ar[i*n+j]; bi[j*n+i]=ai[i*n+j];
        }
    }
}

void parallel_steps(Parallel *s, double *f, double *p, double *re, double *im, int steps) {
    if (steps<=0) return;
    Stage b={s,f,p,re,im,.5*s->dt,0,0};
    dispatch_apply_f(s->parts,s->queue,&b,kick_rows);
    for (int i=0; i<steps; ++i) {
        b.transposed=0; b.inverse=0;
        dispatch_apply_f(s->parts,s->queue,&b,transform_rows);
        dispatch_apply_f(s->parts,s->queue,&b,transpose_rows);
        b.transposed=1;
        dispatch_apply_f(s->parts,s->queue,&b,transform_rows);
        dispatch_apply_f(s->parts,s->queue,&b,transpose_rows);
        b.transposed=0; b.inverse=1;
        dispatch_apply_f(s->parts,s->queue,&b,transform_rows);
        b.h=(i+1==steps?.5:1.)*s->dt;
        dispatch_apply_f(s->parts,s->queue,&b,kick_rows);
    }
}
