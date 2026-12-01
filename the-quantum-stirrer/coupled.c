/* Real-scalar kick/drift and spectral superfluid split step, all in double. */
#include <Accelerate/Accelerate.h>
#include <math.h>
#include <stdlib.h>

typedef struct {
    int n, power, count;
    double dx, h, u, g;
    FFTSetupD fft;
    double *phase, *sine, *cosine, *kin_re, *kin_im;
} Engine;

void destroy(Engine *s) {
    if (!s) return;
    if (s->fft) vDSP_destroy_fftsetupD(s->fft);
    free(s->phase); free(s->sine); free(s->cosine);
    free(s->kin_re); free(s->kin_im); free(s);
}

Engine *create(int n, double dx, double h, double u, double g) {
    if (n < 8 || (n & (n-1)) || h <= 0 || dx <= 0) return NULL;
    Engine *s = calloc(1, sizeof(*s));
    if (!s) return NULL;
    s->n = n; s->count = n*n; s->dx = dx; s->h = h; s->u = u; s->g = g;
    while ((1 << s->power) < n) s->power++;
    s->fft = vDSP_create_fftsetupD(s->power, kFFTRadix2);
    size_t bytes = sizeof(double)*s->count;
    s->phase = malloc(bytes); s->sine = malloc(bytes); s->cosine = malloc(bytes);
    s->kin_re = malloc(bytes); s->kin_im = malloc(bytes);
    if (!s->fft || !s->phase || !s->sine || !s->cosine || !s->kin_re || !s->kin_im) {
        destroy(s); return NULL;
    }
    for (int j=0; j<n; ++j) for (int i=0; i<n; ++i) {
        double k = 2*M_PI/(n*dx), a = k*(i<n/2 ? i : i-n), b = k*(j<n/2 ? j : j-n);
        double angle = -0.5*h*(a*a+b*b);
        s->kin_re[j*n+i] = cos(angle)/s->count;
        s->kin_im[j*n+i] = sin(angle)/s->count;
    }
    return s;
}

static void kick(Engine *s, const double *restrict f, double *restrict p,
                 double *restrict re, double *restrict im, double dt) {
    int n=s->n;
    double ih2=1/(s->dx*s->dx);
    for (int j=0; j<n; j++) {
        int a=j*n, above=((j+1)%n)*n, below=((j+n-1)%n)*n;
        for (int i=0; i<n; i++) {
            int v=a+i;
            double q=f[v], q2=q*q, rho=re[v]*re[v]+im[v]*im[v];
            double lap=(f[a+((i+1)&(n-1))]+f[a+((i-1)&(n-1))]+f[above+i]+f[below+i]-4*q)*ih2;
            p[v]+=dt*(lap+q*(-1+q2*(1-1.08*q2)-2*s->g*rho));
            s->phase[v]=-dt*(s->u*(rho-1)+s->g*q2);
        }
    }
    vvsincos(s->sine,s->cosine,s->phase,&s->count);
    for (int i=0; i<s->count; ++i) {
        double a=re[i], b=im[i], c=s->cosine[i], v=s->sine[i];
        re[i]=a*c-b*v; im[i]=a*v+b*c;
    }
}

void advance(Engine *s, double *f, double *p, double *re, double *im, int steps) {
    if (steps < 1) return;
    DSPDoubleSplitComplex z={re,im};
    kick(s,f,p,re,im,0.5*s->h);
    for (int step=0; step<steps; ++step) {
        for (int i=0; i<s->count; ++i) f[i]+=s->h*p[i];
        vDSP_fft2d_zipD(s->fft,&z,1,s->n,s->power,s->power,FFT_FORWARD);
        for (int i=0; i<s->count; ++i) {
            double a=re[i], b=im[i], c=s->kin_re[i], v=s->kin_im[i];
            re[i]=a*c-b*v; im[i]=a*v+b*c;
        }
        vDSP_fft2d_zipD(s->fft,&z,1,s->n,s->power,s->power,FFT_INVERSE);
        kick(s,f,p,re,im,step+1==steps ? 0.5*s->h : s->h);
    }
}
