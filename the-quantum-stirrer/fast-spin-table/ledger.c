/* Read-only observers around the same scalar/GP splitting as the published solver.
   All angular momenta in this file use the measured, centered lattice currents. */
#ifdef FAST_ROWS
#include "rowfft.c"
#else
#include "../coupled.c"
#endif
#include <string.h>

typedef struct {int i, left, right, down, up; double x, y;} Cell;
typedef struct {int i, j; double weight;} Bond;
typedef struct {
    Cell *cells;
    Bond *bonds;
    double *wx, *wy;
    int nc, nb;
} Disk;

static double wrap_center(double q, double length) {
    return q - length*floor(q/length + .5);
}

static void build_disk(Engine *s, Disk *a, double cx, double cy, double ox, double oy) {
    int n=s->n, m=n-1;
    double dx=s->dx, L=n*dx;
    a->nc=a->nb=0;
    memset(a->wx,0,sizeof(double)*s->count);
    memset(a->wy,0,sizeof(double)*s->count);
    for (int j=0;j<n;j++) {
        double dy=wrap_center((j+.5-n*.5)*dx-cy,L);
#ifndef FULL_BOX
        if (fabs(dy)>=28.8) continue;
#endif
        for (int i=0;i<n;i++) {
            double vx=wrap_center((i+.5-n*.5)*dx-cx,L);
#ifndef FULL_BOX
            if (vx*vx+dy*dy>=28.8*28.8) continue;
#endif
            int h=j*n+i;
            double x=vx+(cx-ox), y=dy+(cy-oy);
            a->cells[a->nc++]=(Cell){h,j*n+((i-1)&m),j*n+((i+1)&m),((j-1)&m)*n+i,((j+1)&m)*n+i,x,y};
            a->wx[h]=-dx*.5*y;
            a->wy[h]= dx*.5*x;
        }
    }
    for (int j=0;j<n;j++) for (int i=0;i<n;i++) {
        int h=j*n+i, right=j*n+((i+1)&m), up=((j+1)&m)*n+i;
        double wx=a->wx[h]+a->wx[right], wy=a->wy[h]+a->wy[up];
        if(wx!=0.) a->bonds[a->nb++]=(Bond){h,right,wx};
        if(wy!=0.) a->bonds[a->nb++]=(Bond){h,up,wy};
    }
}

/* Exact mean real part of a rotating complex bond during a potential kick.
   These Taylor remainders are below double precision for |d| <= .1. */
static inline double mean_real(double real_after,double imag_after,double d) {
    double u=d*d;
    if(fabs(d)>.1) return real_after*sin(d)/d + imag_after*(2*pow(sin(.5*d),2)/d);
    double sinc=1+u*(-1./6+u*(1./120+u*(-1./5040+u/362880)));
    double cosc=d*(.5+u*(-1./24+u*(1./720+u*(-1./40320+u/3628800))));
    return real_after*sinc+imag_after*cosc;
}

static void observe_before(Engine *s, Disk *a, const double *f, const double *p, const double *re,
                           const double *im, double h, double *jb, double *jf, double *interaction,
                           double *self) {
    double b=0, fluid=0, obstacle=0, bare=0, idx2=1/(s->dx*s->dx);
    for (int c=0;c<a->nc;c++) {
        Cell v=a->cells[c];
        double q=f[v.i], q2=q*q, rho=re[v.i]*re[v.i]+im[v.i]*im[v.i];
        double lever=.5*s->dx*(v.x*(f[v.up]-f[v.down])-v.y*(f[v.right]-f[v.left]));
        double lap=(f[v.right]+f[v.left]+f[v.up]+f[v.down]-4*q)*idx2;
        b-=p[v.i]*lever;
        obstacle+=2*s->g*rho*q*lever;
        bare-=(lap+q*(-1+q2*(1-1.08*q2)))*lever;
    }
    for (int c=0;c<a->nb;c++) {
        Bond v=a->bonds[c]; int i=v.i,j=v.j;
        fluid+=v.weight*(re[i]*im[j]-im[i]*re[j]);
    }
    *jb=b; *jf=fluid; *interaction+=h*obstacle; *self+=h*bare;
}

static void observe_after(Engine *s, Disk *a, const double *f, const double *p, const double *re,
                          const double *im, double h, double *jb, double *jf, double *interaction,
                          double *self) {
    double b=0,fluid=0,obstacle=0,bare=0;
    for (int c=0;c<a->nc;c++) {
        Cell v=a->cells[c];
        b-=p[v.i]*.5*s->dx*(v.x*(f[v.up]-f[v.down])-v.y*(f[v.right]-f[v.left]));
    }
    for (int c=0;c<a->nb;c++) {
        Bond v=a->bonds[c]; int i=v.i,j=v.j;
        double imag=re[i]*im[j]-im[i]*re[j], real=re[i]*re[j]+im[i]*im[j];
        double avg=v.weight*mean_real(real,imag,s->phase[j]-s->phase[i]);
        double rho_i=re[i]*re[i]+im[i]*im[i], rho_j=re[j]*re[j]+im[j]*im[j];
        fluid+=v.weight*imag;
        obstacle-=avg*s->g*(f[j]*f[j]-f[i]*f[i]);
        bare-=avg*s->u*(rho_j-rho_i);
    }
    *jb=b; *jf=fluid; *interaction+=h*obstacle; *self+=h*bare;
}

/* out: initial bar/fluid, final frozen bar/fluid, interaction bar/fluid,
   self kick bar/fluid, free drift bar/fluid. The fresh next aperture is measured
   independently by the Python field diagnostic. No term is set equal to its partner. */
int ledger_advance(Engine *s,double *f,double *p,double *re,double *im,int steps,
                   double cx,double cy,double ox,double oy,double *out) {
    if(steps<1) return 0;
    int n=s->count;
    Disk a={malloc(n*sizeof(Cell)),malloc(2*n*sizeof(Bond)),calloc(n,sizeof(double)),calloc(n,sizeof(double)),0,0};
    if(!a.cells||!a.bonds||!a.wx||!a.wy) {
        free(a.cells);free(a.bonds);free(a.wx);free(a.wy);return 0;
    }
    memset(out,0,10*sizeof(double));
    build_disk(s,&a,cx,cy,ox,oy);
    DSPDoubleSplitComplex z={re,im};
    double post_b=0,post_f=0;
    for (int step=0;step<=steps;step++) {
        if(step) {
#ifdef FAST_ROWS
            row_free(s,f,p,re,im);
#else
            for(int i=0;i<n;i++) f[i]+=s->h*p[i];
            vDSP_fft2d_zipD(s->fft,&z,1,s->n,s->power,s->power,FFT_FORWARD);
            for(int i=0;i<n;i++) {
                double b=re[i],c=im[i],kr=s->kin_re[i],ki=s->kin_im[i];
                re[i]=b*kr-c*ki; im[i]=b*ki+c*kr;
            }
            vDSP_fft2d_zipD(s->fft,&z,1,s->n,s->power,s->power,FFT_INVERSE);
#endif
        }
        double h=step==0||step==steps?s->h*.5:s->h, pre_b,pre_f;
        observe_before(s,&a,f,p,re,im,h,&pre_b,&pre_f,&out[4],&out[6]);
        if(step) {out[8]+=pre_b-post_b;out[9]+=pre_f-post_f;}
        else {out[0]=pre_b;out[1]=pre_f;}
        kick(s,f,p,re,im,h);
        observe_after(s,&a,f,p,re,im,h,&post_b,&post_f,&out[5],&out[7]);
    }
    out[2]=post_b;out[3]=post_f;
    free(a.cells);free(a.bonds);free(a.wx);free(a.wy);
    return 1;
}
