/* Same split step, with contiguous rows on both axes of the 2D transform. */
#include "../coupled.c"

static void row_free(Engine *s,double *f,const double *p,double *re,double *im) {
    DSPDoubleSplitComplex z={re,im}, trans={s->sine,s->cosine};
        for(int j=0;j<s->count;j++) f[j]+=s->h*p[j];
        vDSP_fftm_zipD(s->fft,&z,1,s->n,s->power,s->n,FFT_FORWARD);
        vDSP_mtransD(re,1,trans.realp,1,s->n,s->n);
        vDSP_mtransD(im,1,trans.imagp,1,s->n,s->n);
        vDSP_fftm_zipD(s->fft,&trans,1,s->n,s->power,s->n,FFT_FORWARD);
        /* The kinetic multiplier is isotropic and unchanged by transposition. */
        for(int j=0;j<s->count;j++) {
            double a=trans.realp[j],b=trans.imagp[j],c=s->kin_re[j],v=s->kin_im[j];
            trans.realp[j]=a*c-b*v;trans.imagp[j]=a*v+b*c;
        }
        vDSP_fftm_zipD(s->fft,&trans,1,s->n,s->power,s->n,FFT_INVERSE);
        vDSP_mtransD(trans.realp,1,re,1,s->n,s->n);
        vDSP_mtransD(trans.imagp,1,im,1,s->n,s->n);
        vDSP_fftm_zipD(s->fft,&z,1,s->n,s->power,s->n,FFT_INVERSE);
}

void row_advance(Engine *s,double *f,double *p,double *re,double *im,int steps) {
    if(steps<1) return;
    kick(s,f,p,re,im,.5*s->h);
    for(int step=0;step<steps;step++) {
        row_free(s,f,p,re,im);
        kick(s,f,p,re,im,step+1==steps?.5*s->h:s->h);
    }
}
