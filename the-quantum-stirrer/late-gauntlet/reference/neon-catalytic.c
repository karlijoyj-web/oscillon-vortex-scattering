/*
 * catalytic_2d.c — Standalone 2+1D coupled phi^6 scalar + Gross-Pitaevskii superfluid
 * solver for Door 3 (Catalytic Soliton Computing).
 *
 * PDE (exact match to coupled.c / flyby.py):
 *   d_tt phi = lap(phi) + phi * (-1 + phi^2 * (1 - 1.08*phi^2) - 2*g*|psi|^2)
 *   i d_t psi = [-0.5 * lap + u*(|psi|^2 - 1) + g*phi^2] psi
 * with u = 0.05, g = 0.05 (or 0 in uncoupled control), xi = sqrt(10).
 *
 * Compile:
 *   clang -O3 -framework Accelerate -lm catalytic_2d.c -o catalytic_2d
 */
#include <Accelerate/Accelerate.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_BARS 2
#define MAX_VORT 16
#define MAX_RAW_CORES 512

typedef struct {
    double x0, y0;
    double vy;       /* boost velocity along +y (or -y) */
    int spin;        /* -1 = native CW, +1 = y-reflected CCW */
    double cx, cy;   /* unwrapped tracked energy center */
    double prev_th;  /* unwrapped quadrupole angle */
    int th_init;
} BarSpec;

typedef struct {
    int q;           /* +1 or -1 for target vortex */
    double tx, ty;   /* target vortex position */
    double px, py;   /* balancing partner (-q) position */
    double cur_tx, cur_ty; /* unwrapped tracked target */
    double cur_px, cur_py; /* unwrapped tracked partner */
} PairSpec;

typedef struct {
    int q;
    double x, y;     /* cell center coords */
    int confirmed;
} RawCore;

typedef struct {
    int n, power, count;
    double L, dx, dt, u, g, xi;
    FFTSetupD fft;
    double *phase, *sine, *cosine, *kin_re, *kin_im;
    double *k2;
    unsigned char *high_k;
    double *tmp_re, *tmp_im;
} Engine;

static double disp_per(double v, double L) {
    double r = fmod(v + 0.5 * L, L);
    if (r < 0.0) r += L;
    return r - 0.5 * L;
}

static void engine_destroy(Engine *s) {
    if (!s) return;
    if (s->fft) vDSP_destroy_fftsetupD(s->fft);
    free(s->phase); free(s->sine); free(s->cosine);
    free(s->kin_re); free(s->kin_im);
    free(s->k2); free(s->high_k);
    free(s->tmp_re); free(s->tmp_im);
    free(s);
}

static Engine *engine_create(int n, double L, double dt, double u, double g) {
    if (n < 16 || (n & (n - 1)) != 0) return NULL;
    Engine *s = calloc(1, sizeof(*s));
    s->n = n; s->count = n * n;
    s->L = L; s->dx = L / n; s->dt = dt;
    s->u = u; s->g = g; s->xi = 1.0 / sqrt(2.0 * u);
    while ((1 << s->power) < n) s->power++;
    s->fft = vDSP_create_fftsetupD(s->power, kFFTRadix2);
    size_t bytes = sizeof(double) * (size_t)s->count;
    s->phase  = malloc(bytes);
    s->sine   = malloc(bytes);
    s->cosine = malloc(bytes);
    s->kin_re = malloc(bytes);
    s->kin_im = malloc(bytes);
    s->k2     = malloc(bytes);
    s->high_k = malloc((size_t)s->count);
    s->tmp_re = malloc(bytes);
    s->tmp_im = malloc(bytes);
    if (!s->fft || !s->phase || !s->sine || !s->cosine || !s->kin_re ||
        !s->kin_im || !s->k2 || !s->high_k || !s->tmp_re || !s->tmp_im) {
        engine_destroy(s);
        return NULL;
    }
    double dk = 2.0 * M_PI / L;
    double kcut = 0.7 * M_PI / s->dx;
    for (int j = 0; j < n; ++j) {
        double ky = dk * (j < n / 2 ? j : j - n);
        for (int i = 0; i < n; ++i) {
            double kx = dk * (i < n / 2 ? i : i - n);
            double kk = kx * kx + ky * ky;
            int idx = j * n + i;
            s->k2[idx] = kk;
            s->high_k[idx] = (fabs(kx) > kcut || fabs(ky) > kcut) ? 1 : 0;
            double angle = -0.5 * dt * kk;
            s->kin_re[idx] = cos(angle) / (double)s->count;
            s->kin_im[idx] = sin(angle) / (double)s->count;
        }
    }
    return s;
}

static void kick(Engine *s, const double *restrict f, double *restrict p,
                 double *restrict re, double *restrict im, double h) {
    int n = s->n;
    int mask = n - 1;
    double ih2 = 1.0 / (s->dx * s->dx);
    double u = s->u, g = s->g;
    for (int j = 0; j < n; ++j) {
        int row = j * n;
        int up  = ((j + 1) & mask) * n;
        int dn  = ((j - 1) & mask) * n;
        for (int i = 0; i < n; ++i) {
            int v = row + i;
            double q = f[v], q2 = q * q;
            double rho = re[v] * re[v] + im[v] * im[v];
            double lap = (f[row + ((i + 1) & mask)] + f[row + ((i - 1) & mask)]
                        + f[up + i] + f[dn + i] - 4.0 * q) * ih2;
            p[v] += h * (lap + q * (-1.0 + q2 * (1.0 - 1.08 * q2) - 2.0 * g * rho));
            s->phase[v] = -h * (u * (rho - 1.0) + g * q2);
        }
    }
    vvsincos(s->sine, s->cosine, s->phase, &s->count);
    for (int i = 0; i < s->count; ++i) {
        double a = re[i], b = im[i], c = s->cosine[i], sn = s->sine[i];
        re[i] = a * c - b * sn;
        im[i] = a * sn + b * c;
    }
}

/* Fast 2D FFT via 1D row FFTs + Apple vDSP_mtransD (~7x faster than vDSP_fft2d_zipD on arm64) */
static void fft2d_full(Engine *s, double *re, double *im, FFTDirection dir) {
    int n = s->n, p = s->power;
    for (int j = 0; j < n; ++j) {
        DSPDoubleSplitComplex row = {re + (size_t)j * n, im + (size_t)j * n};
        vDSP_fft_zipD(s->fft, &row, 1, p, dir);
    }
    vDSP_mtransD(re, 1, s->tmp_re, 1, n, n);
    vDSP_mtransD(im, 1, s->tmp_im, 1, n, n);
    for (int j = 0; j < n; ++j) {
        DSPDoubleSplitComplex row = {s->tmp_re + (size_t)j * n, s->tmp_im + (size_t)j * n};
        vDSP_fft_zipD(s->fft, &row, 1, p, dir);
    }
    vDSP_mtransD(s->tmp_re, 1, re, 1, n, n);
    vDSP_mtransD(s->tmp_im, 1, im, 1, n, n);
}

static void engine_advance(Engine *s, double *f, double *p, double *re, double *im, int steps) {
    if (steps < 1) return;
    int n = s->n, pow2 = s->power, count = s->count;
    kick(s, f, p, re, im, 0.5 * s->dt);
    for (int step = 0; step < steps; ++step) {
        for (int i = 0; i < count; ++i) f[i] += s->dt * p[i];
        /* Forward 2D FFT into transposed (tmp_re, tmp_im), multiply by symmetric kin,
           inverse 2D FFT back into (re, im) — only 2 transposes per step! */
        for (int j = 0; j < n; ++j) {
            DSPDoubleSplitComplex row = {re + (size_t)j * n, im + (size_t)j * n};
            vDSP_fft_zipD(s->fft, &row, 1, pow2, FFT_FORWARD);
        }
        vDSP_mtransD(re, 1, s->tmp_re, 1, n, n);
        vDSP_mtransD(im, 1, s->tmp_im, 1, n, n);
        for (int j = 0; j < n; ++j) {
            DSPDoubleSplitComplex row = {s->tmp_re + (size_t)j * n, s->tmp_im + (size_t)j * n};
            vDSP_fft_zipD(s->fft, &row, 1, pow2, FFT_FORWARD);
        }
        for (int i = 0; i < count; ++i) {
            double a = s->tmp_re[i], b = s->tmp_im[i];
            double c = s->kin_re[i], sn = s->kin_im[i];
            s->tmp_re[i] = a * c - b * sn;
            s->tmp_im[i] = a * sn + b * c;
        }
        for (int j = 0; j < n; ++j) {
            DSPDoubleSplitComplex row = {s->tmp_re + (size_t)j * n, s->tmp_im + (size_t)j * n};
            vDSP_fft_zipD(s->fft, &row, 1, pow2, FFT_INVERSE);
        }
        vDSP_mtransD(s->tmp_re, 1, re, 1, n, n);
        vDSP_mtransD(s->tmp_im, 1, im, 1, n, n);
        for (int j = 0; j < n; ++j) {
            DSPDoubleSplitComplex row = {re + (size_t)j * n, im + (size_t)j * n};
            vDSP_fft_zipD(s->fft, &row, 1, pow2, FFT_INVERSE);
        }
        kick(s, f, p, re, im, (step + 1 == steps) ? 0.5 * s->dt : s->dt);
    }
}

/* Free scalar acceleration for Lorentz boost reconstruction */
static void free_accel(const double *f, double *acc, int n, double dx) {
    int mask = n - 1;
    double ih2 = 1.0 / (dx * dx);
    for (int j = 0; j < n; ++j) {
        int row = j * n;
        int up  = ((j + 1) & mask) * n;
        int dn  = ((j - 1) & mask) * n;
        for (int i = 0; i < n; ++i) {
            int v = row + i;
            double q = f[v], q2 = q * q;
            double lap = (f[row + ((i + 1) & mask)] + f[row + ((i - 1) & mask)]
                        + f[up + i] + f[dn + i] - 4.0 * q) * ih2;
            acc[v] = lap + q * (-1.0 + q2 * (1.0 - 1.08 * q2));
        }
    }
}

/* Exact Lorentz boost matching flyby.py: sample rest frame at t'=-gamma*v*y, y'=gamma*y */
static void lorentz_boost_bar(const double *f0, const double *p0,
                              double *f_lab, double *p_lab,
                              int n, double dx, double speed) {
    int count = n * n;
    memset(f_lab, 0, sizeof(double) * (size_t)count);
    memset(p_lab, 0, sizeof(double) * (size_t)count);
    if (fabs(speed) < 1e-12) {
        memcpy(f_lab, f0, sizeof(double) * (size_t)count);
        memcpy(p_lab, p0, sizeof(double) * (size_t)count);
        return;
    }
    double gamma = 1.0 / sqrt(1.0 - speed * speed);
    double *ys = malloc(sizeof(double) * (size_t)n);
    int *order = malloc(sizeof(int) * (size_t)n);
    for (int j = 0; j < n; ++j) {
        ys[j] = (j + 0.5 - 0.5 * n) * dx;
        order[j] = j;
    }
    /* Sort row indices by |y| ascending */
    for (int a = 0; a < n; ++a) {
        for (int b = a + 1; b < n; ++b) {
            if (fabs(ys[order[b]]) < fabs(ys[order[a]])) {
                int tmp = order[a]; order[a] = order[b]; order[b] = tmp;
            }
        }
    }
    double *f = malloc(sizeof(double) * (size_t)count);
    double *p = malloc(sizeof(double) * (size_t)count);
    double *acc = malloc(sizeof(double) * (size_t)count);

    double r_max = 54.0; /* rest bar support bound */
    for (int sgn = -1; sgn <= 1; sgn += 2) {
        memcpy(f, f0, sizeof(double) * (size_t)count);
        memcpy(p, p0, sizeof(double) * (size_t)count);
        free_accel(f, acc, n, dx);
        double last = 0.0;
        for (int idx = 0; idx < n; ++idx) {
            int j = order[idx];
            double y = ys[j];
            double t = -gamma * speed * y;
            int tsgn = (t > 0.0) ? 1 : ((t < 0.0) ? -1 : 0);
            if (tsgn != sgn) continue;
            if (gamma * fabs(y) > r_max + fabs(t)) break;
            int steps = (int)ceil(fabs(t - last) / 0.04);
            if (steps < 1) steps = 1;
            double h = (t - last) / (double)steps;
            for (int st = 0; st < steps; ++st) {
                for (int k = 0; k < count; ++k) p[k] += 0.5 * h * acc[k];
                for (int k = 0; k < count; ++k) f[k] += h * p[k];
                free_accel(f, acc, n, dx);
                for (int k = 0; k < count; ++k) p[k] += 0.5 * h * acc[k];
            }
            last = t;
            double fidx = gamma * y / dx + 0.5 * (n - 1);
            int i0 = (int)floor(fidx);
            double u = fidx - i0;
            int r0 = (i0 - 1) & (n - 1);
            int r1 = (i0 + 0) & (n - 1);
            int r2 = (i0 + 1) & (n - 1);
            int r3 = (i0 + 2) & (n - 1);
            double w0 = -u * (u - 1.0) * (u - 2.0) / 6.0;
            double w1 =  3.0 * (u + 1.0) * (u - 1.0) * (u - 2.0) / 6.0;
            double w2 = -3.0 * (u + 1.0) * u * (u - 2.0) / 6.0;
            double w3 =  (u + 1.0) * u * (u - 1.0) / 6.0;
            double d0 = (-3.0 * u * u + 6.0 * u - 2.0) / (6.0 * dx);
            double d1 = ( 9.0 * u * u - 12.0 * u - 3.0) / (6.0 * dx);
            double d2 = (-9.0 * u * u + 6.0 * u + 6.0) / (6.0 * dx);
            double d3 = ( 3.0 * u * u - 1.0) / (6.0 * dx);
            for (int i = 0; i < n; ++i) {
                double fval = w0 * f[r0 * n + i] + w1 * f[r1 * n + i]
                            + w2 * f[r2 * n + i] + w3 * f[r3 * n + i];
                double pval = w0 * p[r0 * n + i] + w1 * p[r1 * n + i]
                            + w2 * p[r2 * n + i] + w3 * p[r3 * n + i];
                double dfdy = d0 * f[r0 * n + i] + d1 * f[r1 * n + i]
                            + d2 * f[r2 * n + i] + d3 * f[r3 * n + i];
                f_lab[j * n + i] = fval;
                p_lab[j * n + i] = gamma * (pval - speed * dfdy);
            }
        }
    }
    free(ys); free(order); free(f); free(p); free(acc);
}

/* Load rest bar binary (n_src, L_src, phi, pi). Supports embedding n_src=512 (L=128)
   into n_dst=1024 (L=256) at identical dx! */
static int load_bar_bin(const char *path, int n_dst, double L_dst, double *f_out, double *p_out) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); return -1; }
    int n_src = 0;
    double L_src = 0.0;
    if (fread(&n_src, sizeof(int), 1, fp) != 1 || fread(&L_src, sizeof(double), 1, fp) != 1) {
        fclose(fp); return -1;
    }
    double dx_src = L_src / n_src;
    double dx_dst = L_dst / n_dst;
    if (fabs(dx_src - dx_dst) > 1e-9 || n_src > n_dst) {
        fprintf(stderr, "Incompatible bar bin: src (%d, %.3f) vs dst (%d, %.3f)\n",
                n_src, L_src, n_dst, L_dst);
        fclose(fp); return -1;
    }
    size_t sc = (size_t)n_src * (size_t)n_src;
    double *fs = malloc(sizeof(double) * sc);
    double *ps = malloc(sizeof(double) * sc);
    if (fread(fs, sizeof(double), sc, fp) != sc || fread(ps, sizeof(double), sc, fp) != sc) {
        free(fs); free(ps); fclose(fp); return -1;
    }
    fclose(fp);
    memset(f_out, 0, sizeof(double) * (size_t)n_dst * (size_t)n_dst);
    memset(p_out, 0, sizeof(double) * (size_t)n_dst * (size_t)n_dst);
    int off = (n_dst - n_src) / 2;
    for (int j = 0; j < n_src; ++j) {
        memcpy(f_out + (size_t)(j + off) * n_dst + off, fs + (size_t)j * n_src, sizeof(double) * (size_t)n_src);
        memcpy(p_out + (size_t)(j + off) * n_dst + off, ps + (size_t)j * n_src, sizeof(double) * (size_t)n_src);
    }
    free(fs); free(ps);
    return 0;
}

/* Preconditioned spectral relaxation for stationary real GP ground state (exact match to stir.py) */
static double solve_fluid_ground(Engine *s, const double *f, double *amp, double prep_g) {
    int count = s->count;
    double u = s->u;
    double *vpot = malloc(sizeof(double) * (size_t)count);
    double vmax = 0.0;
    for (int i = 0; i < count; ++i) {
        amp[i] = 1.0;
        vpot[i] = prep_g * f[i] * f[i];
        if (vpot[i] > vmax) vmax = vpot[i];
    }
    double c0 = 2.0 * u + (0.5 * vmax > 0.01 ? 0.5 * vmax : 0.01);
    double *ha = malloc(sizeof(double) * (size_t)count);
    double *res = malloc(sizeof(double) * (size_t)count);
    double *wrk_re = malloc(sizeof(double) * (size_t)count);
    double *wrk_im = malloc(sizeof(double) * (size_t)count);
    double inv_n = 1.0 / (double)count;
    double err = 1.0;

    for (int step = 0; step < 300; ++step) {
        /* lap term: ifft2(0.5*k2*fft2(amp)) */
        memcpy(wrk_re, amp, sizeof(double) * (size_t)count);
        memset(wrk_im, 0, sizeof(double) * (size_t)count);
        fft2d_full(s, wrk_re, wrk_im, FFT_FORWARD);
        for (int i = 0; i < count; ++i) {
            double fac = 0.5 * s->k2[i] * inv_n;
            wrk_re[i] *= fac;
            wrk_im[i] *= fac;
        }
        fft2d_full(s, wrk_re, wrk_im, FFT_INVERSE);

        double mu = 0.0;
        for (int i = 0; i < count; ++i) {
            double a = amp[i];
            ha[i] = wrk_re[i] + (u * (a * a - 1.0) + vpot[i]) * a;
            mu += a * ha[i];
        }
        mu *= inv_n;
        err = 0.0;
        for (int i = 0; i < count; ++i) {
            res[i] = ha[i] - mu * amp[i];
            double ae = fabs(res[i]);
            if (ae > err) err = ae;
        }
        if (err < 1e-10) break;

        memcpy(wrk_re, res, sizeof(double) * (size_t)count);
        memset(wrk_im, 0, sizeof(double) * (size_t)count);
        fft2d_full(s, wrk_re, wrk_im, FFT_FORWARD);
        for (int i = 0; i < count; ++i) {
            double fac = inv_n / (0.5 * s->k2[i] + c0);
            wrk_re[i] *= fac;
            wrk_im[i] *= fac;
        }
        fft2d_full(s, wrk_re, wrk_im, FFT_INVERSE);
        double norm2 = 0.0;
        for (int i = 0; i < count; ++i) {
            amp[i] -= 0.75 * wrk_re[i];
            norm2 += amp[i] * amp[i];
        }
        double inv_rms = 1.0 / sqrt(norm2 * inv_n);
        for (int i = 0; i < count; ++i) amp[i] *= inv_rms;
    }
    free(vpot); free(ha); free(res); free(wrk_re); free(wrk_im);
    return err;
}

/* Imprint one horizontal periodic vortex dipole (+q at (tx, ty), -q at (px, ty)) multiplicatively.
 * Note: requires ty == py (horizontal pair). Exact match to stir.py imprint()! */
static void imprint_pair(double *re, double *im, int n, double L, double xi,
                         int q, double tx, double ty, double px, double py) {
    double dx = L / n;
    double k = 2.0 * M_PI / L;
    if (fabs(ty - py) < 1e-9) {
        /* Horizontal dipole: +1 at x_plus, -1 at x_minus */
        double x_plus  = (q > 0) ? tx : px;
        double x_minus = (q > 0) ? px : tx;
        double half = 0.5 * (x_plus - x_minus);
        double xm   = 0.5 * (x_plus + x_minus);
        double ck = cos(k * half), sk = sin(k * half);
        double w2 = 2.0 * xi * xi * k * k * sk * sk;
        for (int j = 0; j < n; ++j) {
            double y = (j + 0.5 - 0.5 * n) * dx;
            double Y = k * (y - ty);
            double cY = cos(Y), sY = sin(Y);
            for (int i = 0; i < n; ++i) {
                double x = (i + 0.5 - 0.5 * n) * dx;
                double X = k * (x - xm);
                double fr = ck + 1.0 - cos(X) - cY;
                double fi = sk * sY;
                double inv = 1.0 / sqrt(fr * fr + fi * fi + w2);
                double zr = fr * inv, zi = fi * inv;
                int v = j * n + i;
                double a = re[v], b = im[v];
                re[v] = a * zr - b * zi;
                im[v] = a * zi + b * zr;
            }
        }
    } else if (fabs(tx - px) < 1e-9) {
        /* Vertical dipole (rotated 90 deg CCW from horizontal: x->y, y->-x) */
        double y_plus  = (q > 0) ? ty : py;
        double y_minus = (q > 0) ? py : ty;
        double half = 0.5 * (y_plus - y_minus);
        double ym   = 0.5 * (y_plus + y_minus);
        double ck = cos(k * half), sk = sin(k * half);
        double w2 = 2.0 * xi * xi * k * k * sk * sk;
        for (int j = 0; j < n; ++j) {
            double y = (j + 0.5 - 0.5 * n) * dx;
            double Y = k * (y - ym);
            double cY = cos(Y);
            for (int i = 0; i < n; ++i) {
                double x = (i + 0.5 - 0.5 * n) * dx;
                double X = k * (x - tx);
                double fr = ck + 1.0 - cY - cos(X);
                double fi = -sk * sin(X);
                double inv = 1.0 / sqrt(fr * fr + fi * fi + w2);
                double zr = fr * inv, zi = fi * inv;
                int v = j * n + i;
                double a = re[v], b = im[v];
                re[v] = a * zr - b * zi;
                im[v] = a * zi + b * zr;
            }
        }
    } else {
        fprintf(stderr, "Error: dipole pair must be horizontal (ty==py) or vertical (tx==px)\n");
        exit(1);
    }
}

static double wrap_angle(double a) {
    return a - 2.0 * M_PI * rint(a / (2.0 * M_PI));
}

/* Detect all raw plaquette windings and larger-contour confirmations (exact match to stir.py) */
static int detect_windings(const double *re, const double *im, int n, double L, double xi,
                           RawCore *cores, int max_cores, int *n_conf_out, int *sum_q_out) {
    double dx = L / n;
    int count = n * n;
    int mask = n - 1;
    double *ph = malloc(sizeof(double) * (size_t)count);
    signed char *qmap = calloc((size_t)count, 1);
    double pmin = 1e9, pmax = -1e9;
    for (int i = 0; i < count; ++i) {
        double p = atan2(im[i], re[i]);
        ph[i] = p;
        if (p < pmin) pmin = p;
        if (p > pmax) pmax = p;
    }
    int n_raw = 0, n_conf = 0, sum_q = 0;
    if (pmax - pmin >= M_PI) {
        for (int j = 0; j < n; ++j) {
            int r0 = j * n, r1 = ((j + 1) & mask) * n;
            for (int i = 0; i < n; ++i) {
                int i1 = (i + 1) & mask;
                double p00 = ph[r0 + i], p10 = ph[r0 + i1];
                double p11 = ph[r1 + i1], p01 = ph[r1 + i];
                double sum = wrap_angle(p10 - p00) + wrap_angle(p11 - p10)
                           + wrap_angle(p01 - p11) + wrap_angle(p00 - p01);
                int q = (int)llround(sum / (2.0 * M_PI));
                if (q != 0) {
                    qmap[r0 + i] = (signed char)q;
                    sum_q += q;
                    if (n_raw < max_cores) {
                        cores[n_raw].q = q;
                        cores[n_raw].x = (((i + 1) & mask) - 0.5 * n) * dx;
                        cores[n_raw].y = (((j + 1) & mask) - 0.5 * n) * dx;
                        cores[n_raw].confirmed = 0;
                        n_raw++;
                    }
                }
            }
        }
        int pad = (int)llround(xi / dx);
        if (pad < 1) pad = 1;
        for (int c = 0; c < n_raw; ++c) {
            int i = ((int)llround(cores[c].x / dx) + n / 2 - 1) & mask;
            int j = ((int)llround(cores[c].y / dx) + n / 2 - 1) & mask;
            /* Check isolation inside [j-pad..j+pad] x [i-pad..i+pad] */
            int nz = 0;
            for (int dj = -pad; dj <= pad; ++dj) {
                int jj = (j + dj) & mask;
                for (int di = -pad; di <= pad; ++di) {
                    if (qmap[jj * n + ((i + di) & mask)] != 0) nz++;
                }
            }
            if (nz != 1) continue;
            /* Walk perimeter of [j-pad..j+pad+1] x [i-pad..i+pad+1] */
            int side = 2 * pad + 1;
            int perim = 4 * side;
            double min_rho = 1e9, max_link = 0.0, ang_sum = 0.0;
            int prev_i = 0, prev_j = 0, first_i = 0, first_j = 0;
            for (int s = 0; s <= perim; ++s) {
                int ci, cj;
                int k = s % perim;
                if (k < side)            { cj = j - pad;          ci = i - pad + k; }
                else if (k < 2 * side)   { cj = j - pad + (k - side); ci = i + pad + 1; }
                else if (k < 3 * side)   { cj = j + pad + 1;      ci = i + pad + 1 - (k - 2 * side); }
                else                     { cj = j + pad + 1 - (k - 3 * side); ci = i - pad; }
                ci &= mask; cj &= mask;
                int v = cj * n + ci;
                if (s < perim) {
                    double rho = re[v] * re[v] + im[v] * im[v];
                    if (rho < min_rho) min_rho = rho;
                }
                if (s > 0) {
                    int vp = prev_j * n + prev_i;
                    double cr = re[v] * re[vp] + im[v] * im[vp];
                    double ci2 = im[v] * re[vp] - re[v] * im[vp];
                    double dth = atan2(ci2, cr);
                    if (fabs(dth) > max_link) max_link = fabs(dth);
                    ang_sum += dth;
                } else {
                    first_i = ci; first_j = cj;
                }
                prev_i = ci; prev_j = cj;
            }
            (void)first_i; (void)first_j;
            if (min_rho > 0.10 && max_link < 0.8 * M_PI &&
                (int)llround(ang_sum / (2.0 * M_PI)) == cores[c].q) {
                cores[c].confirmed = 1;
                n_conf++;
            }
        }
    }
    free(ph); free(qmap);
    *n_conf_out = n_conf;
    *sum_q_out = sum_q;
    return n_raw;
}

/* Subcell bilinear Newton locator (exact match to flyby.py locate()) */
static int locate_subcell(const double *re, const double *im, int n, double dx,
                          const RawCore *c, double *x_out, double *y_out) {
    int mask = n - 1;
    int i = ((int)llround(c->x / dx) + n / 2 - 1) & mask;
    int j = ((int)llround(c->y / dx) + n / 2 - 1) & mask;
    int i1 = (i + 1) & mask, j1 = (j + 1) & mask;
    double ar = re[j * n + i],   ai = im[j * n + i];
    double br = re[j * n + i1] - ar, bi = im[j * n + i1] - ai;
    double cr = re[j1 * n + i] - ar, ci = im[j1 * n + i] - ai;
    double dr = re[j1 * n + i1] - ar - br - cr;
    double di = im[j1 * n + i1] - ai - bi - ci;
    double u = 0.5, v = 0.5;
    for (int it = 0; it < 8; ++it) {
        double vr = ar + br * u + cr * v + dr * u * v;
        double vi = ai + bi * u + ci * v + di * u * v;
        if (vr * vr + vi * vi < 1e-22) break;
        double dur = br + dr * v, dui = bi + di * v;
        double dvr = cr + dr * u, dvi = ci + di * u;
        double det = dur * dvi - dui * dvr;
        if (fabs(det) < 1e-15) break;
        u -= (vr * dvi - vi * dvr) / det;
        v -= (dur * vi - dui * vr) / det;
    }
    double vr = ar + br * u + cr * v + dr * u * v;
    double vi = ai + bi * u + ci * v + di * u * v;
    int ok = (u >= -1e-6 && v >= -1e-6 && u <= 1.0 + 1e-6 && v <= 1.0 + 1e-6 &&
              hypot(vr, vi) < 1e-8);
    if (!ok) { *x_out = c->x; *y_out = c->y; return 0; }
    *x_out = c->x + dx * (u - 0.5);
    *y_out = c->y + dx * (v - 0.5);
    return 1;
}

static int track_vortex(const double *re, const double *im, int n, double L,
                        const RawCore *cores, int n_raw, int sign,
                        double *prev_x, double *prev_y) {
    double dx = L / n;
    double best_d = 1e99, best_dx = 0.0, best_dy = 0.0;
    int best_ok = 0, found = 0;
    for (int c = 0; c < n_raw; ++c) {
        if (cores[c].q != sign) continue;
        double lx, ly;
        int ok = locate_subcell(re, im, n, dx, &cores[c], &lx, &ly);
        double ddx = disp_per(lx - *prev_x, L);
        double ddy = disp_per(ly - *prev_y, L);
        double d = hypot(ddx, ddy);
        if (d < best_d) {
            best_d = d; best_dx = ddx; best_dy = ddy;
            best_ok = ok; found = 1;
        }
    }
    if (!found) return -1;
    *prev_x += best_dx;
    *prev_y += best_dy;
    return best_ok;
}

typedef struct {
    double cx, cy;
    double Ebar, Ecore;
    double vx, vy;
    double Lspin20, Lspin28;
    double alpha2;   /* |Q2| / I2 using energy density weight (r < 20) */
    double theta2;   /* unwrapped orientation angle (rad) */
    double omega2;   /* finite-diff d(theta2)/dt */
} BarMeter;

/* Measure bar centroid, energy, momentum velocity, intrinsic spin, and quadrupole oval */
static void measure_bar(const double *f, const double *p, int n, double L,
                        BarSpec *bar, double R_meter, double dt_sample, BarMeter *out) {
    double dx = L / n;
    int mask = n - 1;
    double dA = dx * dx;
    double inv_4h2 = 1.0 / (4.0 * dx * dx);
    double inv_2h  = 1.0 / (2.0 * dx);

    /* Two-pass recentering matching follow.py moving_meter() */
    double cx = bar->cx, cy = bar->cy;
    for (int pass = 0; pass < 2; ++pass) {
        double sumE = 0.0, sumEx = 0.0, sumEy = 0.0;
        double R2 = R_meter * R_meter;
        int rad = (int)ceil((R_meter + 4.0) / dx);
        int ic = (int)llround(disp_per(cx, L) / dx + 0.5 * n);
        int jc = (int)llround(disp_per(cy, L) / dx + 0.5 * n);
        for (int dj = -rad; dj <= rad; ++dj) {
            int j = (jc + dj) & mask;
            double y = (j + 0.5 - 0.5 * n) * dx;
            double ry = disp_per(y - cy, L);
            if (fabs(ry) > R_meter) continue;
            int row = j * n, up = ((j + 1) & mask) * n, dn = ((j - 1) & mask) * n;
            for (int di = -rad; di <= rad; ++di) {
                int i = (ic + di) & mask;
                double x = (i + 0.5 - 0.5 * n) * dx;
                double rx = disp_per(x - cx, L);
                if (rx * rx + ry * ry >= R2) continue;
                int v = row + i;
                double q = f[v], s = q * q;
                double fl = f[row + ((i - 1) & mask)], fr = f[row + ((i + 1) & mask)];
                double fu = f[up + i], fd = f[dn + i];
                double e = 0.5 * p[v] * p[v] + s * (0.5 + s * (-0.25 + 0.18 * s))
                         + ((fl - q)*(fl - q) + (fr - q)*(fr - q)
                          + (fu - q)*(fu - q) + (fd - q)*(fd - q)) * inv_4h2;
                sumE  += e;
                sumEx += e * rx;
                sumEy += e * ry;
            }
        }
        if (sumE > 1e-12) {
            cx += sumEx / sumE;
            cy += sumEy / sumE;
        }
    }
    bar->cx = cx; bar->cy = cy;

    /* Final measurement pass about updated centroid (cx, cy) */
    double Ebar = 0.0, Ecore = 0.0, Px = 0.0, Py = 0.0;
    double L20 = 0.0, L28 = 0.0, Qre = 0.0, Qim = 0.0, I2 = 0.0;
    double R2 = R_meter * R_meter;
    double R20_2 = 20.0 * 20.0;
    double R16_2 = 16.0 * 16.0;
    int rad = (int)ceil((R_meter + 2.0) / dx);
    int ic = (int)llround(disp_per(cx, L) / dx + 0.5 * n);
    int jc = (int)llround(disp_per(cy, L) / dx + 0.5 * n);
    for (int dj = -rad; dj <= rad; ++dj) {
        int j = (jc + dj) & mask;
        double y = (j + 0.5 - 0.5 * n) * dx;
        double ry = disp_per(y - cy, L);
        if (fabs(ry) > R_meter) continue;
        int row = j * n, up = ((j + 1) & mask) * n, dn = ((j - 1) & mask) * n;
        for (int di = -rad; di <= rad; ++di) {
            int i = (ic + di) & mask;
            double x = (i + 0.5 - 0.5 * n) * dx;
            double rx = disp_per(x - cx, L);
            double r2 = rx * rx + ry * ry;
            if (r2 >= R2) continue;
            int v = row + i;
            double q = f[v], s = q * q, pv = p[v];
            double fl = f[row + ((i - 1) & mask)], fr = f[row + ((i + 1) & mask)];
            double fu = f[up + i], fd = f[dn + i];
            double e = 0.5 * pv * pv + s * (0.5 + s * (-0.25 + 0.18 * s))
                     + ((fl - q)*(fl - q) + (fr - q)*(fr - q)
                      + (fu - q)*(fu - q) + (fd - q)*(fd - q)) * inv_4h2;
            double dfdx = (fr - fl) * inv_2h;
            double dfdy = (fu - fd) * inv_2h;
            double px_loc = -pv * dfdx;
            double py_loc = -pv * dfdy;
            double l_loc = rx * py_loc - ry * px_loc;
            Ebar += e;
            Px += px_loc;
            Py += py_loc;
            L28 += l_loc;
            if (r2 < R20_2) {
                L20 += l_loc;
                Qre += e * (rx * rx - ry * ry);
                Qim += e * (2.0 * rx * ry);
                I2  += e * r2;
            }
            if (r2 < R16_2) Ecore += e;
        }
    }
    out->cx = cx; out->cy = cy;
    out->Ebar = Ebar * dA;
    out->Ecore = Ecore * dA;
    out->vx = (Ebar > 1e-12) ? (Px / Ebar) : 0.0;
    out->vy = (Ebar > 1e-12) ? (Py / Ebar) : 0.0;
    out->Lspin20 = L20 * dA;
    out->Lspin28 = L28 * dA;
    out->alpha2 = (I2 > 1e-12) ? (hypot(Qre, Qim) / I2) : 0.0;
    double raw_th = 0.5 * atan2(Qim, Qre);
    if (!bar->th_init) {
        bar->prev_th = raw_th;
        bar->th_init = 1;
        out->theta2 = raw_th;
        out->omega2 = 0.0;
    } else {
        /* Unwrap modulo pi (bar has 180-deg symmetry) */
        double dth = raw_th - fmod(bar->prev_th, M_PI);
        dth -= M_PI * rint(dth / M_PI);
        double new_th = bar->prev_th + dth;
        out->omega2 = (dt_sample > 0.0) ? (dth / dt_sample) : 0.0;
        bar->prev_th = new_th;
        out->theta2 = new_th;
    }
}

/* Exact total Hamiltonian, norm, and high-k fraction audit */
static void energy_audit(Engine *s, const double *f, const double *p,
                         const double *re, const double *im,
                         double *H_out, double *N_out, double *hk_out) {
    int n = s->n, count = s->count, mask = n - 1;
    double dA = s->dx * s->dx;
    double inv_2h2 = 1.0 / (2.0 * s->dx * s->dx);
    double *wrk_re = malloc(sizeof(double) * (size_t)count);
    double *wrk_im = malloc(sizeof(double) * (size_t)count);
    memcpy(wrk_re, re, sizeof(double) * (size_t)count);
    memcpy(wrk_im, im, sizeof(double) * (size_t)count);
    fft2d_full(s, wrk_re, wrk_im, FFT_FORWARD);
    double kin = 0.0, hk = 0.0;
    double inv_c = 1.0 / (double)count;
    for (int i = 0; i < count; ++i) {
        double pwr = (wrk_re[i] * wrk_re[i] + wrk_im[i] * wrk_im[i]) * inv_c;
        double ek = 0.5 * s->k2[i] * pwr;
        kin += ek;
        if (s->high_k[i]) hk += ek;
    }
    free(wrk_re); free(wrk_im);
    double pot = 0.0, norm = 0.0;
    for (int j = 0; j < n; ++j) {
        int row = j * n, dn = ((j - 1) & mask) * n;
        for (int i = 0; i < n; ++i) {
            int v = row + i;
            double q = f[v], q2 = q * q;
            double rho = re[v] * re[v] + im[v] * im[v];
            double dy = f[dn + i] - q;
            double dx_f = f[row + ((i - 1) & mask)] - q;
            double bonds = (dy * dy + dx_f * dx_f) * inv_2h2;
            double dens = 0.5 * p[v] * p[v] + q2 * (0.5 + q2 * (-0.25 + 0.18 * q2))
                        + bonds + 0.5 * s->u * (rho - 1.0) * (rho - 1.0)
                        + s->g * q2 * rho;
            pot += dens;
            norm += rho;
        }
    }
    double H = (kin + pot) * dA;
    *H_out = H;
    *N_out = norm * dA;
    *hk_out = (hk * dA) / H;
}

static void print_usage(void) {
    fprintf(stderr,
        "Usage: catalytic_2d --bin PATH --n N --L L --dt DT --end T --sample TS "
        "--mode on|off|erased --out CSV "
        "[--rmeter R] [--bar x0,y0,vy,spin] [--pair q,tx,ty,px,py]\n");
}

int main(int argc, char **argv) {
    const char *bin_path = NULL;
    const char *out_path = NULL;
    const char *mode = "on";
    int n = 256;
    double L = 128.0, dt = 0.05, t_end = 500.0, t_sample = 2.0;
    double R_meter = 28.8;
    double u = 0.05, g_base = 0.05;
    BarSpec bars[MAX_BARS]; int n_bars = 0;
    PairSpec pairs[MAX_VORT]; int n_pairs = 0;

    for (int a = 1; a < argc; ++a) {
        if (!strcmp(argv[a], "--bin") && a + 1 < argc) bin_path = argv[++a];
        else if (!strcmp(argv[a], "--out") && a + 1 < argc) out_path = argv[++a];
        else if (!strcmp(argv[a], "--mode") && a + 1 < argc) mode = argv[++a];
        else if (!strcmp(argv[a], "--n") && a + 1 < argc) n = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--L") && a + 1 < argc) L = atof(argv[++a]);
        else if (!strcmp(argv[a], "--dt") && a + 1 < argc) dt = atof(argv[++a]);
        else if (!strcmp(argv[a], "--end") && a + 1 < argc) t_end = atof(argv[++a]);
        else if (!strcmp(argv[a], "--sample") && a + 1 < argc) t_sample = atof(argv[++a]);
        else if (!strcmp(argv[a], "--rmeter") && a + 1 < argc) R_meter = atof(argv[++a]);
        else if (!strcmp(argv[a], "--bar") && a + 1 < argc) {
            if (n_bars >= MAX_BARS) { fprintf(stderr, "Too many bars\n"); return 1; }
            BarSpec *b = &bars[n_bars++];
            memset(b, 0, sizeof(*b));
            if (sscanf(argv[++a], "%lf,%lf,%lf,%d", &b->x0, &b->y0, &b->vy, &b->spin) != 4) {
                fprintf(stderr, "Bad --bar format\n"); return 1;
            }
            b->cx = b->x0; b->cy = b->y0;
        }
        else if (!strcmp(argv[a], "--pair") && a + 1 < argc) {
            if (n_pairs >= MAX_VORT) { fprintf(stderr, "Too many pairs\n"); return 1; }
            PairSpec *vp = &pairs[n_pairs++];
            memset(vp, 0, sizeof(*vp));
            if (sscanf(argv[++a], "%d,%lf,%lf,%lf,%lf",
                       &vp->q, &vp->tx, &vp->ty, &vp->px, &vp->py) != 5) {
                fprintf(stderr, "Bad --pair format\n"); return 1;
            }
            vp->cur_tx = vp->tx; vp->cur_ty = vp->ty;
            vp->cur_px = vp->px; vp->cur_py = vp->py;
        } else {
            print_usage(); return 1;
        }
    }
    if (!bin_path || !out_path) { print_usage(); return 1; }

    double g = (!strcmp(mode, "off")) ? 0.0 : g_base;
    Engine *eng = engine_create(n, L, dt, u, g);
    if (!eng) { fprintf(stderr, "Engine init failed\n"); return 1; }
    int count = eng->count;
    double dx = eng->dx;
    int steps_per_sample = (int)llround(t_sample / dt);
    int n_samples = (int)llround(t_end / t_sample);

    double *f0  = malloc(sizeof(double) * (size_t)count);
    double *p0  = malloc(sizeof(double) * (size_t)count);
    double *f   = calloc((size_t)count, sizeof(double));
    double *p   = calloc((size_t)count, sizeof(double));
    double *fl  = malloc(sizeof(double) * (size_t)count);
    double *pl  = malloc(sizeof(double) * (size_t)count);
    double *f_tmp = malloc(sizeof(double) * (size_t)count);
    double *p_tmp = malloc(sizeof(double) * (size_t)count);
    double *re  = malloc(sizeof(double) * (size_t)count);
    double *im  = calloc((size_t)count, sizeof(double));

    if (load_bar_bin(bin_path, n, L, f0, p0) != 0) return 1;

    /* Superpose all requested bars */
    for (int b = 0; b < n_bars; ++b) {
        if (bars[b].spin > 0) {
            /* CCW: reflect y -> -y (exact match to stir.py mode=="reverse") */
            for (int j = 0; j < n; ++j) {
                memcpy(f_tmp + (size_t)(n - 1 - j) * n, f0 + (size_t)j * n, sizeof(double) * (size_t)n);
                memcpy(p_tmp + (size_t)(n - 1 - j) * n, p0 + (size_t)j * n, sizeof(double) * (size_t)n);
            }
        } else {
            memcpy(f_tmp, f0, sizeof(double) * (size_t)count);
            memcpy(p_tmp, p0, sizeof(double) * (size_t)count);
        }
        lorentz_boost_bar(f_tmp, p_tmp, fl, pl, n, dx, bars[b].vy);
        int sx = (int)llround(bars[b].x0 / dx);
        int sy = (int)llround(bars[b].y0 / dx);
        if (fabs(sx * dx - bars[b].x0) > 1e-6 || fabs(sy * dx - bars[b].y0) > 1e-6) {
            fprintf(stderr, "Warning: bar %d snapped to lattice (%.3f, %.3f)\n", b, sx*dx, sy*dx);
            bars[b].cx = sx * dx; bars[b].cy = sy * dx;
        }
        int mask = n - 1;
        for (int j = 0; j < n; ++j) {
            int jd = (j + sy) & mask;
            for (int i = 0; i < n; ++i) {
                int id = (i + sx) & mask;
                f[jd * n + id] += fl[j * n + i];
                p[jd * n + id] += pl[j * n + i];
            }
        }
    }
    free(f0); free(p0); free(fl); free(pl); free(f_tmp); free(p_tmp);

    /* Solve stationary fluid ground state around initial scalar bar(s) at g_base (same in all modes!) */
    double prep_res = solve_fluid_ground(eng, f, re, g_base);
    memset(im, 0, sizeof(double) * (size_t)count);

    /* Imprint all neutral vortex pairs multiplicatively */
    for (int k = 0; k < n_pairs; ++k) {
        imprint_pair(re, im, n, L, eng->xi, pairs[k].q,
                     pairs[k].tx, pairs[k].ty, pairs[k].px, pairs[k].py);
    }
    /* Normalize mean density to 1.0 */
    double mean_rho = 0.0;
    for (int i = 0; i < count; ++i) mean_rho += re[i] * re[i] + im[i] * im[i];
    mean_rho /= (double)count;
    double inv_rms = 1.0 / sqrt(mean_rho);
    for (int i = 0; i < count; ++i) { re[i] *= inv_rms; im[i] *= inv_rms; }

    /* Zero-winding null control: erase phase while keeping exact density holes! */
    if (!strcmp(mode, "erased")) {
        for (int i = 0; i < count; ++i) {
            re[i] = hypot(re[i], im[i]);
            im[i] = 0.0;
        }
    }

    FILE *csv = fopen(out_path, "w");
    if (!csv) { fprintf(stderr, "Cannot open output %s\n", out_path); return 1; }

    /* CSV Header */
    fprintf(csv, "t,cores,conf,sum_q,H,N,high_k");
    for (int b = 0; b < n_bars; ++b) {
        fprintf(csv, ",b%d_x,b%d_y,b%d_E,b%d_Ecore,b%d_vx,b%d_vy,b%d_L20,b%d_L28,b%d_alpha2,b%d_theta2,b%d_omega2",
                b,b,b,b,b,b,b,b,b,b,b);
    }
    for (int k = 0; k < n_pairs; ++k) {
        fprintf(csv, ",v%d_x,v%d_y,v%d_ok", k, k, k);
    }
    fprintf(csv, "\n");

    RawCore raw[MAX_RAW_CORES];
    double H0 = 0.0, N0 = 0.0, max_dH = 0.0, max_dN = 0.0, max_hk = 0.0;
    int expected_cores = (!strcmp(mode, "erased")) ? 0 : 2 * n_pairs;
    int core_count_intact = 1;

    for (int s = 0; s <= n_samples; ++s) {
        double t = s * t_sample;
        int n_conf = 0, sum_q = 0;
        int n_raw = detect_windings(re, im, n, L, eng->xi, raw, MAX_RAW_CORES, &n_conf, &sum_q);
        if (n_raw != expected_cores || sum_q != 0) core_count_intact = 0;

        double H = NAN, N = NAN, hk = NAN;
        if (s % 5 == 0 || s == n_samples) {
            energy_audit(eng, f, p, re, im, &H, &N, &hk);
            if (s == 0) { H0 = H; N0 = N; }
            double dH = fabs(H / H0 - 1.0);
            double dN = fabs(N / N0 - 1.0);
            if (dH > max_dH) max_dH = dH;
            if (dN > max_dN) max_dN = dN;
            if (hk > max_hk) max_hk = hk;
        }
        fprintf(csv, "%.2f,%d,%d,%d,%.10f,%.10f,%.6e", t, n_raw, n_conf, sum_q, H, N, hk);

        for (int b = 0; b < n_bars; ++b) {
            BarMeter bm;
            measure_bar(f, p, n, L, &bars[b], R_meter, (s == 0) ? 0.0 : t_sample, &bm);
            fprintf(csv, ",%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.6f",
                    bm.cx, bm.cy, bm.Ebar, bm.Ecore, bm.vx, bm.vy,
                    bm.Lspin20, bm.Lspin28, bm.alpha2, bm.theta2, bm.omega2);
        }
        for (int k = 0; k < n_pairs; ++k) {
            int ok = track_vortex(re, im, n, L, raw, n_raw, pairs[k].q,
                                  &pairs[k].cur_tx, &pairs[k].cur_ty);
            fprintf(csv, ",%.5f,%.5f,%d", pairs[k].cur_tx, pairs[k].cur_ty, ok);
        }
        fprintf(csv, "\n");

        if (s < n_samples) {
            engine_advance(eng, f, p, re, im, steps_per_sample);
        }
    }
    fclose(csv);

    printf("DONE %s | mode=%s n=%d L=%.0f dt=%.4f end=%.0f | prep_res=%.2e | intact=%d | max_dH=%.3e max_dN=%.3e max_hk=%.3e\n",
           out_path, mode, n, L, dt, t_end, prep_res, core_count_intact, max_dH, max_dN, max_hk);

    free(f); free(p); free(re); free(im);
    engine_destroy(eng);
    return 0;
}
