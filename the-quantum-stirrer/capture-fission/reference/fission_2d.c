/*
 * fission_2d.c — Standalone 2+1D coupled phi^6 scalar + Gross-Pitaevskii solver
 * with full 2D multi-lump Voronoi oscillon tracking and PPM frame rendering
 * for the Centrifugal Oscillon Fission Audit.
 *
 * PDE (exact match to coupled.c / catalytic_2d.c):
 *   d_tt phi = lap(phi) + phi * (-1 + phi^2 * (1 - 1.08*phi^2) - 2*g*|psi|^2)
 *   i d_t psi = [-0.5 * lap + u*(|psi|^2 - 1) + g*phi^2] psi
 * with u = 0.05, g = 0.05 (or 0 in off control), xi = sqrt(10).
 *
 * Compile:
 *   clang -O3 -Wall -Wextra -framework Accelerate -lm fission_2d.c -o fission_2d
 */
#include <Accelerate/Accelerate.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_VORT 8
#define MAX_RAW_CORES 512
#define MAX_PEAKS 16

typedef struct {
    int q;
    double tx, ty, px, py;
    double cur_tx, cur_ty;
} PairSpec;

typedef struct {
    int q;
    double x, y;
    int confirmed;
} RawCore;

typedef struct {
    double cx, cy;
    double E, Etight, peak;
    double vx, vy, L, alpha2;
} LumpInfo;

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
    s->phase  = malloc(bytes); s->sine   = malloc(bytes); s->cosine = malloc(bytes);
    s->kin_re = malloc(bytes); s->kin_im = malloc(bytes); s->k2     = malloc(bytes);
    s->high_k = malloc((size_t)s->count);
    s->tmp_re = malloc(bytes); s->tmp_im = malloc(bytes);
    if (!s->fft || !s->phase || !s->sine || !s->cosine || !s->kin_re ||
        !s->kin_im || !s->k2 || !s->high_k || !s->tmp_re || !s->tmp_im) {
        engine_destroy(s); return NULL;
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

static void kick(Engine *s, const double *restrict f, double *restrict p,
                 double *restrict re, double *restrict im, double h) {
    int n = s->n, mask = n - 1;
    double ih2 = 1.0 / (s->dx * s->dx);
    double u = s->u, g = s->g;
    for (int j = 0; j < n; ++j) {
        int row = j * n, up = ((j + 1) & mask) * n, dn = ((j - 1) & mask) * n;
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

static void engine_advance(Engine *s, double *f, double *p, double *re, double *im, int steps) {
    if (steps < 1) return;
    int n = s->n, pow2 = s->power, count = s->count;
    kick(s, f, p, re, im, 0.5 * s->dt);
    for (int step = 0; step < steps; ++step) {
        for (int i = 0; i < count; ++i) f[i] += s->dt * p[i];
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

static void free_accel(const double *f, double *acc, int n, double dx) {
    int mask = n - 1;
    double ih2 = 1.0 / (dx * dx);
    for (int j = 0; j < n; ++j) {
        int row = j * n, up = ((j + 1) & mask) * n, dn = ((j - 1) & mask) * n;
        for (int i = 0; i < n; ++i) {
            int v = row + i;
            double q = f[v], q2 = q * q;
            double lap = (f[row + ((i + 1) & mask)] + f[row + ((i - 1) & mask)]
                        + f[up + i] + f[dn + i] - 4.0 * q) * ih2;
            acc[v] = lap + q * (-1.0 + q2 * (1.0 - 1.08 * q2));
        }
    }
}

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
    for (int j = 0; j < n; ++j) { ys[j] = (j + 0.5 - 0.5 * n) * dx; order[j] = j; }
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b < n; ++b)
            if (fabs(ys[order[b]]) < fabs(ys[order[a]])) {
                int tmp = order[a]; order[a] = order[b]; order[b] = tmp;
            }
    double *f = malloc(sizeof(double) * (size_t)count);
    double *p = malloc(sizeof(double) * (size_t)count);
    double *acc = malloc(sizeof(double) * (size_t)count);
    double r_max = 54.0;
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
            int r0 = (i0 - 1) & (n - 1), r1 = i0 & (n - 1);
            int r2 = (i0 + 1) & (n - 1), r3 = (i0 + 2) & (n - 1);
            double w0 = -u * (u - 1.0) * (u - 2.0) / 6.0;
            double w1 =  3.0 * (u + 1.0) * (u - 1.0) * (u - 2.0) / 6.0;
            double w2 = -3.0 * (u + 1.0) * u * (u - 2.0) / 6.0;
            double w3 =  (u + 1.0) * u * (u - 1.0) / 6.0;
            double d0 = (-3.0 * u * u + 6.0 * u - 2.0) / (6.0 * dx);
            double d1 = ( 9.0 * u * u - 12.0 * u - 3.0) / (6.0 * dx);
            double d2 = (-9.0 * u * u + 6.0 * u + 6.0) / (6.0 * dx);
            double d3 = ( 3.0 * u * u - 1.0) / (6.0 * dx);
            for (int i = 0; i < n; ++i) {
                f_lab[j * n + i] = w0*f[r0*n+i] + w1*f[r1*n+i] + w2*f[r2*n+i] + w3*f[r3*n+i];
                double pval = w0*p[r0*n+i] + w1*p[r1*n+i] + w2*p[r2*n+i] + w3*p[r3*n+i];
                double dfdy = d0*f[r0*n+i] + d1*f[r1*n+i] + d2*f[r2*n+i] + d3*f[r3*n+i];
                p_lab[j * n + i] = gamma * (pval - speed * dfdy);
            }
        }
    }
    free(ys); free(order); free(f); free(p); free(acc);
}

static int load_bar_bin(const char *path, int n_dst, double L_dst, double *f_out, double *p_out) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); return -1; }
    int n_src = 0; double L_src = 0.0;
    if (fread(&n_src, sizeof(int), 1, fp) != 1 || fread(&L_src, sizeof(double), 1, fp) != 1) {
        fclose(fp); return -1;
    }
    if (fabs(L_src / n_src - L_dst / n_dst) > 1e-9 || n_src > n_dst) {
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

static double solve_fluid_ground(Engine *s, const double *f, double *amp, double prep_g) {
    int count = s->count;
    double u = s->u, inv_n = 1.0 / (double)count;
    double *vpot = malloc(sizeof(double) * (size_t)count);
    double vmax = 0.0;
    for (int i = 0; i < count; ++i) {
        amp[i] = 1.0; vpot[i] = prep_g * f[i] * f[i];
        if (vpot[i] > vmax) vmax = vpot[i];
    }
    double c0 = 2.0 * u + (0.5 * vmax > 0.01 ? 0.5 * vmax : 0.01);
    double *ha = malloc(sizeof(double) * (size_t)count);
    double *res = malloc(sizeof(double) * (size_t)count);
    double *wrk_re = malloc(sizeof(double) * (size_t)count);
    double *wrk_im = malloc(sizeof(double) * (size_t)count);
    double err = 1.0;
    for (int step = 0; step < 300; ++step) {
        memcpy(wrk_re, amp, sizeof(double) * (size_t)count);
        memset(wrk_im, 0, sizeof(double) * (size_t)count);
        fft2d_full(s, wrk_re, wrk_im, FFT_FORWARD);
        for (int i = 0; i < count; ++i) {
            double fac = 0.5 * s->k2[i] * inv_n;
            wrk_re[i] *= fac; wrk_im[i] *= fac;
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
            if (fabs(res[i]) > err) err = fabs(res[i]);
        }
        if (err < 1e-10) break;
        memcpy(wrk_re, res, sizeof(double) * (size_t)count);
        memset(wrk_im, 0, sizeof(double) * (size_t)count);
        fft2d_full(s, wrk_re, wrk_im, FFT_FORWARD);
        for (int i = 0; i < count; ++i) {
            double fac = inv_n / (0.5 * s->k2[i] + c0);
            wrk_re[i] *= fac; wrk_im[i] *= fac;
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

static void imprint_pair(double *re, double *im, int n, double L, double xi,
                         int q, double tx, double ty, double px, double py) {
    double dx = L / n, k = 2.0 * M_PI / L;
    if (fabs(ty - py) < 1e-9) {
        double x_plus = (q > 0) ? tx : px, x_minus = (q > 0) ? px : tx;
        double half = 0.5 * (x_plus - x_minus), xm = 0.5 * (x_plus + x_minus);
        double ck = cos(k * half), sk = sin(k * half);
        double w2 = 2.0 * xi * xi * k * k * sk * sk;
        for (int j = 0; j < n; ++j) {
            double y = (j + 0.5 - 0.5 * n) * dx, Y = k * (y - ty);
            double cY = cos(Y), sY = sin(Y);
            for (int i = 0; i < n; ++i) {
                double x = (i + 0.5 - 0.5 * n) * dx, X = k * (x - xm);
                double fr = ck + 1.0 - cos(X) - cY, fi = sk * sY;
                double inv = 1.0 / sqrt(fr * fr + fi * fi + w2);
                double zr = fr * inv, zi = fi * inv;
                int v = j * n + i;
                double a = re[v], b = im[v];
                re[v] = a * zr - b * zi; im[v] = a * zi + b * zr;
            }
        }
    } else {
        fprintf(stderr, "Error: pair must have ty==py\n"); exit(1);
    }
}

static double wrap_angle(double a) { return a - 2.0 * M_PI * rint(a / (2.0 * M_PI)); }

static int detect_windings(const double *re, const double *im, int n, double L, double xi,
                           RawCore *cores, int max_cores, int *n_conf_out, int *sum_q_out) {
    double dx = L / n;
    int count = n * n, mask = n - 1;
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
        int pad = (int)llround(xi / dx); if (pad < 1) pad = 1;
        for (int c = 0; c < n_raw; ++c) {
            int i = ((int)llround(cores[c].x / dx) + n / 2 - 1) & mask;
            int j = ((int)llround(cores[c].y / dx) + n / 2 - 1) & mask;
            int nz = 0;
            for (int dj = -pad; dj <= pad; ++dj) {
                int jj = (j + dj) & mask;
                for (int di = -pad; di <= pad; ++di)
                    if (qmap[jj * n + ((i + di) & mask)] != 0) nz++;
            }
            if (nz != 1) continue;
            int side = 2 * pad + 1, perim = 4 * side;
            double min_rho = 1e9, max_link = 0.0, ang_sum = 0.0;
            int prev_i = 0, prev_j = 0;
            for (int s = 0; s <= perim; ++s) {
                int ci, cj, k = s % perim;
                if (k < side)          { cj = j - pad;          ci = i - pad + k; }
                else if (k < 2 * side) { cj = j - pad + (k - side); ci = i + pad + 1; }
                else if (k < 3 * side) { cj = j + pad + 1;      ci = i + pad + 1 - (k - 2 * side); }
                else                   { cj = j + pad + 1 - (k - 3 * side); ci = i - pad; }
                ci &= mask; cj &= mask;
                int v = cj * n + ci;
                if (s < perim) {
                    double rho = re[v] * re[v] + im[v] * im[v];
                    if (rho < min_rho) min_rho = rho;
                }
                if (s > 0) {
                    int vp = prev_j * n + prev_i;
                    double cr = re[v]*re[vp] + im[v]*im[vp];
                    double ci2 = im[v]*re[vp] - re[v]*im[vp];
                    double dth = atan2(ci2, cr);
                    if (fabs(dth) > max_link) max_link = fabs(dth);
                    ang_sum += dth;
                }
                prev_i = ci; prev_j = cj;
            }
            if (min_rho > 0.10 && max_link < 0.8 * M_PI &&
                (int)llround(ang_sum / (2.0 * M_PI)) == cores[c].q) {
                cores[c].confirmed = 1; n_conf++;
            }
        }
    }
    free(ph); free(qmap);
    *n_conf_out = n_conf; *sum_q_out = sum_q;
    return n_raw;
}

static int locate_subcell(const double *re, const double *im, int n, double dx,
                          const RawCore *c, double *x_out, double *y_out) {
    int mask = n - 1;
    int i = ((int)llround(c->x / dx) + n / 2 - 1) & mask;
    int j = ((int)llround(c->y / dx) + n / 2 - 1) & mask;
    int i1 = (i + 1) & mask, j1 = (j + 1) & mask;
    double ar = re[j*n+i], ai = im[j*n+i];
    double br = re[j*n+i1] - ar, bi = im[j*n+i1] - ai;
    double cr = re[j1*n+i] - ar, ci = im[j1*n+i] - ai;
    double dr = re[j1*n+i1] - ar - br - cr, di = im[j1*n+i1] - ai - bi - ci;
    double u = 0.5, v = 0.5;
    for (int it = 0; it < 8; ++it) {
        double vr = ar + br*u + cr*v + dr*u*v, vi = ai + bi*u + ci*v + di*u*v;
        if (vr*vr + vi*vi < 1e-22) break;
        double dur = br + dr*v, dui = bi + di*v, dvr = cr + dr*u, dvi = ci + di*u;
        double det = dur*dvi - dui*dvr;
        if (fabs(det) < 1e-15) break;
        u -= (vr*dvi - vi*dvr) / det; v -= (dur*vi - dui*vr) / det;
    }
    double vr = ar + br*u + cr*v + dr*u*v, vi = ai + bi*u + ci*v + di*u*v;
    int ok = (u >= -1e-6 && v >= -1e-6 && u <= 1.0 + 1e-6 && v <= 1.0 + 1e-6 && hypot(vr, vi) < 1e-8);
    if (!ok) { *x_out = c->x; *y_out = c->y; return 0; }
    *x_out = c->x + dx * (u - 0.5); *y_out = c->y + dx * (v - 0.5);
    return 1;
}

static int track_vortex(const double *re, const double *im, int n, double L,
                        const RawCore *cores, int n_raw, int sign,
                        double *prev_x, double *prev_y) {
    double dx = L / n, best_d = 1e99, best_dx = 0.0, best_dy = 0.0;
    int best_ok = 0, found = 0;
    for (int c = 0; c < n_raw; ++c) {
        if (cores[c].q != sign) continue;
        double lx, ly;
        int ok = locate_subcell(re, im, n, dx, &cores[c], &lx, &ly);
        double ddx = disp_per(lx - *prev_x, L), ddy = disp_per(ly - *prev_y, L);
        double d = hypot(ddx, ddy);
        if (d < best_d) { best_d = d; best_dx = ddx; best_dy = ddy; best_ok = ok; found = 1; }
    }
    if (!found) return -1;
    *prev_x += best_dx; *prev_y += best_dy;
    return best_ok;
}

/* Compute full 2D scalar energy density map + total scalar energy */
static double compute_scalar_energy_map(const double *f, const double *p, int n, double L, double *Emap) {
    double dx = L / n, inv_4h2 = 1.0 / (4.0 * dx * dx), sum = 0.0;
    int mask = n - 1;
    for (int j = 0; j < n; ++j) {
        int row = j * n, up = ((j + 1) & mask) * n, dn = ((j - 1) & mask) * n;
        for (int i = 0; i < n; ++i) {
            int v = row + i;
            double q = f[v], s = q * q, pv = p[v];
            double fl = f[row + ((i - 1) & mask)], fr = f[row + ((i + 1) & mask)];
            double fu = f[up + i], fd = f[dn + i];
            double e = 0.5 * pv * pv + s * (0.5 + s * (-0.25 + 0.18 * s))
                     + ((fl - q)*(fl - q) + (fr - q)*(fr - q)
                      + (fu - q)*(fu - q) + (fd - q)*(fd - q)) * inv_4h2;
            Emap[v] = e;
            sum += e;
        }
    }
    return sum * dx * dx;
}

/* Smooth 2D scalar energy map (separable periodic boxcar of half-width hw_phys) and detect
 * all distinct compact oscillon lumps using Voronoi partitioning (zero double counting!). */
static int detect_lumps(const double *f, const double *p, const double *Emap,
                        int n, double L, double *sm1, double *sm2,
                        LumpInfo *lumps_out, int max_out, double *E_rad_out, double E_tot) {
    double dx = L / n, dA = dx * dx, inv_2h = 1.0 / (2.0 * dx);
    int mask = n - 1;
    int hw = (int)llround(2.5 / dx); /* 2.5-unit smoothing radius eliminates breathing dips inside 1 lump */
    if (hw < 1) hw = 1;
    double inv_w = 1.0 / (double)(2 * hw + 1);

    /* Horizontal periodic boxcar */
    for (int j = 0; j < n; ++j) {
        const double *src = Emap + (size_t)j * n;
        double *dst = sm1 + (size_t)j * n;
        double acc = 0.0;
        for (int d = -hw; d <= hw; ++d) acc += src[d & mask];
        dst[0] = acc * inv_w;
        for (int i = 1; i < n; ++i) {
            acc += src[(i + hw) & mask] - src[(i - hw - 1) & mask];
            dst[i] = acc * inv_w;
        }
    }
    /* Vertical periodic boxcar */
    for (int i = 0; i < n; ++i) {
        double acc = 0.0;
        for (int d = -hw; d <= hw; ++d) acc += sm1[(size_t)(d & mask) * n + i];
        sm2[i] = acc * inv_w;
        for (int j = 1; j < n; ++j) {
            acc += sm1[(size_t)((j + hw) & mask) * n + i]
                 - sm1[(size_t)((j - hw - 1) & mask) * n + i];
            sm2[(size_t)j * n + i] = acc * inv_w;
        }
    }

    /* Periodic 4-neighbor BFS connected-component labeling on sm2 > 0.05
     * (guarantees 1 intact rotating bar = EXACTLY 1 connected island, splitting
     * into 2 islands only when the neck genuinely pinches below 0.05!) */
    int count = n * n;
    int *comp = malloc(sizeof(int) * (size_t)count);
    int *queue = malloc(sizeof(int) * (size_t)count);
    for (int i = 0; i < count; ++i) comp[i] = -1;
    double px[MAX_PEAKS], py[MAX_PEAKS];
    int n_pk = 0;
    double thresh = 0.05;
    for (int seed = 0; seed < count; ++seed) {
        if (sm2[seed] <= thresh || comp[seed] >= 0) continue;
        int cid = n_pk;
        int qh = 0, qt = 0;
        comp[seed] = cid;
        queue[qt++] = seed;
        int sj = seed / n, si = seed % n;
        double ref_x = (si + 0.5 - 0.5 * n) * dx;
        double ref_y = (sj + 0.5 - 0.5 * n) * dx;
        double wsum = 0.0, dxsum = 0.0, dysum = 0.0;
        while (qh < qt) {
            int cur = queue[qh++];
            int cj = cur / n, ci = cur % n;
            double x = (ci + 0.5 - 0.5 * n) * dx;
            double y = (cj + 0.5 - 0.5 * n) * dx;
            double w = sm2[cur];
            wsum += w;
            dxsum += w * disp_per(x - ref_x, L);
            dysum += w * disp_per(y - ref_y, L);
            int nbrs[4] = {
                cj * n + ((ci + 1) & mask),
                cj * n + ((ci - 1) & mask),
                ((cj + 1) & mask) * n + ci,
                ((cj - 1) & mask) * n + ci
            };
            for (int k = 0; k < 4; ++k) {
                int nb = nbrs[k];
                if (sm2[nb] > thresh && comp[nb] < 0) {
                    comp[nb] = cid;
                    queue[qt++] = nb;
                }
            }
        }
        /* Keep component if its integrated smoothed energy > 2.0 and slots remain */
        if (wsum * dA > 2.0 && n_pk < MAX_PEAKS) {
            px[n_pk] = disp_per(ref_x + dxsum / wsum, L);
            py[n_pk] = disp_per(ref_y + dysum / wsum, L);
            n_pk++;
        }
    }
    free(comp); free(queue);

    /* Two-pass Voronoi integration inside R_disk = 24.0 around each connected island */
    double R_disk = 24.0, R_tight = 12.0;
    double cx[MAX_PEAKS], cy[MAX_PEAKS];
    for (int m = 0; m < n_pk; ++m) { cx[m] = px[m]; cy[m] = py[m]; }

    /* Pass 1: refine Voronoi centroids */
    double sumE[MAX_PEAKS] = {0}, sumEx[MAX_PEAKS] = {0}, sumEy[MAX_PEAKS] = {0};
    for (int j = 0; j < n; ++j) {
        double y = (j + 0.5 - 0.5 * n) * dx;
        for (int i = 0; i < n; ++i) {
            double e = Emap[(size_t)j * n + i];
            if (e < 1e-6) continue;
            double x = (i + 0.5 - 0.5 * n) * dx;
            int owner = -1; double best_r2 = R_disk * R_disk;
            double orx = 0.0, ory = 0.0;
            for (int m = 0; m < n_pk; ++m) {
                double rx = disp_per(x - cx[m], L), ry = disp_per(y - cy[m], L);
                double r2 = rx * rx + ry * ry;
                if (r2 < best_r2) { best_r2 = r2; owner = m; orx = rx; ory = ry; }
            }
            if (owner >= 0) {
                sumE[owner] += e; sumEx[owner] += e * orx; sumEy[owner] += e * ory;
            }
        }
    }
    for (int m = 0; m < n_pk; ++m) {
        if (sumE[m] > 1e-12) {
            cx[m] = disp_per(cx[m] + sumEx[m] / sumE[m], L);
            cy[m] = disp_per(cy[m] + sumEy[m] / sumE[m], L);
        }
    }

    /* Pass 2: measure E, Etight, peak, vx, vy, L, alpha2 for each Voronoi lump */
    double E[MAX_PEAKS]={0}, Et[MAX_PEAKS]={0}, pkE[MAX_PEAKS]={0};
    double Px[MAX_PEAKS]={0}, Py[MAX_PEAKS]={0}, Lz[MAX_PEAKS]={0};
    double Qre[MAX_PEAKS]={0}, Qim[MAX_PEAKS]={0}, I2[MAX_PEAKS]={0};
    for (int j = 0; j < n; ++j) {
        double y = (j + 0.5 - 0.5 * n) * dx;
        int row = j * n, up = ((j + 1) & mask) * n, dn = ((j - 1) & mask) * n;
        for (int i = 0; i < n; ++i) {
            double e = Emap[(size_t)row + i];
            if (e < 1e-6) continue;
            double x = (i + 0.5 - 0.5 * n) * dx;
            int owner = -1; double best_r2 = R_disk * R_disk;
            double orx = 0.0, ory = 0.0;
            for (int m = 0; m < n_pk; ++m) {
                double rx = disp_per(x - cx[m], L), ry = disp_per(y - cy[m], L);
                double r2 = rx * rx + ry * ry;
                if (r2 < best_r2) { best_r2 = r2; owner = m; orx = rx; ory = ry; }
            }
            if (owner >= 0) {
                int v = row + i;
                double fl = f[row + ((i - 1) & mask)], fr = f[row + ((i + 1) & mask)];
                double fu = f[up + i], fd = f[dn + i];
                double px_loc = -p[v] * (fr - fl) * inv_2h;
                double py_loc = -p[v] * (fu - fd) * inv_2h;
                E[owner] += e;
                if (best_r2 < R_tight * R_tight) Et[owner] += e;
                if (e > pkE[owner]) pkE[owner] = e;
                Px[owner] += px_loc; Py[owner] += py_loc;
                Lz[owner] += orx * py_loc - ory * px_loc;
                Qre[owner] += e * (orx * orx - ory * ory);
                Qim[owner] += e * (2.0 * orx * ory);
                I2[owner]  += e * best_r2;
            }
        }
    }

    /* Filter to genuine compact oscillon lumps (E >= 8.0) and sort by E descending */
    LumpInfo tmp[MAX_PEAKS];
    int n_valid = 0;
    double E_in_lumps = 0.0;
    for (int m = 0; m < n_pk; ++m) {
        double Em = E[m] * dA;
        if (Em < 8.0) continue;
        tmp[n_valid].cx = cx[m]; tmp[n_valid].cy = cy[m];
        tmp[n_valid].E = Em; tmp[n_valid].Etight = Et[m] * dA;
        tmp[n_valid].peak = pkE[m];
        tmp[n_valid].vx = Px[m] / E[m]; tmp[n_valid].vy = Py[m] / E[m];
        tmp[n_valid].L = Lz[m] * dA;
        tmp[n_valid].alpha2 = (I2[m] > 1e-12) ? (hypot(Qre[m], Qim[m]) / I2[m]) : 0.0;
        E_in_lumps += Em;
        n_valid++;
    }
    for (int a = 0; a < n_valid; ++a)
        for (int b = a + 1; b < n_valid; ++b)
            if (tmp[b].E > tmp[a].E) {
                LumpInfo sw = tmp[a]; tmp[a] = tmp[b]; tmp[b] = sw;
            }
    int n_copy = n_valid < max_out ? n_valid : max_out;
    for (int k = 0; k < n_copy; ++k) lumps_out[k] = tmp[k];
    *E_rad_out = E_tot - E_in_lumps;
    return n_valid;
}

/* Whole-bar tracker (R=28.8 about tracked center) matching catalytic_2d.c */
static void measure_whole_bar(const double *f, const double *p, const double *Emap,
                              int n, double L, double *bcx, double *bcy,
                              double *E28, double *E16, double *L20, double *L28, double *a2) {
    double dx = L / n, dA = dx * dx, inv_2h = 1.0 / (2.0 * dx);
    int mask = n - 1;
    double cx = *bcx, cy = *bcy, R = 28.8;
    for (int pass = 0; pass < 2; ++pass) {
        double sE = 0, sEx = 0, sEy = 0;
        int rad = (int)ceil((R + 3.0) / dx);
        int ic = (int)llround(disp_per(cx, L) / dx + 0.5 * n);
        int jc = (int)llround(disp_per(cy, L) / dx + 0.5 * n);
        for (int dj = -rad; dj <= rad; ++dj) {
            int j = (jc + dj) & mask;
            double ry = disp_per((j + 0.5 - 0.5 * n) * dx - cy, L);
            if (fabs(ry) > R) continue;
            for (int di = -rad; di <= rad; ++di) {
                int i = (ic + di) & mask;
                double rx = disp_per((i + 0.5 - 0.5 * n) * dx - cx, L);
                if (rx*rx + ry*ry >= R*R) continue;
                double e = Emap[(size_t)j * n + i];
                sE += e; sEx += e * rx; sEy += e * ry;
            }
        }
        if (sE > 1e-12) { cx += sEx / sE; cy += sEy / sE; }
    }
    *bcx = cx; *bcy = cy;
    double e28=0, e16=0, l20=0, l28=0, qre=0, qim=0, i2=0;
    int rad = (int)ceil((R + 2.0) / dx);
    int ic = (int)llround(disp_per(cx, L) / dx + 0.5 * n);
    int jc = (int)llround(disp_per(cy, L) / dx + 0.5 * n);
    for (int dj = -rad; dj <= rad; ++dj) {
        int j = (jc + dj) & mask;
        double ry = disp_per((j + 0.5 - 0.5 * n) * dx - cy, L);
        if (fabs(ry) > R) continue;
        int row = j * n, up = ((j + 1) & mask) * n, dn = ((j - 1) & mask) * n;
        for (int di = -rad; di <= rad; ++di) {
            int i = (ic + di) & mask;
            double rx = disp_per((i + 0.5 - 0.5 * n) * dx - cx, L);
            double r2 = rx*rx + ry*ry;
            if (r2 >= R*R) continue;
            int v = row + i;
            double e = Emap[v];
            double fl = f[row + ((i - 1) & mask)], fr = f[row + ((i + 1) & mask)];
            double fu = f[up + i], fd = f[dn + i];
            double l_loc = rx * (-p[v]*(fu-fd)*inv_2h) - ry * (-p[v]*(fr-fl)*inv_2h);
            e28 += e; l28 += l_loc;
            if (r2 < 256.0) e16 += e;
            if (r2 < 400.0) { l20 += l_loc; qre += e*(rx*rx - ry*ry); qim += e*(2*rx*ry); i2 += e*r2; }
        }
    }
    *E28 = e28*dA; *E16 = e16*dA; *L20 = l20*dA; *L28 = l28*dA;
    *a2 = (i2 > 1e-12) ? (hypot(qre, qim) / i2) : 0.0;
}

static void energy_audit(Engine *s, const double *f, const double *p,
                         const double *re, const double *im,
                         double *H_out, double *N_out, double *hk_out) {
    int n = s->n, count = s->count, mask = n - 1;
    double dA = s->dx * s->dx, inv_2h2 = 1.0 / (2.0 * s->dx * s->dx);
    double *wrk_re = malloc(sizeof(double) * (size_t)count);
    double *wrk_im = malloc(sizeof(double) * (size_t)count);
    memcpy(wrk_re, re, sizeof(double) * (size_t)count);
    memcpy(wrk_im, im, sizeof(double) * (size_t)count);
    fft2d_full(s, wrk_re, wrk_im, FFT_FORWARD);
    double kin = 0.0, hk = 0.0, inv_c = 1.0 / (double)count;
    for (int i = 0; i < count; ++i) {
        double ek = 0.5 * s->k2[i] * (wrk_re[i]*wrk_re[i] + wrk_im[i]*wrk_im[i]) * inv_c;
        kin += ek; if (s->high_k[i]) hk += ek;
    }
    free(wrk_re); free(wrk_im);
    double pot = 0.0, norm = 0.0;
    for (int j = 0; j < n; ++j) {
        int row = j * n, dn = ((j - 1) & mask) * n;
        for (int i = 0; i < n; ++i) {
            int v = row + i;
            double q = f[v], q2 = q * q, rho = re[v]*re[v] + im[v]*im[v];
            double dy = f[dn + i] - q, dx_f = f[row + ((i - 1) & mask)] - q;
            pot += 0.5*p[v]*p[v] + q2*(0.5 + q2*(-0.25 + 0.18*q2))
                 + (dy*dy + dx_f*dx_f)*inv_2h2 + 0.5*s->u*(rho - 1.0)*(rho - 1.0)
                 + s->g*q2*rho;
            norm += rho;
        }
    }
    double H = (kin + pot) * dA;
    *H_out = H; *N_out = norm * dA; *hk_out = (hk * dA) / H;
}

static unsigned char clamp_u8(double v) {
    if (v <= 0.0) return 0;
    if (v >= 255.0) return 255;
    return (unsigned char)(v + 0.5);
}

/* Render crisp RGB PPM snapshot of [xmin,xmax] x [ymin,ymax] (y pointing UP!) */
static void save_ppm_frame(const char *dir, int frame_idx,
                           const double *Emap, const double *re, const double *im,
                           int n, double L, double xmin, double xmax, double ymin, double ymax,
                           const RawCore *cores, int n_raw) {
    double dx = L / n;
    int mask = n - 1;
    int ix0 = (int)llround(xmin / dx + 0.5 * n);
    int ix1 = (int)llround(xmax / dx + 0.5 * n);
    int iy0 = (int)llround(ymin / dx + 0.5 * n);
    int iy1 = (int)llround(ymax / dx + 0.5 * n);
    int W = ix1 - ix0, H = iy1 - iy0;
    if (W < 4 || H < 4) return;
    unsigned char *rgb = malloc((size_t)W * (size_t)H * 3);
    for (int py = 0; py < H; ++py) {
        int j = (iy1 - 1 - py) & mask; /* top row = ymax */
        for (int px = 0; px < W; ++px) {
            int i = (ix0 + px) & mask;
            int v = j * n + i;
            double rho = re[v]*re[v] + im[v]*im[v];
            double e   = Emap[v];
            /* Deep blue superfluid background: dark eye where rho->0, rich indigo-teal at rho~1 */
            double rf = rho / 1.15; if (rf > 1.0) rf = 1.0; if (rf < 0.0) rf = 0.0;
            double r = 10.0 + 18.0 * rf;
            double g = 18.0 + 62.0 * rf;
            double b = 36.0 + 115.0 * rf;
            /* Glowing gold/amber/white scalar energy density overlay (gamma compressed so lobes & neck pop!) */
            double ef = pow(fmin(1.0, e / 1.1), 0.55);
            if (ef > 0.01) {
                r += 245.0 * ef;
                g += 195.0 * pow(ef, 1.25);
                b +=  95.0 * pow(ef, 2.2);
            }
            size_t o = ((size_t)py * W + px) * 3;
            rgb[o] = clamp_u8(r); rgb[o+1] = clamp_u8(g); rgb[o+2] = clamp_u8(b);
        }
    }
    /* Draw crisp cyan/white '+' markers on vortex cores inside crop */
    for (int c = 0; c < n_raw; ++c) {
        double vx = disp_per(cores[c].x - 0.5*(xmin+xmax), L) + 0.5*(xmin+xmax);
        double vy = disp_per(cores[c].y - 0.5*(ymin+ymax), L) + 0.5*(ymin+ymax);
        if (vx < xmin + 1 || vx > xmax - 1 || vy < ymin + 1 || vy > ymax - 1) continue;
        int cx = (int)llround((vx - xmin) / dx);
        int cy = H - 1 - (int)llround((vy - ymin) / dx);
        int rad = (dx < 0.3) ? 6 : 3;
        for (int d = -rad; d <= rad; ++d) {
            int pts[2][2] = {{cx + d, cy}, {cx, cy + d}};
            for (int k = 0; k < 2; ++k) {
                int xx = pts[k][0], yy = pts[k][1];
                if (xx >= 0 && xx < W && yy >= 0 && yy < H) {
                    size_t o = ((size_t)yy * W + xx) * 3;
                    if (cores[c].q > 0) { rgb[o] = 120; rgb[o+1] = 255; rgb[o+2] = 255; }
                    else                { rgb[o] = 255; rgb[o+1] = 120; rgb[o+2] = 255; }
                }
            }
        }
    }
    char path[512];
    snprintf(path, sizeof(path), "%s/frame_%04d.ppm", dir, frame_idx);
    FILE *fp = fopen(path, "wb");
    if (fp) {
        fprintf(fp, "P6\n%d %d\n255\n", W, H);
        fwrite(rgb, 1, (size_t)W * (size_t)H * 3, fp);
        fclose(fp);
    }
    free(rgb);
}

int main(int argc, char **argv) {
    const char *bin_path = NULL, *out_path = NULL, *mode = "on", *frame_dir = NULL;
    int n = 512;
    double L = 256.0, dt = 0.05, t_end = 1200.0, t_sample = 5.0, frame_every = 50.0;
    double u = 0.05, g_base = 0.05;
    double bx0 = 12.0, by0 = -36.0, bvy = 0.28; int bspin = -1;
    double crop[4] = {-56.0, 32.0, -48.0, 40.0};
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
        else if (!strcmp(argv[a], "--frames") && a + 1 < argc) frame_dir = argv[++a];
        else if (!strcmp(argv[a], "--frame-every") && a + 1 < argc) frame_every = atof(argv[++a]);
        else if (!strcmp(argv[a], "--crop") && a + 1 < argc) {
            sscanf(argv[++a], "%lf,%lf,%lf,%lf", &crop[0], &crop[1], &crop[2], &crop[3]);
        } else if (!strcmp(argv[a], "--bar") && a + 1 < argc) {
            sscanf(argv[++a], "%lf,%lf,%lf,%d", &bx0, &by0, &bvy, &bspin);
        } else if (!strcmp(argv[a], "--pair") && a + 1 < argc) {
            PairSpec *vp = &pairs[n_pairs++];
            sscanf(argv[++a], "%d,%lf,%lf,%lf,%lf", &vp->q, &vp->tx, &vp->ty, &vp->px, &vp->py);
            vp->cur_tx = vp->tx; vp->cur_ty = vp->ty;
        } else { fprintf(stderr, "Unknown arg: %s\n", argv[a]); return 1; }
    }
    if (!bin_path || !out_path) { fprintf(stderr, "Need --bin and --out\n"); return 1; }

    double g = (!strcmp(mode, "off")) ? 0.0 : g_base;
    Engine *eng = engine_create(n, L, dt, u, g);
    if (!eng) { fprintf(stderr, "Engine init failed\n"); return 1; }
    int count = eng->count, mask = n - 1;
    double dx = eng->dx;
    int steps_per_sample = (int)llround(t_sample / dt);
    int n_samples = (int)llround(t_end / t_sample);

    double *f0 = malloc(sizeof(double)*(size_t)count), *p0 = malloc(sizeof(double)*(size_t)count);
    double *f  = calloc((size_t)count, sizeof(double)), *p  = calloc((size_t)count, sizeof(double));
    double *fl = malloc(sizeof(double)*(size_t)count), *pl = malloc(sizeof(double)*(size_t)count);
    double *ft = malloc(sizeof(double)*(size_t)count), *pt = malloc(sizeof(double)*(size_t)count);
    double *re = malloc(sizeof(double)*(size_t)count), *im = calloc((size_t)count, sizeof(double));
    double *Emap = malloc(sizeof(double)*(size_t)count);
    double *sm1  = malloc(sizeof(double)*(size_t)count);
    double *sm2  = malloc(sizeof(double)*(size_t)count);

    if (load_bar_bin(bin_path, n, L, f0, p0) != 0) return 1;
    if (bspin > 0) {
        for (int j = 0; j < n; ++j) {
            memcpy(ft + (size_t)(n - 1 - j) * n, f0 + (size_t)j * n, sizeof(double)*(size_t)n);
            memcpy(pt + (size_t)(n - 1 - j) * n, p0 + (size_t)j * n, sizeof(double)*(size_t)n);
        }
    } else {
        memcpy(ft, f0, sizeof(double)*(size_t)count);
        memcpy(pt, p0, sizeof(double)*(size_t)count);
    }
    lorentz_boost_bar(ft, pt, fl, pl, n, dx, bvy);
    int sx = (int)llround(bx0 / dx), sy = (int)llround(by0 / dx);
    for (int j = 0; j < n; ++j) {
        int jd = (j + sy) & mask;
        for (int i = 0; i < n; ++i) {
            int id = (i + sx) & mask;
            f[jd * n + id] = fl[j * n + i];
            p[jd * n + id] = pl[j * n + i];
        }
    }
    free(f0); free(p0); free(fl); free(pl); free(ft); free(pt);

    double prep_res = solve_fluid_ground(eng, f, re, g_base);
    memset(im, 0, sizeof(double)*(size_t)count);
    for (int k = 0; k < n_pairs; ++k)
        imprint_pair(re, im, n, L, eng->xi, pairs[k].q, pairs[k].tx, pairs[k].ty, pairs[k].px, pairs[k].py);
    double mean_rho = 0.0;
    for (int i = 0; i < count; ++i) mean_rho += re[i]*re[i] + im[i]*im[i];
    double inv_rms = 1.0 / sqrt(mean_rho / (double)count);
    for (int i = 0; i < count; ++i) { re[i] *= inv_rms; im[i] *= inv_rms; }
    if (!strcmp(mode, "erased")) {
        for (int i = 0; i < count; ++i) { re[i] = hypot(re[i], im[i]); im[i] = 0.0; }
    }

    FILE *csv = fopen(out_path, "w");
    if (!csv) { fprintf(stderr, "Cannot open %s\n", out_path); return 1; }
    fprintf(csv, "t,cores,conf,sum_q,H,N,high_k,E_tot,n_lumps,E_rad,sep12,"
                 "wb_x,wb_y,wb_E28,wb_E16,wb_L20,wb_L28,wb_a2,"
                 "l1_x,l1_y,l1_E,l1_Et,l1_vx,l1_vy,l1_L,l1_a2,l1_pk,"
                 "l2_x,l2_y,l2_E,l2_Et,l2_vx,l2_vy,l2_L,l2_a2,l2_pk");
    for (int k = 0; k < n_pairs; ++k) fprintf(csv, ",v%d_x,v%d_y", k, k);
    fprintf(csv, "\n");

    RawCore raw[MAX_RAW_CORES];
    double H0 = 0, N0 = 0, max_dH = 0, max_dN = 0, max_hk = 0;
    double bcx = sx * dx, bcy = sy * dx;
    int expected_cores = (!strcmp(mode, "erased")) ? 0 : 2 * n_pairs;
    int intact = 1, max_lumps = 0;
    double max_sep12 = 0.0, peak_L20 = 0.0, peak_a2 = 0.0;

    for (int s = 0; s <= n_samples; ++s) {
        double t = s * t_sample;
        int n_conf = 0, sum_q = 0;
        int n_raw = detect_windings(re, im, n, L, eng->xi, raw, MAX_RAW_CORES, &n_conf, &sum_q);
        if (n_raw != expected_cores || sum_q != 0) intact = 0;

        double E_tot = compute_scalar_energy_map(f, p, n, L, Emap);
        LumpInfo lumps[2]; memset(lumps, 0, sizeof(lumps));
        double E_rad = 0.0;
        int n_lumps = detect_lumps(f, p, Emap, n, L, sm1, sm2, lumps, 2, &E_rad, E_tot);
        double sep12 = (n_lumps >= 2) ? hypot(disp_per(lumps[0].cx - lumps[1].cx, L),
                                              disp_per(lumps[0].cy - lumps[1].cy, L)) : 0.0;
        if (n_lumps > max_lumps) max_lumps = n_lumps;
        if (sep12 > max_sep12) max_sep12 = sep12;

        double E28, E16, L20, L28, a2;
        measure_whole_bar(f, p, Emap, n, L, &bcx, &bcy, &E28, &E16, &L20, &L28, &a2);
        if (fabs(L20) > fabs(peak_L20)) peak_L20 = L20;
        if (a2 > peak_a2) peak_a2 = a2;

        double H = NAN, N = NAN, hk = NAN;
        if (s % 4 == 0 || s == n_samples) {
            energy_audit(eng, f, p, re, im, &H, &N, &hk);
            if (s == 0) { H0 = H; N0 = N; }
            double dH = fabs(H / H0 - 1.0), dN = fabs(N / N0 - 1.0);
            if (dH > max_dH) max_dH = dH;
            if (dN > max_dN) max_dN = dN;
            if (hk > max_hk) max_hk = hk;
        }
        fprintf(csv, "%.2f,%d,%d,%d,%.10f,%.10f,%.6e,%.4f,%d,%.4f,%.4f,"
                     "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,"
                     "%.4f,%.4f,%.4f,%.4f,%.5f,%.5f,%.4f,%.4f,%.4f,"
                     "%.4f,%.4f,%.4f,%.4f,%.5f,%.5f,%.4f,%.4f,%.4f",
                t, n_raw, n_conf, sum_q, H, N, hk, E_tot, n_lumps, E_rad, sep12,
                bcx, bcy, E28, E16, L20, L28, a2,
                lumps[0].cx, lumps[0].cy, lumps[0].E, lumps[0].Etight,
                lumps[0].vx, lumps[0].vy, lumps[0].L, lumps[0].alpha2, lumps[0].peak,
                lumps[1].cx, lumps[1].cy, lumps[1].E, lumps[1].Etight,
                lumps[1].vx, lumps[1].vy, lumps[1].L, lumps[1].alpha2, lumps[1].peak);
        for (int k = 0; k < n_pairs; ++k) {
            track_vortex(re, im, n, L, raw, n_raw, pairs[k].q, &pairs[k].cur_tx, &pairs[k].cur_ty);
            fprintf(csv, ",%.4f,%.4f", pairs[k].cur_tx, pairs[k].cur_ty);
        }
        fprintf(csv, "\n");

        if (frame_dir && fmod(t + 1e-6, frame_every) < 1e-3) {
            save_ppm_frame(frame_dir, (int)llround(t), Emap, re, im, n, L,
                           crop[0], crop[1], crop[2], crop[3], raw, n_raw);
        }
        if (s < n_samples) engine_advance(eng, f, p, re, im, steps_per_sample);
    }
    fclose(csv);

    printf("DONE %s | mode=%s n=%d L=%.0f dt=%.4f | prep=%.2e intact=%d | "
           "max_lumps=%d max_sep12=%.1f peakL20=%+.1f peakA2=%.3f | dH=%.2e dN=%.2e hk=%.2e\n",
           out_path, mode, n, L, dt, prep_res, intact, max_lumps, max_sep12,
           peak_L20, peak_a2, max_dH, max_dN, max_hk);

    free(f); free(p); free(re); free(im); free(Emap); free(sm1); free(sm2);
    engine_destroy(eng);
    return 0;
}
