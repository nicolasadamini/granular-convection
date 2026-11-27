/* 3D planar Couette cell between two flat frictional walls at x=0 (-vw in z) and x=W (+vw in z),
 * periodic in y (Ly) and z (Lz), zero gravity. Exact 3D contact law of sim/dem3d.c.
 * Usage: couette3d muw mu Ifac phi vw W Ly Lz kn seed
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CCAP 20
typedef struct { int n; int j[CCAP]; double xi[CCAP][3]; } CList;

static int N;
static double W = 12, Ly = 6, Lz = 12, kn = 5e5, ktr = 2.0 / 7.0, polyd = 0.1, e_pp = 0.8, e_w = 0.8;
static double mu = 0.5, muw = 0.5, Ifac = 1.0, vw = 1.0, dt, bfac_pp, bfac_w;
static double *x, *y, *z, *vx, *vy, *vz, *wx, *wy, *wz, *fx, *fy, *fz, *tx, *ty, *tz, *r, *m, *I;
static CList *cold, *cnew;
static int ncx, ncy, ncz, *head, *nxt;
static double cszx, cszy, cszz;
static double sum_Fn = 0, sum_Ft = 0, sum_slid = 0, sum_wc = 0, sum_Nc = 0;
static double sum_vw1 = 0, cnt_vw1 = 0, sum_vw2 = 0, cnt_vw2 = 0, sum_sp1 = 0;
static long acc_steps = 0;
static unsigned long long rng_s = 0x517cc1b727220a95ULL;

static double urand(void) {
    rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17;
    return (rng_s >> 11) * (1.0 / 9007199254740992.0);
}
static const double *find_xi(int i, int j) {
    static const double zero[3] = {0, 0, 0};
    CList *c = &cold[i];
    for (int k = 0; k < c->n; k++) if (c->j[k] == j) return c->xi[k];
    return zero;
}
static void store_xi(int i, int j, const double *xi) {
    CList *c = &cnew[i];
    if (c->n < CCAP) { c->j[c->n] = j; memcpy(c->xi[c->n], xi, 24); c->n++; }
}
static double wrap(double d, double L) { if (d > 0.5 * L) d -= L; else if (d < -0.5 * L) d += L; return d; }

static void contact(int i, int jid, const double *n, double ov, double rj, const double *vj, const double *wj,
                    double meff, double muc, double bfac, double *F, double *Fn_out, double *Ftz_out, int *slid) {
    double wi[3] = {wx[i], wy[i], wz[i]};
    double ci[3] = {wi[1] * n[2] - wi[2] * n[1], wi[2] * n[0] - wi[0] * n[2], wi[0] * n[1] - wi[1] * n[0]};
    double cj[3] = {wj[1] * n[2] - wj[2] * n[1], wj[2] * n[0] - wj[0] * n[2], wj[0] * n[1] - wj[1] * n[0]};
    double dv[3] = {vx[i] - vj[0] - r[i] * ci[0] - rj * cj[0],
                    vy[i] - vj[1] - r[i] * ci[1] - rj * cj[1],
                    vz[i] - vj[2] - r[i] * ci[2] - rj * cj[2]};
    double vn = dv[0] * n[0] + dv[1] * n[1] + dv[2] * n[2];
    double vt[3] = {dv[0] - vn * n[0], dv[1] - vn * n[1], dv[2] - vn * n[2]};
    double Fn = kn * ov - 2.0 * bfac * sqrt(kn * meff) * vn;
    if (Fn < 0) Fn = 0;
    const double *x0 = find_xi(i, jid);
    double xn = x0[0] * n[0] + x0[1] * n[1] + x0[2] * n[2];
    double xi[3] = {x0[0] - xn * n[0] + vt[0] * dt, x0[1] - xn * n[1] + vt[1] * dt, x0[2] - xn * n[2] + vt[2] * dt};
    double kt = ktr * kn, Ft[3] = {-kt * xi[0], -kt * xi[1], -kt * xi[2]};
    double ft = sqrt(Ft[0] * Ft[0] + Ft[1] * Ft[1] + Ft[2] * Ft[2]), Fmax = muc * Fn;
    *slid = 0;
    if (ft > Fmax) {
        double s = ft > 0 ? Fmax / ft : 0;
        for (int k = 0; k < 3; k++) { Ft[k] *= s; xi[k] = -Ft[k] / kt; }
        *slid = 1;
    }
    store_xi(i, jid, xi);
    for (int k = 0; k < 3; k++) F[k] = Fn * n[k] + Ft[k];
    *Fn_out = Fn; *Ftz_out = Ft[2];
    tx[i] += -r[i] * (n[1] * Ft[2] - n[2] * Ft[1]);
    ty[i] += -r[i] * (n[2] * Ft[0] - n[0] * Ft[2]);
    tz[i] += -r[i] * (n[0] * Ft[1] - n[1] * Ft[0]);
    if (jid >= 0) {
        tx[jid] += -rj * (n[1] * Ft[2] - n[2] * Ft[1]);
        ty[jid] += -rj * (n[2] * Ft[0] - n[0] * Ft[2]);
        tz[jid] += -rj * (n[0] * Ft[1] - n[1] * Ft[0]);
    }
}

static void step_forces(int do_acc) {
    for (int i = 0; i < N; i++) { fx[i] = fy[i] = fz[i] = tx[i] = ty[i] = tz[i] = 0; cnew[i].n = 0; }
    int ntot = ncx * ncy * ncz;
    for (int c = 0; c < ntot; c++) head[c] = -1;
    for (int i = 0; i < N; i++) {
        int cx = (int)floor(x[i] / cszx); if (cx < 0) cx = 0; if (cx >= ncx) cx = ncx - 1;
        int cy = (int)floor(y[i] / cszy); if (cy < 0) cy = 0; if (cy >= ncy) cy = ncy - 1;
        int cz = (int)floor(z[i] / cszz); if (cz < 0) cz = 0; if (cz >= ncz) cz = ncz - 1;
        int c = (cz * ncy + cy) * ncx + cx; nxt[i] = head[c]; head[c] = i;
    }
    for (int i = 0; i < N; i++) {
        int cx = (int)floor(x[i] / cszx); if (cx < 0) cx = 0; if (cx >= ncx) cx = ncx - 1;
        int cy = (int)floor(y[i] / cszy); if (cy < 0) cy = 0; if (cy >= ncy) cy = ncy - 1;
        int cz = (int)floor(z[i] / cszz); if (cz < 0) cz = 0; if (cz >= ncz) cz = ncz - 1;
        for (int dz = -1; dz <= 1; dz++) {
            int zz = (cz + dz + ncz) % ncz;
            for (int dy = -1; dy <= 1; dy++) {
                int yy = (cy + dy + ncy) % ncy;
                for (int dx = -1; dx <= 1; dx++) {
                    int xx = cx + dx; if (xx < 0 || xx >= ncx) continue;
                    for (int j = head[(zz * ncy + yy) * ncx + xx]; j >= 0; j = nxt[j]) if (j > i) {
                        double ddx = x[i] - x[j], ddy = wrap(y[i] - y[j], Ly), ddz = wrap(z[i] - z[j], Lz);
                        double rs = r[i] + r[j], d2 = ddx * ddx + ddy * ddy + ddz * ddz;
                        if (d2 >= rs * rs) continue;
                        double dist = sqrt(d2), n[3] = {ddx / dist, ddy / dist, ddz / dist};
                        double vj[3] = {vx[j], vy[j], vz[j]}, wj[3] = {wx[j], wy[j], wz[j]}, F[3], Fn, Ftz;
                        int slid;
                        contact(i, j, n, rs - dist, r[j], vj, wj, m[i] * m[j] / (m[i] + m[j]), mu, bfac_pp, F, &Fn, &Ftz, &slid);
                        fx[i] += F[0]; fy[i] += F[1]; fz[i] += F[2];
                        fx[j] -= F[0]; fy[j] -= F[1]; fz[j] -= F[2];
                        if (do_acc) sum_Nc += 1.0;
                    }
                }
            }
        }
        double F[3], Fn, Ftz, ov; int slid;
        double w0[3] = {0, 0, 0};
        ov = r[i] - x[i];
        if (ov > 0) {
            double n[3] = {1, 0, 0}, vwL[3] = {0, 0, -vw};
            contact(i, -1, n, ov, 0, vwL, w0, m[i], muw, bfac_w, F, &Fn, &Ftz, &slid);
            fx[i] += F[0]; fy[i] += F[1]; fz[i] += F[2];
            if (do_acc) { sum_Fn += Fn; sum_Ft += (-Ftz); sum_slid += slid; sum_wc += 1.0; }
        }
        ov = r[i] - (W - x[i]);
        if (ov > 0) {
            double n[3] = {-1, 0, 0}, vwR[3] = {0, 0, +vw};
            contact(i, -2, n, ov, 0, vwR, w0, m[i], muw, bfac_w, F, &Fn, &Ftz, &slid);
            fx[i] += F[0]; fy[i] += F[1]; fz[i] += F[2];
            if (do_acc) { sum_Fn += Fn; sum_Ft += (+Ftz); sum_slid += slid; sum_wc += 1.0; }
        }
    }
    if (do_acc) {
        acc_steps++;
        for (int i = 0; i < N; i++) {
            double dw = x[i] < W - x[i] ? x[i] : W - x[i];
            double sgn = (x[i] < 0.5 * W) ? -1.0 : +1.0;
            if (dw < 1.0) { sum_vw1 += sgn * vz[i]; sum_sp1 += (wy[i] * r[i]); cnt_vw1 += 1.0; }
            else if (dw < 2.0) { sum_vw2 += sgn * vz[i]; cnt_vw2 += 1.0; }
        }
    }
    CList *tmp = cold; cold = cnew; cnew = tmp;
}

int main(int argc, char **argv) {
    if (argc < 11) { fprintf(stderr, "usage: couette3d muw mu Ifac phi vw W Ly Lz kn seed\n"); return 1; }
    muw = atof(argv[1]); mu = atof(argv[2]); Ifac = atof(argv[3]); double phi = atof(argv[4]);
    vw = atof(argv[5]); W = atof(argv[6]); Ly = atof(argv[7]); Lz = atof(argv[8]); kn = atof(argv[9]); int seed = atoi(argv[10]);

    rng_s ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int k = 0; k < 20; k++) urand();
    N = (int)round(phi * W * Ly * Lz / (M_PI / 6.0));
    x = calloc(N, 8); y = calloc(N, 8); z = calloc(N, 8);
    vx = calloc(N, 8); vy = calloc(N, 8); vz = calloc(N, 8);
    wx = calloc(N, 8); wy = calloc(N, 8); wz = calloc(N, 8);
    fx = calloc(N, 8); fy = calloc(N, 8); fz = calloc(N, 8);
    tx = calloc(N, 8); ty = calloc(N, 8); tz = calloc(N, 8);
    r = calloc(N, 8); m = calloc(N, 8); I = calloc(N, 8);
    cold = calloc(N, sizeof(CList)); cnew = calloc(N, sizeof(CList));
    double rho = 6.0 / M_PI, vol = 0, mmin = 1e9;
    for (int i = 0; i < N; i++) {
        r[i] = 0.5 * (1.0 + polyd * (2 * urand() - 1));
        vol += (4.0 / 3.0) * M_PI * r[i] * r[i] * r[i];
    }
    double sc = cbrt(phi * W * Ly * Lz / vol);
    for (int i = 0; i < N; i++) {
        r[i] *= sc; m[i] = rho * (4.0 / 3.0) * M_PI * r[i] * r[i] * r[i];
        I[i] = Ifac * 0.4 * m[i] * r[i] * r[i];
        if (m[i] < mmin) mmin = m[i];
    }
    int nx = (int)ceil(cbrt(N * W * W / (Ly * Lz))), ny = (int)ceil(nx * Ly / W), nz = (N + nx * ny - 1) / (nx * ny);
    double *r_tgt = malloc(N * 8);
    for (int i = 0; i < N; i++) {
        r_tgt[i] = r[i]; r[i] *= 0.65;
        int ix = i % nx, iy = (i / nx) % ny, iz = i / (nx * ny);
        x[i] = 0.6 + (W - 1.2) * (ix + 0.5) / nx + 0.05 * (urand() - 0.5);
        y[i] = Ly * (iy + 0.5) / ny + 0.05 * (urand() - 0.5); if (y[i] < 0) y[i] += Ly; if (y[i] >= Ly) y[i] -= Ly;
        z[i] = Lz * (iz + 0.5) / nz + 0.05 * (urand() - 0.5); if (z[i] < 0) z[i] += Lz; if (z[i] >= Lz) z[i] -= Lz;
    }
    double le = log(e_pp), bf = -le / sqrt(M_PI * M_PI + le * le); bfac_pp = bf; bfac_w = bf;
    double tc = M_PI / (sqrt(kn / (0.5 * mmin)) * sqrt(1 - bf * bf));
    dt = tc / 20.0;
    double csz = 1.0 + polyd + 0.15;
    ncy = (int)floor(Ly / csz); if (ncy < 3) ncy = 3; cszy = Ly / ncy;
    ncz = (int)floor(Lz / csz); if (ncz < 3) ncz = 3; cszz = Lz / ncz;
    ncx = (int)ceil((W + 2) / csz); cszx = csz;
    head = malloc(sizeof(int) * ncx * ncy * ncz); nxt = malloc(sizeof(int) * N);

    double vw_save = vw; vw = 0.0;
    int ngrow = (int)(2.0 / dt);
    for (int s = 0; s < ngrow; s++) {
        double f = 0.65 + 0.35 * (double)(s + 1) / ngrow;
        for (int i = 0; i < N; i++) r[i] = r_tgt[i] * f;
        step_forces(0);
        for (int i = 0; i < N; i++) {
            vx[i] = (vx[i] + fx[i] / m[i] * dt) * 0.98;
            vy[i] = (vy[i] + fy[i] / m[i] * dt) * 0.98;
            vz[i] = (vz[i] + fz[i] / m[i] * dt) * 0.98;
            wx[i] *= 0.98; wy[i] *= 0.98; wz[i] *= 0.98;
            x[i] += vx[i] * dt; y[i] += vy[i] * dt; z[i] += vz[i] * dt;
            if (y[i] < 0) y[i] += Ly; if (y[i] >= Ly) y[i] -= Ly;
            if (z[i] < 0) z[i] += Lz; if (z[i] >= Lz) z[i] -= Lz;
        }
    }
    for (int i = 0; i < N; i++) { r[i] = r_tgt[i]; vx[i] = 0.2 * (urand() - 0.5); vy[i] = 0.2 * (urand() - 0.5); vz[i] = 0.2 * (urand() - 0.5); wx[i] = wy[i] = wz[i] = 0; cold[i].n = 0; }

    vw = vw_save;
    int nwarm = (int)(6.0 / dt), nmeas = (int)(12.0 / dt);
    for (int s = 0; s < nwarm + nmeas; s++) {
        int do_acc = (s >= nwarm) && (s % 5 == 0);
        step_forces(do_acc);
        for (int i = 0; i < N; i++) {
            vx[i] += fx[i] / m[i] * dt; vy[i] += fy[i] / m[i] * dt; vz[i] += fz[i] / m[i] * dt;
            wx[i] += tx[i] / I[i] * dt; wy[i] += ty[i] / I[i] * dt; wz[i] += tz[i] / I[i] * dt;
            x[i] += vx[i] * dt; y[i] += vy[i] * dt; z[i] += vz[i] * dt;
            if (y[i] < 0) y[i] += Ly; if (y[i] >= Ly) y[i] -= Ly;
            if (z[i] < 0) z[i] += Lz; if (z[i] >= Lz) z[i] -= Lz;
        }
    }
    double v1 = (cnt_vw1 > 0) ? (sum_vw1 / cnt_vw1) / vw : 0.0;
    double v2 = (cnt_vw2 > 0) ? (sum_vw2 / cnt_vw2) / vw : 0.0;
    double sp1 = (cnt_vw1 > 0) ? (sum_sp1 / cnt_vw1) / vw : 0.0;
    double mu_eff = (sum_Fn > 0) ? (sum_Ft / sum_Fn) : 0.0;
    double slid_sh = (sum_wc > 0) ? (sum_slid / sum_wc) : 0.0;
    double Z = (acc_steps > 0) ? (2.0 * sum_Nc / (acc_steps * N)) : 0.0;
    double Nf = (acc_steps > 0) ? (sum_Fn / (acc_steps * 2.0 * Ly * Lz)) : 0.0;
    printf("3D muw=%.2f mu=%.2f Ifac=%5.0f phi=%.3f vw=%.2f | v1/vw=%.3f v2/vw=%.3f sp1/vw=%.3f | mu_eff=%.3f slid=%.2f Z=%.2f Nf=%6.2f\n",
           muw, mu, Ifac, phi, vw, v1, v2, sp1, mu_eff, slid_sh, Z, Nf);
    return 0;
}
