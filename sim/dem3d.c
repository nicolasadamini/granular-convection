/*
 * dem3d.c — 3D soft-sphere DEM of a vertically shaken slab: the 3D check of dem.c.
 *
 * Box: side walls at x = 0 and x = W (friction muw), floor at z = z_box(t) = A sin(omega t),
 * periodic in the depth direction y (period Ly). So the rolls stay two-dimensional (x-z) while
 * the grains are spheres that pack, roll and slide in 3D.
 *
 * Units: d = 1, g = 1, mass of a d = 1 sphere = 1 (rho = 6/pi). Time unit sqrt(d/g).
 * Contact law as dem.c: linear spring-dashpot normal force (restitution e), Cundall-Strack
 * tangential spring (3-vector, projected onto the tangent plane each step) with Coulomb cap,
 * full rotation (moment of inertia 0.4 m r^2).
 *
 * Cylinder option R=Rc: a cylindrical side wall of radius Rc replaces the slab (no periodic depth);
 * then "wall layer" = within 1 d of the cylinder wall, "centre" = within Rc/2 of the axis, and the
 * strobe's x is the distance from the wall (so lib.wall_drift's left-wall band is the cylinder wall).
 * Usage: dem3d key=value ...  (W Ly R N Gamma omega mu muw e ew kn polyd cycles avg_from seed settle
 *                              Hbin tcdiv muf ef out)
 * Outputs (prefix), in the same formats as dem.c so the analysis scripts read them unchanged:
 *   .strobe  float32 frames at phase 0: [cycle, x0,z0, x1,z1, ...] (box frame; depth y dropped)
 *   .pstrobe (only with pstrobe_every=K > 0) the same frames at the 48 phase bins of every K-th cycle from
 *            avg_from, plus the end of that cycle: [cycle + p/48, ...] (note 27)
 *   .meta    parameters (with dim 3 and Ly), radii
 *   .phase   phase x height: wall vertical force (FtL, FtR), wall normal force FnW, wall-layer (< 1 d
 *            from a wall) and next-layer (1-2 d) and centre-half vertical velocities, slip, floor force
 *   .log     one line per cycle
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NPH 48
#define NYB 128
#define CCAP 24

typedef struct { int n; int j[CCAP]; double xi[CCAP][3]; } CList;

static int N;
static double *x, *y, *z, *vx, *vy, *vz, *wx, *wy, *wz, *fx, *fy, *fz, *tx, *ty, *tz, *r, *m, *I;
static CList *cold, *cnew;

static double W = 20, Ly = 5, Gam = 3.0, om = 2.0, mu = 0.5, muw = 0.5, e_pp = 0.8, e_w = 0.8;
static double kn = 5e5, ktr = 2.0 / 7.0, polyd = 0.1, g = 1.0, Hbin = 1.0, tcdiv = 30.0;
static double e_floor = -1, mu_floor = -1;
static double drop_h = 0;   /* > 0: after settling, lift every grain by drop_h (drop test; use with Gamma=0) */
static double Rc = 0;   /* > 0: cylinder of radius Rc (axis at x = y = Rc) instead of the slab; no periodic depth */
static int hertz = 0;   /* 1: Hertz-Mindlin nonlinear contact (default 0: linear spring-dashpot) */

static int ncx, ncy, ncz, *head, *nxt;
static double csz, cszy;
static double A, T, dt, zbox = 0, vbox = 0, bfac_pp, bfac_w;

static double accFtL[NPH][NYB], accFtR[NPH][NYB], accFnW[NPH][NYB];
static double accVW[NPH][NYB], accNW[NPH][NYB], accVC[NPH][NYB], accNC[NPH][NYB];
static double accVW1[NPH][NYB], accNW1[NPH][NYB];
static double accFloor[NPH], accCom[NPH], accKE[NPH], accCnt[NPH];
static double accSlip[NPH][NYB], accSlipCnt[NPH][NYB];
static int do_acc = 0, cur_ph;

static unsigned long long rng_s = 88172645463325252ULL;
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
    if (c->n < CCAP) { c->j[c->n] = j; memcpy(c->xi[c->n], xi, sizeof(double) * 3); c->n++; }
}

/* contact of particle i with body jid (>= 0 particle, < 0 wall). n: unit normal from j to i;
   ov: overlap; rj: radius of j (0 for a wall); vj, wj: velocity and spin of j.
   Returns the force on i in F, the normal force, and whether the contact slides. */
static void contact_hertz(int i, int jid, const double *n, double ov, double rj, const double *vj, const double *wj,
                          double meff, double muc, double ec, double *F, double *Fn_out, double *Ftz_out, int *slid) {
    double wi[3] = {wx[i], wy[i], wz[i]};
    double ci[3] = {wi[1] * n[2] - wi[2] * n[1], wi[2] * n[0] - wi[0] * n[2], wi[0] * n[1] - wi[1] * n[0]};
    double cj[3] = {wj[1] * n[2] - wj[2] * n[1], wj[2] * n[0] - wj[0] * n[2], wj[0] * n[1] - wj[1] * n[0]};
    double dv[3] = {vx[i] - vj[0] - r[i] * ci[0] - rj * cj[0], vy[i] - vj[1] - r[i] * ci[1] - rj * cj[1],
                    vz[i] - vj[2] - r[i] * ci[2] - rj * cj[2]};
    double vn = dv[0] * n[0] + dv[1] * n[1] + dv[2] * n[2];   /* < 0 approaching */
    double vt[3] = {dv[0] - vn * n[0], dv[1] - vn * n[1], dv[2] - vn * n[2]};
    double bfac = (ec == e_pp) ? bfac_pp : (ec == e_w) ? bfac_w : -log(ec) / sqrt(M_PI * M_PI + log(ec) * log(ec));
    double Reff = (rj > 0.0) ? (r[i] * rj / (r[i] + rj)) : r[i];
    double kn_h = kn * sqrt(Reff * ov);
    double Sn = 1.5 * kn_h;
    double gn = 2.0 * sqrt(5.0 / 6.0) * bfac * sqrt(Sn * meff);
    double Fn = kn_h * ov - gn * vn;
    if (Fn < 0) Fn = 0;
    const double *x0 = find_xi(i, jid);
    double xn = x0[0] * n[0] + x0[1] * n[1] + x0[2] * n[2];
    double xi[3] = {x0[0] - xn * n[0] + vt[0] * dt, x0[1] - xn * n[1] + vt[1] * dt, x0[2] - xn * n[2] + vt[2] * dt};
    double kt = ktr * Sn, Ft[3] = {-kt * xi[0], -kt * xi[1], -kt * xi[2]};
    double ft = sqrt(Ft[0] * Ft[0] + Ft[1] * Ft[1] + Ft[2] * Ft[2]), Fmax = muc * Fn;
    *slid = 0;
    if (ft > Fmax) {
        double s = ft > 0 ? Fmax / ft : 0;
        for (int k = 0; k < 3; k++) { Ft[k] *= s; xi[k] = (kt > 1e-12) ? (-Ft[k] / kt) : 0.0; }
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

static void contact(int i, int jid, const double *n, double ov, double rj, const double *vj, const double *wj,
                    double meff, double muc, double ec, double *F, double *Fn_out, double *Ftz_out, int *slid) {
    if (__builtin_expect(hertz, 0)) {
        contact_hertz(i, jid, n, ov, rj, vj, wj, meff, muc, ec, F, Fn_out, Ftz_out, slid);
        return;
    }
    double wi[3] = {wx[i], wy[i], wz[i]};
    /* velocity of i's surface at the contact minus j's: v_i - v_j - r_i (w_i x n) - r_j (w_j x n) */
    double ci[3] = {wi[1] * n[2] - wi[2] * n[1], wi[2] * n[0] - wi[0] * n[2], wi[0] * n[1] - wi[1] * n[0]};
    double cj[3] = {wj[1] * n[2] - wj[2] * n[1], wj[2] * n[0] - wj[0] * n[2], wj[0] * n[1] - wj[1] * n[0]};
    double dv[3] = {vx[i] - vj[0] - r[i] * ci[0] - rj * cj[0], vy[i] - vj[1] - r[i] * ci[1] - rj * cj[1],
                    vz[i] - vj[2] - r[i] * ci[2] - rj * cj[2]};
    double vn = dv[0] * n[0] + dv[1] * n[1] + dv[2] * n[2];   /* < 0 approaching */
    double vt[3] = {dv[0] - vn * n[0], dv[1] - vn * n[1], dv[2] - vn * n[2]};
    double bfac = (ec == e_pp) ? bfac_pp : (ec == e_w) ? bfac_w : -log(ec) / sqrt(M_PI * M_PI + log(ec) * log(ec));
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
    /* torque on i: (-r_i n) x Ft */
    tx[i] += -r[i] * (n[1] * Ft[2] - n[2] * Ft[1]);
    ty[i] += -r[i] * (n[2] * Ft[0] - n[0] * Ft[2]);
    tz[i] += -r[i] * (n[0] * Ft[1] - n[1] * Ft[0]);
    if (jid >= 0) {   /* torque on j: (r_j n) x (-Ft) */
        tx[jid] += -rj * (n[1] * Ft[2] - n[2] * Ft[1]);
        ty[jid] += -rj * (n[2] * Ft[0] - n[0] * Ft[2]);
        tz[jid] += -rj * (n[0] * Ft[1] - n[1] * Ft[0]);
    }
}

static int cell_of(int i, int *cx, int *cy, int *cz) {
    int a = (int)floor(x[i] / csz), b = (int)floor(y[i] / cszy), c = (int)floor((z[i] - zbox + 2.0) / csz);
    if (a < 0) a = 0; if (a >= ncx) a = ncx - 1;
    if (b < 0) b = 0; if (b >= ncy) b = ncy - 1;
    if (c < 0) c = 0; if (c >= ncz) c = ncz - 1;
    *cx = a; *cy = b; *cz = c;
    return (c * ncy + b) * ncx + a;
}

static void pair_force(int i, int j) {
    double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
    if (Rc == 0) { if (dy > 0.5 * Ly) dy -= Ly; else if (dy < -0.5 * Ly) dy += Ly; }
    double rs = r[i] + r[j], d2 = dx * dx + dy * dy + dz * dz;
    if (d2 >= rs * rs) return;
    double dist = sqrt(d2), n[3] = {dx / dist, dy / dist, dz / dist};
    double vj[3] = {vx[j], vy[j], vz[j]}, wj[3] = {wx[j], wy[j], wz[j]}, F[3], Fn, Ftz;
    int slid;
    contact(i, j, n, rs - dist, r[j], vj, wj, m[i] * m[j] / (m[i] + m[j]), mu, e_pp, F, &Fn, &Ftz, &slid);
    fx[i] += F[0]; fy[i] += F[1]; fz[i] += F[2];
    fx[j] -= F[0]; fy[j] -= F[1]; fz[j] -= F[2];
}

static void wall_forces(int i) {
    double zb = z[i] - zbox, F[3], Fn, Ftz, vw[3] = {0, 0, vbox}, w0[3] = {0, 0, 0};
    int slid, hb = (int)(zb / Hbin);
    if (hb < 0) hb = 0; if (hb >= NYB) hb = NYB - 1;
    double ov = r[i] - zb;
    if (ov > 0) {
        double n[3] = {0, 0, 1};
        contact(i, -3, n, ov, 0.0, vw, w0, m[i], mu_floor < 0 ? muw : mu_floor, e_floor < 0 ? e_w : e_floor,
                F, &Fn, &Ftz, &slid);
        fx[i] += F[0]; fy[i] += F[1]; fz[i] += F[2];
        if (do_acc) accFloor[cur_ph] += Fn;
    }
    if (Rc > 0) {   /* cylinder wall */
        double rx = x[i] - Rc, ry = y[i] - Rc, rr = sqrt(rx * rx + ry * ry);
        ov = rr + r[i] - Rc;
        if (ov > 0 && rr > 1e-12) {
            double n[3] = {-rx / rr, -ry / rr, 0};
            contact(i, -1, n, ov, 0.0, vw, w0, m[i], muw, e_w, F, &Fn, &Ftz, &slid);
            fx[i] += F[0]; fy[i] += F[1]; fz[i] += F[2];
            if (do_acc) { accFtL[cur_ph][hb] += F[2]; accFnW[cur_ph][hb] += Fn; accSlip[cur_ph][hb] += slid; accSlipCnt[cur_ph][hb] += 1; }
        }
        return;
    }
    for (int side = 0; side < 2; side++) {
        double dw = side ? W - x[i] : x[i];
        ov = r[i] - dw;
        if (ov <= 0) continue;
        double n[3] = {side ? -1.0 : 1.0, 0, 0};
        contact(i, side ? -2 : -1, n, ov, 0.0, vw, w0, m[i], muw, e_w, F, &Fn, &Ftz, &slid);
        fx[i] += F[0]; fy[i] += F[1]; fz[i] += F[2];
        if (do_acc) {
            if (side) accFtR[cur_ph][hb] += F[2]; else accFtL[cur_ph][hb] += F[2];
            accFnW[cur_ph][hb] += Fn; accSlip[cur_ph][hb] += slid; accSlipCnt[cur_ph][hb] += 1;
        }
    }
}

/* Verlet neighbour lists: pairs (i < j) closer than r_i + r_j + skin, rebuilt when a grain has moved
   more than skin/2 since the last build. */
static double skin = 0.2, *xb0, *yb0, *zb0;
static int *nb_start, *nb_list, nb_cap = 0, nbuilds = 0;

static void build_nbrs(void) {
    for (int c = 0; c < ncx * ncy * ncz; c++) head[c] = -1;
    for (int i = 0; i < N; i++) { int a, b, c, k = cell_of(i, &a, &b, &c); nxt[i] = head[k]; head[k] = i; }
    int n = 0;
    for (int i = 0; i < N; i++) {
        nb_start[i] = n;
        int a, b, c; cell_of(i, &a, &b, &c);
        for (int dc = -1; dc <= 1; dc++) {
            int cc = c + dc; if (cc < 0 || cc >= ncz) continue;
            for (int db = -1; db <= 1; db++) {
                int bb = b + db;
                if (Rc == 0) bb = (bb + ncy) % ncy; else if (bb < 0 || bb >= ncy) continue;
                for (int da = -1; da <= 1; da++) {
                    int aa = a + da; if (aa < 0 || aa >= ncx) continue;
                    for (int j = head[(cc * ncy + bb) * ncx + aa]; j >= 0; j = nxt[j]) {
                        if (j <= i) continue;
                        double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                        if (Rc == 0) { if (dy > 0.5 * Ly) dy -= Ly; else if (dy < -0.5 * Ly) dy += Ly; }
                        double rc = r[i] + r[j] + skin;
                        if (dx * dx + dy * dy + dz * dz < rc * rc) {
                            if (n >= nb_cap) { nb_cap *= 2; nb_list = realloc(nb_list, sizeof(int) * nb_cap); }
                            nb_list[n++] = j;
                        }
                    }
                }
            }
        }
    }
    nb_start[N] = n;
    for (int i = 0; i < N; i++) { xb0[i] = x[i]; yb0[i] = y[i]; zb0[i] = z[i]; }
    nbuilds++;
}

static int need_rebuild(void) {
    double lim = 0.25 * skin * skin;
    for (int i = 0; i < N; i++) {
        double dx = x[i] - xb0[i], dy = y[i] - yb0[i], dz = z[i] - zb0[i];
        if (Rc == 0) { if (dy > 0.5 * Ly) dy -= Ly; else if (dy < -0.5 * Ly) dy += Ly; }
        if (dx * dx + dy * dy + dz * dz > lim) return 1;
    }
    return 0;
}

static void compute_forces(void) {
    for (int i = 0; i < N; i++) {
        fx[i] = fy[i] = 0; fz[i] = -m[i] * g; tx[i] = ty[i] = tz[i] = 0; cnew[i].n = 0;
    }
    if (nbuilds == 0 || need_rebuild()) build_nbrs();
    for (int i = 0; i < N; i++) {
        for (int k = nb_start[i]; k < nb_start[i + 1]; k++) pair_force(i, nb_list[k]);
        wall_forces(i);
    }
    CList *t = cold; cold = cnew; cnew = t;
}

static void accumulate(void) {
    double com = 0, mt = 0, ke = 0;
    for (int i = 0; i < N; i++) {
        double zb = z[i] - zbox, vr = vz[i] - vbox;
        com += m[i] * zb; mt += m[i];
        ke += 0.5 * m[i] * (vx[i] * vx[i] + vy[i] * vy[i] + vr * vr);
        int hb = (int)(zb / Hbin); if (hb < 0) hb = 0; if (hb >= NYB) hb = NYB - 1;
        double dw = x[i] < W - x[i] ? x[i] : W - x[i], rr = 0;
        if (Rc > 0) { rr = sqrt((x[i] - Rc) * (x[i] - Rc) + (y[i] - Rc) * (y[i] - Rc)); dw = Rc - rr; }
        if (dw < 1.0) { accVW[cur_ph][hb] += vr; accNW[cur_ph][hb] += 1; }
        else if (dw < 2.0) { accVW1[cur_ph][hb] += vr; accNW1[cur_ph][hb] += 1; }
        if (Rc > 0 ? rr < 0.5 * Rc : fabs(x[i] - 0.5 * W) < 0.25 * W) { accVC[cur_ph][hb] += vr; accNC[cur_ph][hb] += 1; }
    }
    accCom[cur_ph] += com / mt; accKE[cur_ph] += ke; accCnt[cur_ph] += 1;
}

static void step(void) {
    for (int i = 0; i < N; i++) {
        vx[i] += fx[i] / m[i] * dt; vy[i] += fy[i] / m[i] * dt; vz[i] += fz[i] / m[i] * dt;
        wx[i] += tx[i] / I[i] * dt; wy[i] += ty[i] / I[i] * dt; wz[i] += tz[i] / I[i] * dt;
        x[i] += vx[i] * dt; y[i] += vy[i] * dt; z[i] += vz[i] * dt;
        if (Rc == 0) { if (y[i] < 0) y[i] += Ly; else if (y[i] >= Ly) y[i] -= Ly; }
    }
}

static void set_param(const char *kv) {
    char k[64]; double v;
    if (sscanf(kv, "%63[^=]=%lf", k, &v) != 2) return;
#define P(name, var) if (!strcmp(k, name)) { var = v; return; }
    P("W", W) P("Ly", Ly) P("Gamma", Gam) P("omega", om) P("mu", mu) P("muw", muw) P("e", e_pp) P("ew", e_w)
    P("R", Rc) P("kn", kn) P("polyd", polyd) P("Hbin", Hbin) P("tcdiv", tcdiv) P("muf", mu_floor) P("ef", e_floor) P("drop", drop_h)
#undef P
    if (!strcmp(k, "hertz")) { hertz = (int)v; return; }
}

static void pframe(FILE *f, float *buf, float t) {      /* one .pstrobe frame, coordinates as in .strobe */
    buf[0] = t;
    for (int i = 0; i < N; i++) {
        buf[1 + 2 * i] = (float)(Rc > 0 ? Rc - sqrt((x[i] - Rc) * (x[i] - Rc) + (y[i] - Rc) * (y[i] - Rc)) : x[i]);
        buf[2 + 2 * i] = (float)(z[i] - zbox);
    }
    fwrite(buf, sizeof(float), 2 * N + 1, f);
}

int main(int argc, char **argv) {
    int Nn = 3300, ncyc = 200, avg_from = 50, seed = 1, pstrobe_every = 0;
    double settle = 60.0;
    const char *prefix = "run3d";
    for (int a = 1; a < argc; a++) {
        char k[64], sv[512];
        if (sscanf(argv[a], "%63[^=]=%511s", k, sv) != 2) continue;
        if (!strcmp(k, "N")) Nn = atoi(sv);
        else if (!strcmp(k, "cycles")) ncyc = atoi(sv);
        else if (!strcmp(k, "avg_from")) avg_from = atoi(sv);
        else if (!strcmp(k, "seed")) seed = atoi(sv);
        else if (!strcmp(k, "pstrobe_every")) pstrobe_every = atoi(sv);
        else if (!strcmp(k, "settle")) settle = atof(sv);
        else if (!strcmp(k, "out")) prefix = strdup(sv);
        else set_param(argv[a]);
    }
    rng_s ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int k = 0; k < 20; k++) urand();
    N = Nn;
    double **arr[] = {&x, &y, &z, &vx, &vy, &vz, &wx, &wy, &wz, &fx, &fy, &fz, &tx, &ty, &tz, &r, &m, &I};
    for (unsigned k = 0; k < sizeof arr / sizeof *arr; k++) *arr[k] = calloc(N, sizeof(double));
    cold = calloc(N, sizeof(CList)); cnew = calloc(N, sizeof(CList));
    double rho = 6.0 / M_PI;
    for (int i = 0; i < N; i++) {
        r[i] = 0.5 * (1.0 + polyd * (2 * urand() - 1));
        m[i] = rho * 4.0 / 3.0 * M_PI * r[i] * r[i] * r[i];
        I[i] = 0.4 * m[i] * r[i] * r[i];
    }
    if (Rc > 0) { W = Ly = 2 * Rc; }
    /* placement: square layers, spacing 1.12, jittered (inside the cylinder if Rc > 0) */
    int nxp = (int)floor((W - 1.2) / 1.12) + 1, nyp = (int)floor(Ly / 1.12);
    for (int i = 0, k = 0, layer = 0; i < N; k++) {
        if (k == nxp * nyp) { k = 0; layer++; }
        double px = 0.6 + (k % nxp) * 1.12, py = Rc > 0 ? 0.6 + (k / nxp) * 1.12 : (k / nxp + 0.5) * (Ly / nyp);
        if (Rc > 0 && (px - Rc) * (px - Rc) + (py - Rc) * (py - Rc) > (Rc - 0.6) * (Rc - 0.6)) continue;
        x[i] = px + 0.02 * (urand() - 0.5); y[i] = py + 0.02 * (urand() - 0.5);
        z[i] = 0.6 + layer * 1.12 + 0.05 * urand();
        vx[i] = 0.1 * (urand() - 0.5); vy[i] = 0.1 * (urand() - 0.5); vz[i] = 0.1 * (urand() - 0.5);
        i++;
    }
    A = Gam * g / (om * om); T = 2 * M_PI / om;
    double mmin = 1e9, rmin = 1e9;
    for (int i = 0; i < N; i++) { if (m[i] < mmin) mmin = m[i]; if (r[i] < rmin) rmin = r[i]; }
    double meff = 0.5 * mmin;
    double le = log(e_pp < e_w ? e_pp : e_w), bf = -le / sqrt(M_PI * M_PI + le * le);
    double tc;
    if (!hertz) {
        tc = M_PI / (sqrt(kn / meff) * sqrt(1 - bf * bf));
    } else {
        double v_char = 3.0 * (Gam > 0 ? Gam / om : 0.0) + (drop_h > 0 ? sqrt(2.0 * g * drop_h) : 0.0);
        if (v_char < 5.0) v_char = 5.0;
        double Reff_min = 0.5 * rmin;
        tc = 2.943 * pow(5.0 * meff / (4.0 * kn * sqrt(Reff_min)), 0.4) * pow(v_char, -0.2);
    }
    int spc = (int)ceil(T / (tc / tcdiv));
    if (spc % NPH) spc += NPH - spc % NPH;
    dt = T / spc;
    { double l1 = log(e_pp), l2 = log(e_w); bfac_pp = -l1 / sqrt(M_PI * M_PI + l1 * l1); bfac_w = -l2 / sqrt(M_PI * M_PI + l2 * l2); }
    csz = 1.0 + polyd + skin + 0.05;
    ncx = (int)ceil(W / csz) + 1;
    ncy = (int)floor(Ly / csz); cszy = Ly / ncy;
    ncz = (int)((double)N / (W * Ly) * 1.6 + 40) + 1;
    head = malloc(sizeof(int) * ncx * ncy * ncz); nxt = malloc(sizeof(int) * N);
    if (Rc == 0 && ncy < 3) { fprintf(stderr, "Ly too small for the cell grid (need >= %.2f)\n", 3 * csz); return 1; }
    xb0 = calloc(N, 8); yb0 = calloc(N, 8); zb0 = calloc(N, 8); nb_start = calloc(N + 1, sizeof(int));
    nb_cap = 16 * N; nb_list = malloc(sizeof(int) * nb_cap);

    char fn[600];
    double mass = 0; for (int i = 0; i < N; i++) mass += m[i];
    snprintf(fn, sizeof fn, "%s.meta", prefix);
    FILE *fm = fopen(fn, "w");
    fprintf(fm, "dim 3\nN %d\nNsmall %d\nW %g\nLy %g\nGamma %g\nomega %g\nA %g\nT %g\nmu %g\nmuw %g\ne %g\new %g\n"
                "kn %g\nktr %g\npolyd %g\nD 0\nperiodic 0\ntilt 0\ndt %g\nspc %d\ncycles %d\navg_from %d\nseed %d\n"
                "Hbin %g\nNPH %d\nNYB %d\nmuf %g\nef %g\nmass %g\nR %g\n",
            N, N, W, Ly, Gam, om, A, T, mu, muw, e_pp, e_w, kn, ktr, polyd, dt, spc, ncyc, avg_from, seed, Hbin,
            NPH, NYB, mu_floor, e_floor, mass, Rc);
    if (drop_h > 0) fprintf(fm, "drop %g\n", drop_h);           /* only when set: default meta unchanged */
    if (hertz) fprintf(fm, "hertz %d\n", hertz);
    fprintf(fm, "radii");
    for (int i = 0; i < N; i++) fprintf(fm, " %.6f", r[i]);
    fprintf(fm, "\n"); fclose(fm);

    for (int s = 0, nset = (int)(settle / dt); s < nset; s++) {
        compute_forces();
        for (int i = 0; i < N; i++) {
            double d = 1 - 0.2 * dt;
            vx[i] *= d; vy[i] *= d; vz[i] *= d;
        }
        step();
    }
    if (drop_h > 0)                 /* drop test: the settled bed starts drop_h above its rest position, at rest */
        for (int i = 0; i < N; i++) { z[i] += drop_h; vx[i] = vy[i] = vz[i] = wx[i] = wy[i] = wz[i] = 0; }
    snprintf(fn, sizeof fn, "%s.strobe", prefix); FILE *fs = fopen(fn, "wb");
    snprintf(fn, sizeof fn, "%s.log", prefix); FILE *fl = fopen(fn, "w");
    FILE *fps = NULL;
    if (pstrobe_every > 0) { snprintf(fn, sizeof fn, "%s.pstrobe", prefix); fps = fopen(fn, "wb"); }
    fprintf(fl, "# cycle  bed_com  0  0  0  KE  wallclock\n");
    clock_t c0 = clock();
    float *buf = malloc(sizeof(float) * (2 * N + 1));
    for (int cyc = 0; cyc <= ncyc; cyc++) {
        buf[0] = (float)cyc;
        double com = 0, ke = 0;
        for (int i = 0; i < N; i++) {
            buf[1 + 2 * i] = (float)(Rc > 0 ? Rc - sqrt((x[i] - Rc) * (x[i] - Rc) + (y[i] - Rc) * (y[i] - Rc)) : x[i]); buf[2 + 2 * i] = (float)(z[i] - zbox);
            com += m[i] * (z[i] - zbox); ke += 0.5 * m[i] * (vx[i] * vx[i] + vy[i] * vy[i] + (vz[i] - vbox) * (vz[i] - vbox));
        }
        fwrite(buf, sizeof(float), 2 * N + 1, fs); fflush(fs);
        fprintf(fl, "%d %.5f 0 0 0 %.5g %.2f\n", cyc, com / mass, ke, (double)(clock() - c0) / CLOCKS_PER_SEC);
        fflush(fl);
        if (cyc == ncyc) break;
        int acc_on = cyc >= avg_from;
        int pstr = fps && acc_on && cyc % pstrobe_every == 0;
        for (int s = 0; s < spc; s++) {
            double tt = ((double)cyc * spc + s) * dt;
            zbox = A * sin(om * tt); vbox = A * om * cos(om * tt);
            cur_ph = (s * NPH) / spc;
            if (pstr && (s == 0 || (s * NPH) / spc != ((s - 1) * NPH) / spc)) pframe(fps, buf, (float)(cyc + (double)s / spc));
            do_acc = acc_on && (s % 5 == 0);
            compute_forces();
            if (do_acc) accumulate();
            step();
        }
        double tt = (double)(cyc + 1) * spc * dt;
        zbox = A * sin(om * tt); vbox = A * om * cos(om * tt);
        if (pstr) pframe(fps, buf, (float)(cyc + 1));
    }
    fclose(fs); fclose(fl);
    if (fps) fclose(fps);
    snprintf(fn, sizeof fn, "%s.phase", prefix);
    FILE *fp = fopen(fn, "w");
    fprintf(fp, "# ph hb cnt FtL FtR FnW VW NW VW1 NW1 VC NC slip slipcnt floor com KE\n");
    for (int p = 0; p < NPH; p++)
        for (int h = 0; h < NYB; h++)
            fprintf(fp, "%d %d %g %g %g %g %g %g %g %g %g %g %g %g %g %g %g\n", p, h, accCnt[p], accFtL[p][h],
                    accFtR[p][h], accFnW[p][h], accVW[p][h], accNW[p][h], accVW1[p][h], accNW1[p][h], accVC[p][h],
                    accNC[p][h], accSlip[p][h], accSlipCnt[p][h], accFloor[p], accCom[p], accKE[p]);
    fclose(fp);
    fprintf(stderr, "done %s: %d cycles, spc %d, dt %.3g, %.1fs, %d neighbour-list builds\n", prefix, ncyc, spc, dt,
            (double)(clock() - c0) / CLOCKS_PER_SEC, nbuilds);
    return 0;
}
