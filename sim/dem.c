/*
 * dem.c — 2D soft-disk DEM of a vertically shaken box (granular convection / Brazil nut).
 *
 * Units: mean grain diameter d = 1, gravity g = 1, mass of a d=1 disk = 1 (rho = 4/pi).
 * Time unit sqrt(d/g).
 *
 * Contact law: linear spring-dashpot normal force (constant restitution e per pair),
 * Cundall-Strack tangential spring with Coulomb cap (static + sliding friction),
 * full rotation. Side walls (optionally periodic x) and floor move with the box:
 *     y_box(t) = A sin(omega t),  Gamma = A omega^2 / g.
 *
 * Usage: dem key=value ...   (see defaults in main)
 * Outputs (prefix):
 *   .strobe  float32 frames at phase 0 of every cycle: [cycle, x0,y0,x1,y1,...] (box frame)
 *   .pstrobe (only with pstrobe_every=K > 0) float32 frames at the 48 phase bins (pnph=M: M bins) of every K-th cycle from
 *            avg_from, plus the end of that cycle: [cycle + p/48, x0,y0,...] (box frame; note 27)
 *   .meta    text: parameters, radii, masses
 *   .phase   text: phase x height resolved wall tractions and slip velocities
 *   .log     text: one line per cycle (bed height, intruder position, kinetic energy)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NPH 48
#define NYB 96

typedef struct {
    int n, cap;
    int *j;
    double *xi;
} CList;

static int N;            /* number of particles (incl. intruder at index 0 if present) */
static double *x, *y, *vx, *vy, *w, *fx, *fy, *tq, *r, *m, *I;
static CList *cold, *cnew;

/* parameters */
static double W = 40, Gam = 3.0, om = 2.0, mu = 0.5, muw = 0.5, e_pp = 0.8, e_w = 0.8;
static double kn = 2e4, ktr = 2.0 / 7.0, polyd = 0.1, g = 1.0;
static int periodic = 0, has_intr = 0, hertz = 0;
static double D_intr = 0, rho_intr = 1.0, y_intr0 = -1;
static double wall_tilt = 0.0; /* walls lean outward by angle (rad) if >0: x_left = -tan*y */
static double Hbin = 1.0;      /* height bin size */
static double rough_floor = 0; /* unused placeholder */
static double rwall = 0;       /* rough walls: radius of fixed half-grains centred on each wall line, touching (0 = flat) */
static double e_floor = -1; /* floor restitution (default = ew) */
static double drop_h = 0;   /* > 0: after settling, lift every grain by drop_h (drop test; use with Gamma=0) */
static double mu_floor = -1; /* floor friction (default = muw) */
static double Ifac = 1.0; /* multiplies moment of inertia (large = no spin) */
static double top_mult = 1.0; /* > 1: multiplies mass and inertia of top W grains (heavy lid, note 47) */
static double mu_land = -1.0, mu_base = 0.5, muw_land = -1.0; /* landing-window friction overrides (bins 36..47, 0..3; note 48) */
static double vimp_drop = 0.0, g_drop = -1.0; /* snapshot drop velocity and gravity override (note 48) */
static char *snap_file = NULL; /* optional pre-landing snapshot file (x y r per grain; note 48) */
static double tcdiv = 30.0; /* time steps per collision time */
static double wph1 = -1, wph2 = -1; /* wall friction only for phase in [wph1,wph2) (rad, may wrap) */
static double muw_eff = 0.5;  /* current wall friction (gated) */

/* cell grid */
static int ncx, ncy, *head, *nxt;
static double csz, ymaxgrid;

static double A, T, dt, tnow = 0, ybox = 0, vbox = 0;
static double beta_n;
static double bfac_pp, bfac_w; /* damping rate factor: gamma = 2 m_eff * beta_fac * sqrt(kn/m_eff) */

/* accumulators */
static double accFtL[NPH][NYB], accFtR[NPH][NYB], accFnW[NPH][NYB];
static double accVW[NPH][NYB], accNW[NPH][NYB], accVC[NPH][NYB], accNC[NPH][NYB];
static double accVyW1[NPH][NYB], accNW1[NPH][NYB];
static double accFloor[NPH], accCom[NPH], accKE[NPH], accCnt[NPH];
static double accSlipL[NPH][NYB], accSlipCnt[NPH][NYB]; /* wall-contact sliding fraction */
/* wall contacts split by state (k = 0 stuck, 1 sliding): count, sum Fn, sum Fy (vertical force on grain),
   sum grain vertical velocity relative to the box, sum spin*radius (.wallc output) */
static double wcN[2][NPH][NYB], wcFn[2][NPH][NYB], wcFy[2][NPH][NYB], wcV[2][NPH][NYB], wcS[2][NPH][NYB];
static int do_acc = 0;
static int cur_ph;
/* stress / temperature accumulators: [phase][height][region] region 0 = wall bands (<2 d), 1 = centre half, 2 = all */
#define NXR 3
static double aSxx[NPH][NYB][NXR], aSyy[NPH][NYB][NXR], aSxy[NPH][NYB][NXR], aNc[NPH][NYB][NXR];
static double aM[NPH][NYB][NXR], aMvx[NPH][NYB][NXR], aMvy[NPH][NYB][NXR];
static double aMvxx[NPH][NYB][NXR], aMvyy[NPH][NYB][NXR], aMvxy[NPH][NYB][NXR];
static int region_flags(double xx) {
    int f = 4; /* bit2: all */
    if (!periodic) { double dw = xx < W - xx ? xx : W - xx; if (dw < 2.0) f |= 1; }
    if (fabs(xx - 0.5 * W) < 0.25 * W) f |= 2;
    return f;
}

static unsigned long long rng_s = 88172645463325252ULL;
static double urand(void) {
    rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17;
    return (rng_s >> 11) * (1.0 / 9007199254740992.0);
}

static void clist_init(CList *c, int cap) {
    c->n = 0; c->cap = cap;
    c->j = malloc(sizeof(int) * cap);
    c->xi = malloc(sizeof(double) * cap);
}

static double find_xi(int i, int j) {
    CList *c = &cold[i];
    for (int k = 0; k < c->n; k++)
        if (c->j[k] == j) return c->xi[k];
    return 0.0;
}
static void store_xi(int i, int j, double xi) {
    CList *c = &cnew[i];
    if (c->n < c->cap) { c->j[c->n] = j; c->xi[c->n] = xi; c->n++; }
}

/* generic contact: particle i with body j (j>=0 particle, j<0 wall) */
/* nx,ny: unit normal pointing from j to i; ov: overlap; rj: radius of j (0 for wall)
 * vjx,vjy,wj: velocity/spin of j. meff: reduced mass. returns force on i components & tangential */
static void contact_hertz(int i, int jid, double nxn, double nyn, double ov, double rj, double vjx,
                          double vjy, double wj, double meff, double muc, double ec, double *Fx,
                          double *Fy, double *Ft_out, double *Fn_out, int *slid) {
    double tx = -nyn, ty = nxn;
    double dvx = vx[i] - vjx, dvy = vy[i] - vjy;
    double vn = -(dvx * nxn + dvy * nyn); /* approach speed >0 */
    double vt = dvx * tx + dvy * ty - (w[i] * r[i] + wj * rj);
    double bfac;
    if (ec == e_pp) bfac = bfac_pp; else if (ec == e_w) bfac = bfac_w; else {
        double le = log(ec); bfac = -le / sqrt(M_PI * M_PI + le * le);
    }
    double Reff = (rj > 0.0) ? (r[i] * rj / (r[i] + rj)) : r[i];
    double kn_h = kn * sqrt(Reff * ov);
    double Sn = 1.5 * kn_h;
    double gn = 2.0 * sqrt(5.0 / 6.0) * bfac * sqrt(Sn * meff);
    double Fn = kn_h * ov + gn * vn;
    if (Fn < 0) Fn = 0;
    double kt = ktr * Sn;
    double xi = find_xi(i, jid) + vt * dt;
    double Ft = -kt * xi;
    double Fmax = muc * Fn;
    *slid = 0;
    if (fabs(Ft) > Fmax) {
        Ft = (Ft > 0 ? Fmax : -Fmax);
        xi = (kt > 1e-12) ? (-Ft / kt) : 0.0;
        *slid = 1;
    }
    store_xi(i, jid, xi);
    *Fx = Fn * nxn + Ft * tx;
    *Fy = Fn * nyn + Ft * ty;
    *Ft_out = Ft;
    *Fn_out = Fn;
}

static inline void contact(int i, int jid, double nxn, double nyn, double ov, double rj, double vjx,
                           double vjy, double wj, double meff, double muc, double ec, double *Fx,
                           double *Fy, double *Ft_out, double *Fn_out, int *slid) {
    if (__builtin_expect(hertz, 0)) {
        contact_hertz(i, jid, nxn, nyn, ov, rj, vjx, vjy, wj, meff, muc, ec, Fx, Fy, Ft_out, Fn_out, slid);
        return;
    }
    double tx = -nyn, ty = nxn;
    double dvx = vx[i] - vjx, dvy = vy[i] - vjy;
    double vn = -(dvx * nxn + dvy * nyn); /* approach speed >0 */
    double vt = dvx * tx + dvy * ty - (w[i] * r[i] + wj * rj);
    double bfac;
    if (ec == e_pp) bfac = bfac_pp; else if (ec == e_w) bfac = bfac_w; else {
        double le = log(ec); bfac = -le / sqrt(M_PI * M_PI + le * le);
    }
    double gn = 2.0 * bfac * sqrt(kn * meff);
    double Fn = kn * ov + gn * vn;
    if (Fn < 0) Fn = 0;
    double kt = ktr * kn;
    double xi = find_xi(i, jid) + vt * dt;
    double Ft = -kt * xi;
    double Fmax = muc * Fn;
    *slid = 0;
    if (fabs(Ft) > Fmax) {
        Ft = (Ft > 0 ? Fmax : -Fmax);
        xi = -Ft / kt;
        *slid = 1;
    }
    store_xi(i, jid, xi);
    *Fx = Fn * nxn + Ft * tx;
    *Fy = Fn * nyn + Ft * ty;
    *Ft_out = Ft;
    *Fn_out = Fn;
}

static void build_cells(void) {
    for (int c = 0; c < ncx * ncy; c++) head[c] = -1;
    int i0 = has_intr ? 1 : 0;
    for (int i = i0; i < N; i++) {
        int cx = (int)floor(x[i] / csz);
        if (cx < 0) cx = 0;
        if (cx >= ncx) cx = ncx - 1;
        int cy = (int)floor((y[i] - ybox + 2.0) / csz);
        if (cy < 0) cy = 0;
        if (cy >= ncy) cy = ncy - 1;
        int c = cy * ncx + cx;
        nxt[i] = head[c];
        head[c] = i;
    }
}

static double wrapdx(double dx) {
    if (!periodic) return dx;
    if (dx > 0.5 * W) dx -= W;
    else if (dx < -0.5 * W) dx += W;
    return dx;
}

static void pair_force(int i, int j) {
    double dx = wrapdx(x[i] - x[j]), dy = y[i] - y[j];
    double rs = r[i] + r[j];
    double d2 = dx * dx + dy * dy;
    if (d2 >= rs * rs) return;
    double dist = sqrt(d2);
    double nxn = dx / dist, nyn = dy / dist;
    double meff = m[i] * m[j] / (m[i] + m[j]);
    double Fx, Fy, Ft, Fn;
    int slid;
    contact(i, j, nxn, nyn, rs - dist, r[j], vx[j], vy[j], w[j], meff, mu, e_pp, &Fx, &Fy, &Ft, &Fn,
            &slid);
    fx[i] += Fx; fy[i] += Fy; fx[j] -= Fx; fy[j] -= Fy;
    tq[i] += -r[i] * Ft;
    tq[j] += -r[j] * Ft;
    if (do_acc) {
        double xm = x[j] + 0.5 * dx, ym = y[j] + 0.5 * dy - ybox;
        if (periodic) { if (xm < 0) xm += W; else if (xm >= W) xm -= W; }
        int hb = (int)(ym / Hbin); if (hb < 0) hb = 0; if (hb >= NYB) hb = NYB - 1;
        int f = region_flags(xm);
        for (int rr = 0; rr < NXR; rr++) if (f & (1 << rr)) {
            aSxx[cur_ph][hb][rr] += Fx * dx; aSyy[cur_ph][hb][rr] += Fy * dy;
            aSxy[cur_ph][hb][rr] += 0.5 * (Fx * dy + Fy * dx); aNc[cur_ph][hb][rr] += 1;
        }
    }
}

static void wc_acc(int i, int hb, int slid, double Fn, double Fy, double side) {
    int k = slid ? 1 : 0;
    wcN[k][cur_ph][hb] += 1; wcFn[k][cur_ph][hb] += Fn; wcFy[k][cur_ph][hb] += Fy;
    wcV[k][cur_ph][hb] += vy[i] - vbox; wcS[k][cur_ph][hb] += side * w[i] * r[i];
}

static void wall_forces(int i) {
    double Fx, Fy, Ft, Fn;
    int slid;
    double yb = y[i] - ybox; /* height in box frame */
    int hb = (int)(yb / Hbin);
    if (hb < 0) hb = 0;
    if (hb >= NYB) hb = NYB - 1;
    /* floor */
    double ov = r[i] - yb;
    if (ov > 0) {
        contact(i, -3, 0.0, 1.0, ov, 0.0, 0.0, vbox, 0.0, m[i], mu_floor < 0 ? muw : mu_floor, e_floor < 0 ? e_w : e_floor, &Fx, &Fy, &Ft, &Fn, &slid);
        fx[i] += Fx; fy[i] += Fy; tq[i] += -r[i] * Ft;
        if (do_acc) accFloor[cur_ph] += Fn;
    }
    if (periodic) return;
    /* left wall: line through (xl(yb),.) ; tilt: wall leans outward with height */
    double ct = cos(wall_tilt), st = sin(wall_tilt);
    /* left wall normal (pointing into box): (ct, st)?  wall line x = -tan(tilt)*yb.
       Outward-leaning left wall: points (−yb tan, yb). Inward normal n = (cos, sin)?? For
       a wall leaning outward (top further left), the inward normal tilts upward: n=(ct, st).
       distance of particle from wall line: (x - (-yb*tan)) * ct = x*ct + yb*st */
    double dl = x[i] * ct + yb * st;
    ov = r[i] - dl;
    if (ov > 0) {
        contact(i, -1, ct, st, ov, 0.0, 0.0, vbox, 0.0, m[i], muw_eff, e_w, &Fx, &Fy, &Ft, &Fn, &slid);
        fx[i] += Fx; fy[i] += Fy; tq[i] += -r[i] * Ft;
        if (do_acc) {
            accFtL[cur_ph][hb] += Fy;
            accFnW[cur_ph][hb] += Fn;
            accSlipL[cur_ph][hb] += slid;
            accSlipCnt[cur_ph][hb] += 1;
            wc_acc(i, hb, slid, Fn, Fy, -1.0);
        }
    }
    /* right wall: x = W + yb*tan; inward normal (-ct, st) */
    double dr = (W - x[i]) * ct + yb * st;
    ov = r[i] - dr;
    if (ov > 0) {
        contact(i, -2, -ct, st, ov, 0.0, 0.0, vbox, 0.0, m[i], muw_eff, e_w, &Fx, &Fy, &Ft, &Fn, &slid);
        fx[i] += Fx; fy[i] += Fy; tq[i] += -r[i] * Ft;
        if (do_acc) {
            accFtR[cur_ph][hb] += Fy;
            accFnW[cur_ph][hb] += Fn;
            accSlipL[cur_ph][hb] += slid;
            accSlipCnt[cur_ph][hb] += 1;
            wc_acc(i, hb, slid, Fn, Fy, 1.0);
        }
    }
    if (rwall > 0 && wall_tilt == 0) {
        /* rough walls: fixed disks of radius rwall at (0, (k+1/2)*2rwall) and (W, same), box frame */
        double sp = 2.0 * rwall;
        int k0 = (int)floor(yb / sp - 0.5);
        for (int side = 0; side < 2; side++) {
            double xw = side ? W : 0.0;
            if (fabs(x[i] - xw) > r[i] + rwall) continue;
            for (int k = k0 - 1; k <= k0 + 2; k++) {
                if (k < 0) continue;
                double dx = x[i] - xw, dy = yb - (k + 0.5) * sp;
                double d2 = dx * dx + dy * dy, rs = r[i] + rwall;
                if (d2 >= rs * rs) continue;
                double dist = sqrt(d2);
                int jid = -10 - 2 * k - side;
                contact(i, jid, dx / dist, dy / dist, rs - dist, rwall, 0.0, vbox, 0.0, m[i], muw_eff, e_w,
                        &Fx, &Fy, &Ft, &Fn, &slid);
                fx[i] += Fx; fy[i] += Fy; tq[i] += -r[i] * Ft;
                if (do_acc) {
                    if (side) accFtR[cur_ph][hb] += Fy; else accFtL[cur_ph][hb] += Fy;
                    accFnW[cur_ph][hb] += fabs(Fx);
                    accSlipL[cur_ph][hb] += slid;
                    accSlipCnt[cur_ph][hb] += 1;
                    wc_acc(i, hb, slid, fabs(Fx), Fy, side ? 1.0 : -1.0);
                }
            }
        }
    }
}

static void compute_forces(void) {
    for (int i = 0; i < N; i++) {
        fx[i] = 0; fy[i] = -m[i] * g; tq[i] = 0;
        cnew[i].n = 0;
    }
    build_cells();
    int i0 = has_intr ? 1 : 0;
    for (int i = i0; i < N; i++) {
        int cx = (int)floor(x[i] / csz);
        if (cx < 0) cx = 0;
        if (cx >= ncx) cx = ncx - 1;
        int cy = (int)floor((y[i] - ybox + 2.0) / csz);
        if (cy < 0) cy = 0;
        if (cy >= ncy) cy = ncy - 1;
        for (int ddy = -1; ddy <= 1; ddy++) {
            int yy = cy + ddy;
            if (yy < 0 || yy >= ncy) continue;
            for (int ddx = -1; ddx <= 1; ddx++) {
                int xx = cx + ddx;
                if (periodic) xx = (xx + ncx) % ncx;
                else if (xx < 0 || xx >= ncx) continue;
                for (int j = head[yy * ncx + xx]; j >= 0; j = nxt[j])
                    if (j > i) pair_force(i, j);
            }
        }
        wall_forces(i);
    }
    if (has_intr) {
        for (int j = 1; j < N; j++) {
            double dy = y[0] - y[j];
            if (fabs(dy) > r[0] + r[j]) continue;
            pair_force(0, j);
        }
        wall_forces(0);
    }
    CList *tmp = cold; cold = cnew; cnew = tmp;
}

static void accumulate(void) {
    double com = 0, mt = 0, ke = 0;
    for (int i = 0; i < N; i++) {
        double yb = y[i] - ybox;
        com += m[i] * yb; mt += m[i];
        double vr = vy[i] - vbox;
        ke += 0.5 * m[i] * (vx[i] * vx[i] + vr * vr);
        int hb = (int)(yb / Hbin);
        if (hb < 0) hb = 0;
        if (hb >= NYB) hb = NYB - 1;
        if (i == 0 && has_intr) continue;
        {
            int f = region_flags(x[i]);
            double uy = vy[i] - vbox;
            for (int rr = 0; rr < NXR; rr++) if (f & (1 << rr)) {
                aM[cur_ph][hb][rr] += m[i]; aMvx[cur_ph][hb][rr] += m[i] * vx[i]; aMvy[cur_ph][hb][rr] += m[i] * uy;
                aMvxx[cur_ph][hb][rr] += m[i] * vx[i] * vx[i]; aMvyy[cur_ph][hb][rr] += m[i] * uy * uy;
                aMvxy[cur_ph][hb][rr] += m[i] * vx[i] * uy;
            }
        }
        double xl = x[i] + yb * tan(wall_tilt); /* distance-ish from left wall */
        double xr = W + yb * tan(wall_tilt) - x[i];
        double dw = xl < xr ? xl : xr;
        if (!periodic && dw < 1.0) { accVW[cur_ph][hb] += vr; accNW[cur_ph][hb] += 1; }
        else if (!periodic && dw < 2.0) { accVyW1[cur_ph][hb] += vr; accNW1[cur_ph][hb] += 1; }
        double xc = periodic ? 1e9 : fabs(x[i] - 0.5 * W);
        if (periodic || xc < 0.25 * W) { accVC[cur_ph][hb] += vr; accNC[cur_ph][hb] += 1; }
    }
    accCom[cur_ph] += com / mt;
    accKE[cur_ph] += ke;
    accCnt[cur_ph] += 1;
}

static void usage_set(const char *kv) {
    char k[64]; double v;
    if (sscanf(kv, "%63[^=]=%lf", k, &v) != 2) return;
#define P(name, var) if (!strcmp(k, name)) { var = v; return; }
    P("W", W) P("Gamma", Gam) P("omega", om) P("mu", mu) P("muw", muw) P("e", e_pp) P("ew", e_w)
    P("kn", kn) P("polyd", polyd) P("D", D_intr) P("rhoI", rho_intr) P("yI", y_intr0)
    P("tilt", wall_tilt) P("Hbin", Hbin) P("wph1", wph1) P("wph2", wph2) P("muf", mu_floor) P("ef", e_floor) P("tcdiv", tcdiv) P("Ifac", Ifac) P("top_mult", top_mult) P("rwall", rwall) P("drop", drop_h)
#undef P
    if (!strcmp(k, "periodic")) { periodic = (int)v; return; }
    if (!strcmp(k, "hertz")) { hertz = (int)v; return; }
    if (!strcmp(k, "rough")) { rough_floor = v; return; }
}

int main(int argc, char **argv) {
    int Nsmall = 1200, ncyc = 200, avg_from = 50, seed = 1, strobe_every = 1, pstrobe_every = 0, pnph = NPH;
    double settle = 60.0;
    const char *prefix = "run";
    for (int a = 1; a < argc; a++) {
        char k[64]; char sv[512];
        if (sscanf(argv[a], "%63[^=]=%511s", k, sv) == 2) {
            if (!strcmp(k, "N")) Nsmall = atoi(sv);
            else if (!strcmp(k, "cycles")) ncyc = atoi(sv);
            else if (!strcmp(k, "avg_from")) avg_from = atoi(sv);
            else if (!strcmp(k, "seed")) seed = atoi(sv);
            else if (!strcmp(k, "settle")) settle = atof(sv);
            else if (!strcmp(k, "strobe_every")) strobe_every = atoi(sv);
            else if (!strcmp(k, "pstrobe_every")) pstrobe_every = atoi(sv);
            else if (!strcmp(k, "pnph")) pnph = atoi(sv);
            else if (!strcmp(k, "mu_land")) mu_land = atof(sv);
            else if (!strcmp(k, "muw_land")) muw_land = atof(sv);
            else if (!strcmp(k, "vimp_drop")) vimp_drop = atof(sv);
            else if (!strcmp(k, "g_drop")) g_drop = atof(sv);
            else if (!strcmp(k, "snap")) snap_file = strdup(sv);
            else if (!strcmp(k, "out")) prefix = strdup(sv);
            else usage_set(argv[a]);
        }
    }
    rng_s ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int k = 0; k < 20; k++) urand();
    has_intr = D_intr > 0;
    N = Nsmall + has_intr;
    x = calloc(N, 8); y = calloc(N, 8); vx = calloc(N, 8); vy = calloc(N, 8); w = calloc(N, 8);
    fx = calloc(N, 8); fy = calloc(N, 8); tq = calloc(N, 8); r = calloc(N, 8); m = calloc(N, 8);
    I = calloc(N, 8);
    cold = calloc(N, sizeof(CList)); cnew = calloc(N, sizeof(CList));
    for (int i = 0; i < N; i++) {
        int cap = (has_intr && i == 0) ? (int)(8 * D_intr + 16) : 16;
        clist_init(&cold[i], cap); clist_init(&cnew[i], cap);
    }
    double rho = 4.0 / M_PI;
    /* radii */
    for (int i = 0; i < N; i++) {
        if (has_intr && i == 0) {
            r[i] = 0.5 * D_intr;
            m[i] = rho_intr * rho * M_PI * r[i] * r[i];
        } else {
            r[i] = 0.5 * (1.0 + polyd * (2 * urand() - 1));
            m[i] = rho * M_PI * r[i] * r[i];
        }
        I[i] = Ifac * 0.5 * m[i] * r[i] * r[i];
    }
    /* placement: rows */
    int k = has_intr ? 1 : 0;
    double rowy = 0.6;
    double x0 = 0.6;
    double xI = 0.5 * W, yI = 0;
    if (has_intr) {
        yI = (y_intr0 >= 0 ? y_intr0 : r[0] + 0.05);
        x[0] = xI; y[0] = yI;
    }
    double px = x0;
    while (k < N) {
        double cand_x = px + 0.02 * (urand() - 0.5);
        int ok = 1;
        if (has_intr) {
            double dx = cand_x - xI, dy = rowy - yI;
            if (dx * dx + dy * dy < (r[0] + 0.62) * (r[0] + 0.62)) ok = 0;
        }
        if (ok) { x[k] = cand_x; y[k] = rowy + 0.05 * urand(); k++; }
        px += 1.12;
        if (px > W - 0.6) { px = x0 + (((int)(rowy / 1.12)) % 2) * 0.5; rowy += 1.12; }
    }
    for (int i = 0; i < N; i++) { vx[i] = 0.1 * (urand() - 0.5); vy[i] = 0.1 * (urand() - 0.5); }

    A = Gam * g / (om * om);
    T = 2 * M_PI / om;
    /* time step from smallest pair */
    double mmin = 1e9, rmin = 1e9;
    for (int i = 0; i < N; i++) { if (m[i] < mmin) mmin = m[i]; if (r[i] < rmin) rmin = r[i]; }
    double meff = 0.5 * mmin;
    double le = log(e_pp < e_w ? e_pp : e_w);
    double bf = -le / sqrt(M_PI * M_PI + le * le);
    double tc;
    if (!hertz) {
        double om0 = sqrt(kn / meff);
        tc = M_PI / (om0 * sqrt(1 - bf * bf));
    } else {
        double v_char = 3.0 * (Gam > 0 ? Gam / om : 0.0) + (drop_h > 0 ? sqrt(2.0 * g * drop_h) : 0.0);
        if (v_char < 5.0) v_char = 5.0;
        double Reff_min = 0.5 * rmin;
        tc = 2.943 * pow(5.0 * meff / (4.0 * kn * sqrt(Reff_min)), 0.4) * pow(v_char, -0.2);
    }
    int spc = (int)ceil(T / (tc / tcdiv)); /* steps per cycle */
    if (spc % NPH) spc += NPH - spc % NPH;
    dt = T / spc;
    (void)beta_n;
    { double l1 = log(e_pp), l2 = log(e_w); bfac_pp = -l1 / sqrt(M_PI*M_PI + l1*l1); bfac_w = -l2 / sqrt(M_PI*M_PI + l2*l2); }

    csz = 1.0 + polyd + 0.05;
    ncx = (int)floor(W / csz); if (ncx < 1) ncx = 1;
    if (!periodic) { ncx = (int)ceil((W + 4) / csz); }
    if (periodic) csz = W / ncx; /* exact tiling for wrap */
    ymaxgrid = (double)N / (W > 1 ? W : 1) * 1.5 + 40;
    ncy = (int)(ymaxgrid / csz) + 1;
    head = malloc(sizeof(int) * ncx * ncy);
    nxt = malloc(sizeof(int) * N);

    char fn[600];
    snprintf(fn, sizeof fn, "%s.meta", prefix);
    FILE *fm = fopen(fn, "w");
    fprintf(fm, "N %d\nNsmall %d\nW %g\nGamma %g\nomega %g\nA %g\nT %g\nmu %g\nmuw %g\ne %g\new %g\n"
                "kn %g\nktr %g\npolyd %g\nD %g\nrhoI %g\nperiodic %d\ntilt %g\ndt %g\nspc %d\n"
                "cycles %d\navg_from %d\nseed %d\nHbin %g\nNPH %d\nNYB %d\nwph1 %g\nwph2 %g\nmuf %g\nef %g\nrwall %g\nIfac %g\n",
            N, Nsmall, W, Gam, om, A, T, mu, muw, e_pp, e_w, kn, ktr, polyd, D_intr, rho_intr,
            periodic, wall_tilt, dt, spc, ncyc, avg_from, seed, Hbin, NPH, NYB, wph1, wph2, mu_floor, e_floor, rwall, Ifac);
    if (pnph != NPH) fprintf(fm, "pnph %d\n", pnph);                /* only when set: default meta unchanged */
    if (hertz) fprintf(fm, "hertz %d\n", hertz);
    if (top_mult != 1.0) {
        fprintf(fm, "top_mult %g\n", top_mult);
        int ntop = (int)W; if (ntop > N / 2) ntop = N / 2;
        int *ord = malloc(N * sizeof *ord);
        for (int i = 0; i < N; i++) ord[i] = i;
        for (int k = 0; k < ntop; k++) {
            int best = k;
            for (int j = k + 1; j < N; j++) if (y[ord[j]] > y[ord[best]]) best = j;
            int tmp = ord[k]; ord[k] = ord[best]; ord[best] = tmp;
            int idx = ord[k];
            m[idx] *= top_mult; I[idx] *= top_mult;
        }
        free(ord);
    }
    if (mu_land >= 0) fprintf(fm, "mu_land %g\n", mu_land);
    if (muw_land >= 0) fprintf(fm, "muw_land %g\n", muw_land);
    if (drop_h > 0) fprintf(fm, "drop %g\n", drop_h);
    fprintf(fm, "radii");
    for (int i = 0; i < N; i++) fprintf(fm, " %.6f", r[i]);
    fprintf(fm, "\n");
    fclose(fm);

    mu_base = mu; muw_eff = muw;
    /* settle with box at rest and extra damping */
    int nset = snap_file ? 0 : (int)(settle / dt);
    if (snap_file) {
        FILE *fsnap = fopen(snap_file, "r");
        if (!fsnap) { fprintf(stderr, "cannot open snap file %s\n", snap_file); return 1; }
        int ns = 0; fscanf(fsnap, "%d", &ns);
        for (int i = 0; i < ns && i < N; i++) {
            double rx; fscanf(fsnap, "%lf %lf %lf", &x[i], &y[i], &rx);
            r[i] = rx; m[i] = (4.0 / M_PI) * M_PI * rx * rx; I[i] = Ifac * 0.5 * m[i] * rx * rx;
            vx[i] = 0; vy[i] = -vimp_drop; w[i] = 0;
        }
        fclose(fsnap);
        if (g_drop >= 0) g = g_drop;
    }
    for (int s = 0; s < nset; s++) {
        compute_forces();
        for (int i = 0; i < N; i++) {
            double damp = 0.02;
            vx[i] += (fx[i] / m[i]) * dt - damp * vx[i] * dt * 10;
            vy[i] += (fy[i] / m[i]) * dt - damp * vy[i] * dt * 10;
            w[i] += tq[i] / I[i] * dt;
            x[i] += vx[i] * dt; y[i] += vy[i] * dt;
        }
    }
    if (drop_h > 0)                 /* drop test: the settled bed starts drop_h above its rest position, at rest */
        for (int i = 0; i < N; i++) { y[i] += drop_h; vx[i] = vy[i] = w[i] = 0; }

    snprintf(fn, sizeof fn, "%s.strobe", prefix);
    FILE *fs = fopen(fn, "wb");
    FILE *fps = NULL;
    if (pstrobe_every > 0) { snprintf(fn, sizeof fn, "%s.pstrobe", prefix); fps = fopen(fn, "wb"); }
    snprintf(fn, sizeof fn, "%s.log", prefix);
    FILE *fl = fopen(fn, "w");
    fprintf(fl, "# cycle  bed_com  ytop95  xI  yI  KE  wallclock\n");
    clock_t c0 = clock();
    float *buf = malloc(sizeof(float) * (2 * N + 1));
    int sample_every = 5;
    for (int cyc = 0; cyc <= ncyc; cyc++) {
        /* strobe at phase 0 */
        if (cyc % strobe_every == 0) {
            buf[0] = (float)cyc;
            for (int i = 0; i < N; i++) { buf[1 + 2 * i] = (float)x[i]; buf[2 + 2 * i] = (float)(y[i] - ybox); }
            fwrite(buf, sizeof(float), 2 * N + 1, fs);
        }
        {
            double com = 0, ke = 0; double mt = 0;
            for (int i = 0; i < N; i++) { com += m[i] * (y[i] - ybox); mt += m[i]; ke += 0.5 * m[i] * (vx[i] * vx[i] + (vy[i] - vbox) * (vy[i] - vbox)); }
            fprintf(fl, "%d %.5f 0 %.5f %.5f %.5g %.2f\n", cyc, com / mt, has_intr ? x[0] : 0.0,
                    has_intr ? y[0] - ybox : 0.0, ke, (double)(clock() - c0) / CLOCKS_PER_SEC);
            fflush(fl);
        }
        if (cyc == ncyc) break;
        do_acc = (cyc >= avg_from);
        int pstr = fps && cyc >= avg_from && cyc % pstrobe_every == 0;
        for (int s = 0; s < spc; s++) {
            double tt = (cyc * spc + s) * dt;
            tnow = tt;
            ybox = A * sin(om * tt);
            vbox = A * om * cos(om * tt);
            if (pstr && (s == 0 || (s * pnph) / spc != ((s - 1) * pnph) / spc)) {   /* first step of each phase bin */
                buf[0] = (float)(cyc + (double)s / spc);
                for (int i = 0; i < N; i++) { buf[1 + 2 * i] = (float)x[i]; buf[2 + 2 * i] = (float)(y[i] - ybox); }
                fwrite(buf, sizeof(float), 2 * N + 1, fps);
            }
            cur_ph = (s * NPH) / spc;
            if (mu_land >= 0) mu = (cur_ph >= 36 || cur_ph < 4) ? mu_land : mu_base;
            if (wph1 >= 0) {
                double phs = 2 * M_PI * (double)s / spc;
                int on = (wph1 <= wph2) ? (phs >= wph1 && phs < wph2) : (phs >= wph1 || phs < wph2);
                muw_eff = on ? muw : 0.0;
            } else muw_eff = muw;
            if (muw_land >= 0 && (cur_ph >= 36 || cur_ph < 4)) muw_eff = muw_land;
            int samp = do_acc && (s % sample_every == 0);
            int keep = do_acc;
            do_acc = samp;
            compute_forces();
            if (samp) accumulate();
            do_acc = keep;
            for (int i = 0; i < N; i++) {
                vx[i] += fx[i] / m[i] * dt;
                vy[i] += fy[i] / m[i] * dt;
                w[i] += tq[i] / I[i] * dt;
                x[i] += vx[i] * dt;
                y[i] += vy[i] * dt;
                if (periodic) { if (x[i] < 0) x[i] += W; else if (x[i] >= W) x[i] -= W; }
            }
        }
        tnow = (cyc + 1) * spc * dt;
        ybox = A * sin(om * tnow);
        vbox = A * om * cos(om * tnow);
        if (pstr) {
            buf[0] = (float)(cyc + 1);
            for (int i = 0; i < N; i++) { buf[1 + 2 * i] = (float)x[i]; buf[2 + 2 * i] = (float)(y[i] - ybox); }
            fwrite(buf, sizeof(float), 2 * N + 1, fps);
        }
    }
    fclose(fs); fclose(fl);
    if (fps) fclose(fps);

    snprintf(fn, sizeof fn, "%s.phase", prefix);
    FILE *fp = fopen(fn, "w");
    fprintf(fp, "# ph hb cnt FtL FtR FnW VW NW VW1 NW1 VC NC slip slipcnt floor com KE\n");
    for (int p = 0; p < NPH; p++)
        for (int h = 0; h < NYB; h++)
            fprintf(fp, "%d %d %g %g %g %g %g %g %g %g %g %g %g %g %g %g %g\n", p, h, accCnt[p],
                    accFtL[p][h], accFtR[p][h], accFnW[p][h], accVW[p][h], accNW[p][h], accVyW1[p][h],
                    accNW1[p][h], accVC[p][h], accNC[p][h], accSlipL[p][h], accSlipCnt[p][h],
                    accFloor[p], accCom[p], accKE[p]);
    fclose(fp);
    snprintf(fn, sizeof fn, "%s.wallc", prefix);
    FILE *fw = fopen(fn, "w");
    fprintf(fw, "# ph hb cnt | stuck: n Fn Fy V spin | sliding: n Fn Fy V spin  (sums over samples; V = grain vy - box; spin = side*w*r, side -1 left wall, +1 right: = velocity of the grain surface at the wall contact relative to its centre, sign so that rolling without slip gives spin = -V)\n");
    for (int p = 0; p < NPH; p++) for (int h = 0; h < NYB; h++)
        fprintf(fw, "%d %d %g %g %g %g %g %g %g %g %g %g %g\n", p, h, accCnt[p], wcN[0][p][h], wcFn[0][p][h], wcFy[0][p][h],
                wcV[0][p][h], wcS[0][p][h], wcN[1][p][h], wcFn[1][p][h], wcFy[1][p][h], wcV[1][p][h], wcS[1][p][h]);
    fclose(fw);
    snprintf(fn, sizeof fn, "%s.stress", prefix);
    FILE *fq = fopen(fn, "w");
    fprintf(fq, "# ph hb region cnt Sxx Syy Sxy Ncontacts M Mvx Mvy Mvxx Mvyy Mvxy  (sums over samples; contact stress = sum f_a l_b, compression > 0)\n");
    for (int p = 0; p < NPH; p++) for (int h = 0; h < NYB; h++) for (int rr = 0; rr < NXR; rr++)
        fprintf(fq, "%d %d %d %g %g %g %g %g %g %g %g %g %g %g\n", p, h, rr, accCnt[p], aSxx[p][h][rr], aSyy[p][h][rr],
                aSxy[p][h][rr], aNc[p][h][rr], aM[p][h][rr], aMvx[p][h][rr], aMvy[p][h][rr], aMvxx[p][h][rr],
                aMvyy[p][h][rr], aMvxy[p][h][rr]);
    fclose(fq);
    fprintf(stderr, "done %s: %d cycles, spc %d, dt %.3g, %.1fs\n", prefix, ncyc, spc, dt,
            (double)(clock() - c0) / CLOCKS_PER_SEC);
    return 0;
}
