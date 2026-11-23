/* column.c -- two-lane column model of a shaken granular bed (note 07).
 *
 * The 2D DEM (dem.c) is reduced to layers 1 d thick. By symmetry only half the box is modelled,
 * from one wall to the centre line.
 *   bulk lane : H layers of mass rho*(W/2 - delta), stacked on the floor. Neighbouring layers
 *               (and the bottom layer with the floor) interact through stiff, one-sided
 *               spring-dashpot contacts with restitution e. This lane carries the bed's
 *               flight, impact, compaction and rebound (breathing).
 *   wall lane : H layers of mass rho*delta beside the bulk lane. They carry the same vertical
 *               stress as the bulk lane (same vertical force per unit width). Each is tied to its bulk
 *               layer by a spring-slider bond capped at mu_i * sigma_xx, and to the wall by a
 *               spring-slider capped at mu_w * N. sigma_yy is the local vertical stress of the
 *               bulk lane; sigma_xx = Kx * sigma_yy, N = Kn * sigma_yy (measured: Kx 1.1, Kn 1.13).
 * Units d = g = 1, grain mass 1 (rho = 1.05 mass per d^2, the DEM packing).
 * The output is the slip of the wall lane relative to the bulk per cycle (the wall-layer drift),
 * plus phase-resolved averages for comparison with the DEM (.colphase).
 *
 * usage: column key=value ...   (see defaults below)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXL 400
#define NPH 48

static int H = 29, cycles = 200, avg_from = 50;
static double W = 20, Gam = 3, om = 2, e = 0.8, muw = 0.5, mui = 0.25, delta = 1.0;
static double Kx = 1.1, Kn = 1.13, kn = 5e5, rho = 1.05, tcdiv = 30, ef = -1, kappa = 0, kbed = -1;
static char out[512] = "";

static void set(const char *k, const char *v) {
#define D(n, var) if (!strcmp(k, n)) { var = atof(v); return; }
#define I(n, var) if (!strcmp(k, n)) { var = atoi(v); return; }
    I("H", H) I("cycles", cycles) I("avg_from", avg_from)
    D("W", W) D("Gamma", Gam) D("omega", om) D("e", e) D("muw", muw) D("mui", mui) D("delta", delta)
    D("Kx", Kx) D("Kn", Kn) D("kappa", kappa) D("kbed", kbed) D("kn", kn) D("rho", rho) D("tcdiv", tcdiv) D("ef", ef)
    if (!strcmp(k, "out")) { strncpy(out, v, 511); return; }
    fprintf(stderr, "unknown key %s\n", k); exit(1);
}

static double damp(double k, double m, double ee) {
    double l = log(ee);
    return 2.0 * sqrt(k * m) * (-l) / sqrt(M_PI * M_PI + l * l);
}

int main(int argc, char **argv) {
    for (int a = 1; a < argc; a++) {
        char *eq = strchr(argv[a], '=');
        if (!eq) { fprintf(stderr, "bad arg %s\n", argv[a]); return 1; }
        *eq = 0; set(argv[a], eq + 1);
    }
    if (H > MAXL) H = MAXL;
    if (ef < 0) ef = e;
    double Wb = 0.5 * W - delta;
    double Mb = rho * Wb, Mw = rho * delta;
    if (kbed < 0) kbed = kn;
    double kb = kbed * Wb;                /* layer-layer stiffness: bed modulus (stress per unit strain) x width */
    double cb = damp(kb, 0.5 * Mb, e), cf = damp(kb, Mb, ef);
    double kc = kn, kt = kn;              /* bond and wall spring stiffness, per unit height */
    double tc = M_PI * sqrt(0.5 * Mb / kb);
    double tcw = M_PI * sqrt(Mw / (kc + kt));
    double dt = fmin(tc, tcw) / tcdiv;
    double A = Gam / (om * om), T = 2 * M_PI / om;
    long spc = (long)ceil(T / dt); dt = T / spc;

    static double y[MAXL], v[MAXL], f[MAXL], yw[MAXL], vw[MAXL], fw[MAXL];
    static double zc[MAXL], zw[MAXL], Fc[MAXL], sig[MAXL], Fv[MAXL + 1], Fm[MAXL + 1], om_[MAXL + 1];
    for (int i = 0; i < H; i++) {
        y[i] = 0.5 + i - (H - i) * (Mb / kb) * 0; v[i] = 0;
        yw[i] = y[i]; vw[i] = 0; zc[i] = 0; zw[i] = y[i] - 0.0;
    }
    /* accumulators */
    static double a_vc[NPH], a_floor[NPH], a_sigmid[NPH], a_q[NPH], a_w[NPH], a_N[NPH], a_fric[NPH], a_cnt[NPH];
    static double a_ws[NPH];
    double slip0 = 0, slip_sum = 0; int nslip = 0;
    int lo = (int)(0.2 * H), hi = (int)(0.8 * H);
    double zc_start[MAXL];

    for (int c = 0; c < cycles; c++) {
        if (c == avg_from) for (int i = 0; i < H; i++) zc_start[i] = zc[i];
        for (long s = 0; s < spc; s++) {
            double t = (c * spc + s) * dt;
            double yp = A * sin(om * t), vp = A * om * cos(om * t);
            /* vertical contacts in the bulk lane; Fv[i] = force between layer i-1 and i (Fv[0] = floor) */
            for (int i = 0; i <= H; i++) Fv[i] = 0;
            for (int i = 0; i < H; i++) {
                double ov = i == 0 ? 0.5 - (y[0] - yp) : 1.0 - (y[i] - y[i - 1]);
                double dv = i == 0 ? v[0] - vp : v[i] - v[i - 1];
                double F = 0;
                if (ov > 0) { F = kb * ov - (i == 0 ? cf : cb) * dv; if (F < 0) F = 0; }
                if (kappa > 0) {
                    /* swelling memory: after a peak force Fm at overlap om_, the contact keeps pushing
                       while it reopens, Fm*exp(-(om_ - ov)/kappa) (rate independent, scale free) */
                    if (F >= Fm[i]) { Fm[i] = F; om_[i] = ov; }
                    else if (Fm[i] > 0) {
                        double Fs = Fm[i] * exp(-(om_[i] - ov) / kappa);
                        if (Fs > F) F = Fs;
                        if (Fs < 1e-4 * Mb) Fm[i] = 0;
                    }
                }
                Fv[i] = F;
            }
            for (int i = 0; i < H; i++) {
                f[i] = Fv[i] - Fv[i + 1] - Mb;
                sig[i] = 0.5 * (Fv[i] + Fv[i + 1]) / Wb;
            }
            /* wall lane: bond to bulk and friction on the wall */
            for (int i = 0; i < H; i++) {
                double capc = mui * Kx * sig[i];          /* bond strength per unit height */
                double F = -kc * (yw[i] - y[i] - zc[i]);
                if (fabs(F) > capc) { F = F > 0 ? capc : -capc; zc[i] = yw[i] - y[i] + F / kc; }
                Fc[i] = F;
                double capw = muw * Kn * sig[i];
                double G = -kt * (yw[i] - yp - zw[i]);
                if (fabs(G) > capw) { G = G > 0 ? capw : -capw; zw[i] = yw[i] - yp + G / kt; }
                /* the wall lane shares the packing's vertical stress: same vertical force per unit width */
                fw[i] = (delta / Wb) * (Fv[i] - Fv[i + 1]) + F + G - Mw;
                f[i] -= F;
                /* light damping of the wall lane's bond vibration (not of slip) */
                fw[i] -= 2.0 * sqrt((kc + kt) * Mw) * 0.3 * (vw[i] - v[i]) * (fabs(Fc[i]) < capc);
                if (c >= avg_from) {
                    int b = (int)(fmod(om * t, 2 * M_PI) / (2 * M_PI) * NPH) % NPH;
                    if (i >= lo && i < hi) { a_N[b] += Kn * sig[i]; a_fric[b] += G; a_w[b] += vw[i] - v[i]; a_ws[b] += 1; }
                }
            }
            for (int i = 0; i < H; i++) {
                v[i] += f[i] / Mb * dt; y[i] += v[i] * dt;
                vw[i] += fw[i] / Mw * dt; yw[i] += vw[i] * dt;
            }
            if (getenv("TRACE") && c == cycles - 1 && s % (spc / 96) == 0) {
                int i = H / 2;
                fprintf(stderr, "%6.1f yp %+.3f vb-vp %+.3f w %+.4f sig %8.3f Fc %+8.3f capc %7.3f G %+8.3f capw %7.3f zc %+.4f\n",
                        fmod(om * t, 2 * M_PI) * 180 / M_PI, yp, v[i] - vp, vw[i] - v[i], sig[i], Fc[i], mui * Kx * sig[i],
                        -kt * (yw[i] - yp - zw[i]), muw * Kn * sig[i], zc[i]);
            }
            if (c >= avg_from) {
                int b = (int)(fmod(om * t, 2 * M_PI) / (2 * M_PI) * NPH) % NPH;
                double M = 0, P = 0, yc = 0;
                for (int i = 0; i < H; i++) { M += 1; P += v[i]; yc += y[i]; }
                yc /= M;
                double I2 = 0, Q = 0;
                for (int i = 0; i < H; i++) { I2 += (y[i] - yc) * (y[i] - yc); Q += (y[i] - yc) * v[i]; }
                a_vc[b] += P / M - vp;
                a_floor[b] += Fv[0] / (Mb * H);
                a_sigmid[b] += sig[H / 2];
                a_q[b] += Q / I2 * H;
                a_cnt[b] += 1;
            }
        }
    }
    double slip = 0;
    for (int i = lo; i < hi; i++) slip += (zc[i] - zc_start[i]);
    slip /= (hi - lo) * (double)(cycles - avg_from);
    printf("u_wall %.5f\n", slip);
    if (out[0]) {
        char fn[600]; snprintf(fn, sizeof fn, "%s.colphase", out);
        FILE *fo = fopen(fn, "w");
        fprintf(fo, "# H %d W %g Gamma %g omega %g e %g muw %g mui %g delta %g Kx %g Kn %g kn %g kappa %g u_wall %.6f\n",
                H, W, Gam, om, e, muw, mui, delta, Kx, Kn, kn, kappa, slip);
        fprintf(fo, "# ph vcom floor sig_mid q w N fric\n");
        for (int b = 0; b < NPH; b++)
            fprintf(fo, "%d %.5f %.5f %.5f %.5f %.5f %.5f %.5f\n", b, a_vc[b] / a_cnt[b], a_floor[b] / a_cnt[b],
                    a_sigmid[b] / a_cnt[b], a_q[b] / a_cnt[b], a_w[b] / a_ws[b], a_N[b] / a_ws[b], a_fric[b] / a_ws[b]);
        fclose(fo);
    }
    return 0;
}
