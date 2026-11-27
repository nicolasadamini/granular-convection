#include <stdio.h>
#include <math.h>
#include <stdlib.h>

// 1-DOF unilateral elastic slab on vibrating plate z_p = sin(tau), g = 1/Gamma
// Optional wall friction drag: -drag * sign(v - vp) (when in flight or always)
static void sim(double G, double X, double zeta, double drag, int *out_rise, double *out_gap, double *out_gstd, double *out_lstd) {
    double r = 0.988 / X;
    double g = 1.0 / G;
    int nsteps = 2000;
    double dt = 2.0 * M_PI / nsteps;
    double z = 0.0, v = 1.0;
    double flr[48] = {0};
    int cnt[48] = {0};
    double gaps[80], lands[80];
    int nrec = 0;
    for (int cyc = 0; cyc < 140; cyc++) {
        double zmax = -1e9;
        int prev_c = 0;
        double lph = -1;
        for (int s = 0; s < nsteps; s++) {
            double tau = s * dt;
            double zp = sin(tau), vp = cos(tau);
            double u = zp - z, udot = vp - v;
            double f = 0.0;
            if (u > 0) {
                f = r*r * u + 2.0 * zeta * r * udot;
                if (f < 0) f = 0.0;
            }
            double fw = 0.0;
            if (drag > 0) {
                double dv = v - vp;
                fw = -drag * g * (dv > 0 ? 1.0 : (dv < 0 ? -1.0 : 0.0));
            }
            double a = f - g + fw;
            v += a * dt;
            z += v * dt;
            if (cyc >= 60) {
                int b = (s * 48) / nsteps;
                flr[b] += f / g;
                cnt[b]++;
                if (z - zp > zmax) zmax = z - zp;
                int inc = (f > 0.25 * g);
                if (inc && !prev_c && lph < 0) lph = (double)s / nsteps * 48.0;
                prev_c = inc;
            }
        }
        if (cyc >= 60) {
            gaps[nrec] = zmax;
            lands[nrec] = lph;
            nrec++;
        }
    }
    int pk = 0;
    for (int b = 0; b < 48; b++) { flr[b] /= cnt[b]; if (flr[b] > flr[pk]) pk = b; }
    int on = pk;
    for (int k = 0; k < 48; k++) { int p = (on + 47) % 48; if (flr[p] < 0.25) break; on = p; }
    *out_rise = (pk - on + 48) % 48;
    double mg = 0, ml = 0;
    for (int i = 0; i < nrec; i++) { mg += gaps[i]; ml += lands[i]; }
    mg /= nrec; ml /= nrec;
    double vg = 0, vl = 0;
    for (int i = 0; i < nrec; i++) { vg += (gaps[i]-mg)*(gaps[i]-mg); vl += (lands[i]-ml)*(lands[i]-ml); }
    *out_gap = mg; *out_gstd = sqrt(vg/nrec); *out_lstd = sqrt(vl/nrec);
}

int main() {
    double Gs[] = {1.8, 2.0, 2.5, 3.0, 3.5};
    double zetas[] = {0.70, 0.85, 1.00};
    double drags[] = {0.0, 0.15, 0.25};
    for (int id = 0; id < 3; id++) {
        for (int iz = 0; iz < 3; iz++) {
            double z = zetas[iz], dr = drags[id];
            printf("\n=== zeta=%.2f (e=%.3f), wall_drag=%.2f*Mg ===\n", z, z<1?exp(-M_PI*z/sqrt(1-z*z)):0.0, dr);
            printf("  G    X*(rise>=9)  X*(gstd>0.1)  0.247/(G-1)   X*(G-1)\n");
            for (int ig = 0; ig < 5; ig++) {
                double G = Gs[ig];
                double xr = -1, xj = -1;
                for (int ix = 1; ix <= 120; ix++) {
                    double X = 0.02 + 0.004 * ix;
                    int rise; double gap, gstd, lstd;
                    sim(G, X, z, dr, &rise, &gap, &gstd, &lstd);
                    if (xr < 0 && rise >= 9) xr = X;
                    if (xj < 0 && gstd > 0.10) xj = X;
                }
                printf(" %4.1f    %8.3f      %8.3f      %8.3f      %6.3f\n", G, xr, xj, 0.247/(G-1), xr>0?xr*(G-1):-1);
            }
        }
    }
    return 0;
}
