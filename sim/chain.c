/* Note 44: 1D chain of grain layers on a vibrating plate (units d, g, layer mass 1).
 * Layer i (centre y_i, lab frame) touches i+1 when y_{i+1} - y_i < 1 and the plate when y_0 - z < 0.5:
 * force k*overlap + c*approach speed, never pulling. Plate z = A sin(w t), A = G/w^2.
 * mode shake: settle, run `cycles`, average the last `avg` cycles per phase bin (48) of the box-frame
 *   positions; prints per bin: bottom layer, mean of layers in 20-80% of n.
 * mode drop: settle on a fixed plate, lift by h, release; prints t, COM, COM speed, bottom every 1e-3.
 * mode cycles (note 57): settle, run `cycles`, and for every cycle from `skip` on print one line per phase bin (48):
 *   cycle, bin, bottom gap y_0 - z - 0.5 at the bin start, plate force on layer 0 averaged over the bin.
 * usage: chain shake n k c G w cycles avg | chain cycles n k c G w cycles skip | chain drop n k c h tmax
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NPH 48
static int n; static double k, c, *y, *v, *f, fplate;
static void forces(double z, double vz) {
    for (int i = 0; i < n; i++) f[i] = -1.0;
    double d0 = 0.5 - (y[0] - z);
    fplate = 0;
    if (d0 > 0) { double F = k * d0 - c * (v[0] - vz); if (F > 0) { f[0] += F; fplate = F; } }
    for (int i = 0; i + 1 < n; i++) {
        double d = 1.0 - (y[i + 1] - y[i]);
        if (d > 0) { double F = k * d - c * (v[i + 1] - v[i]); if (F > 0) { f[i + 1] += F; f[i] -= F; } }
    }
}
static void settle(double dt) {
    for (int i = 0; i < n; i++) { y[i] = 0.5 + i; v[i] = 0; }
    for (long s = 0; s < (long)(30.0 / dt); s++) {
        forces(0, 0);
        for (int i = 0; i < n; i++) { v[i] = (v[i] + f[i] * dt) * 0.9995; y[i] += v[i] * dt; }
    }
}
int main(int argc, char **argv) {
    if (argc < 2) return 1;
    int shake = !strcmp(argv[1], "shake"), percyc = !strcmp(argv[1], "cycles");
    n = atoi(argv[2]); k = atof(argv[3]); c = atof(argv[4]);
    y = calloc(n, sizeof *y); v = calloc(n, sizeof *v); f = calloc(n, sizeof *f);
    double dt = 0.02 / sqrt(k);
    settle(dt);
    if (percyc) {
        double G = atof(argv[5]), w = atof(argv[6]); int cyc = atoi(argv[7]), skip = atoi(argv[8]);
        double A = G / (w * w), T = 2 * M_PI / w; long spc = (long)ceil(T / dt); spc = (spc + NPH - 1) / NPH * NPH; dt = T / spc;
        long per = spc / NPH;
        for (int cy = 0; cy < cyc; cy++) for (int p = 0; p < NPH; p++) {
            double t0 = (cy * spc + p * per) * dt, gap0 = y[0] - A * sin(w * t0) - 0.5, fsum = 0;
            for (long s = 0; s < per; s++) {
                double t = (cy * spc + p * per + s) * dt, z = A * sin(w * t), vz = A * w * cos(w * t);
                forces(z, vz); fsum += fplate;
                for (int i = 0; i < n; i++) { v[i] += f[i] * dt; y[i] += v[i] * dt; }
            }
            if (cy >= skip) printf("%d %d %.6f %.6f\n", cy, p, gap0, fsum / per);
        }
    } else if (shake) {
        double G = atof(argv[5]), w = atof(argv[6]); int cyc = atoi(argv[7]), avg = atoi(argv[8]);
        double A = G / (w * w), T = 2 * M_PI / w; long spc = (long)ceil(T / dt); dt = T / spc;
        int lo = (int)floor(0.2 * n), hi = (int)ceil(0.8 * n); if (hi > n) hi = n; if (hi <= lo) hi = lo + 1;
        static double accB[NPH], accM[NPH], cnt[NPH];
        for (int cy = 0; cy < cyc; cy++) for (long s = 0; s < spc; s++) {
            double t = (cy * spc + s) * dt, z = A * sin(w * t), vz = A * w * cos(w * t);
            forces(z, vz);
            for (int i = 0; i < n; i++) { v[i] += f[i] * dt; y[i] += v[i] * dt; }
            if (cy >= cyc - avg) {
                int p = (int)(s * NPH / spc); double zz = A * sin(w * (t + dt)), m = 0;
                for (int i = lo; i < hi; i++) m += y[i];
                accB[p] += y[0] - zz; accM[p] += m / (hi - lo) - zz; cnt[p] += 1;
            }
        }
        for (int p = 0; p < NPH; p++) printf("%d %.6f %.6f\n", p, accB[p] / cnt[p], accM[p] / cnt[p]);
    } else {
        double h = atof(argv[5]), tmax = atof(argv[6]);
        for (int i = 0; i < n; i++) { y[i] += h; v[i] = 0; }
        long every = (long)(1e-3 / dt); if (every < 1) every = 1;
        for (long s = 0; s * dt < tmax; s++) {
            forces(0, 0);
            for (int i = 0; i < n; i++) { v[i] += f[i] * dt; y[i] += v[i] * dt; }
            if (s % every == 0) { double cm = 0, cv = 0; for (int i = 0; i < n; i++) { cm += y[i]; cv += v[i]; }
                printf("%.5f %.6f %.6f %.6f\n", s * dt, cm / n, cv / n, y[0]); }
        }
    }
    return 0;
}
