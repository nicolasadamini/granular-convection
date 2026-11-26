#!/usr/bin/env python3
"""Note 40: does the sharp/spread landing threshold X* depend on Gamma? Scores results/gamma_threshold_predictions.json.

Classifier (Gamma-independent, calibrated on the Gamma = 3 runs of results/landmap.json before the runs):
rise = (bin of the floor-load peak - first bin where the floor load exceeds half its cycle mean) mod 48;
sharp if rise <= 6, spread if rise >= 11, between otherwise.
Also: lag, give-back E and drift tracked on the grains (lagrangian.one), and E_loc, the local law's band mean
(note 34, l0 = 13.5).
usage: gamma_threshold.py [SET]   (default gx40; writes results/gamma_threshold.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
import lagrangian
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def rise(r):
    m = load_meta(r); ph = WL.load_phase(r, m); cnt = ph["cnt"][:, :1]
    f = ph["floor"][:, 0] / cnt[:, 0]; f = f / f.mean()
    k0 = next(i for i in range(48) if f[i] > 0.5 and f[i - 1] <= 0.5)
    kp = int(np.argmax(f))
    return (kp - k0) % 48, k0, kp, float(f.max())


def E_loc(H, Aw, l0=13.5):
    x = H * Aw / l0
    return float(np.log((1 + 0.8 * x) / (1 + 0.2 * x)) / (0.6 * x))


def main():
    s = sys.argv[1] if len(sys.argv) > 1 else "gx40"
    out = []
    for r in sorted(f[:-6] for f in glob.glob(os.path.join(ROOT, "runs", s, "*.phase"))):
        m = load_meta(r); o = lagrangian.one(r)
        rs, k0, kp, peak = rise(r)
        reg = "sharp" if rs <= 6 else "spread" if rs >= 11 else "between"
        A = m["Gamma"] / m["omega"] ** 2; H = o["H"]
        X = H * m["omega"] / np.sqrt(m["kn"])
        el = E_loc(H, A * m["omega"])
        d = dict(name=os.path.basename(r), G=m["Gamma"], kn=m["kn"], H=H, X=float(X), rise=int(rs), floor_on=k0, peak_bin=kp,
                 peak=peak, regime=reg, lag=-o["lag_L"], E=o["E_L"], E_loc=el, drift=o["drift_tracked"])
        out.append(d)
    out.sort(key=lambda d: (-d["G"], d["kn"], d["X"]))
    print("%-18s  Γ    kn     H     X     rise  on→peak  peak   regime    lag    E   (E_loc)  drift" % "run")
    for d in out:
        print("%-18s %.1f %.0e %5.1f %.3f  %3d   %2d→%2d  ×%4.1f  %-8s %.3f  %.2f (%.2f)  %+.3f" % (
            d["name"], d["G"], d["kn"], d["H"], d["X"], d["rise"], d["floor_on"], d["peak_bin"], d["peak"], d["regime"],
            d["lag"], d["E"], d["E_loc"], d["drift"]))
    json.dump(out, open(os.path.join(ROOT, "results", "gamma_threshold.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
