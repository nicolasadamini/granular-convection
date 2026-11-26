#!/usr/bin/env python3
"""Note 39: is the landing spread when the bed takes too long to stop? Tests results/landing_time_predictions.json.

1. Drop tests (runs/drop39, analysis/drop_test.one): t_land = time from the bottom's first contact until the
   centre of mass falls slower than 5% of its impact speed. Fit t_land = s*H/sqrt(kn) + t0 per dimension.
2. theta* = omega * t_land(2D) at X = 0.123 (middle of the 2D sharp/spread gap in results/landmap.json).
   X*_3D = the X at which the 3D fit reaches theta* at omega = 2... (t0 makes the 3D threshold depend on omega;
   it is reported at omega = 2, where most runs are, and run by run in step 3).
3. Every Gamma = 3, muw = 0.5, kn >= 5e5 run of results/landmap.json is classed by omega*t_land(H, kn, dim) vs
   theta*, and by law v8's X rule (0.12 in 2D, 0.10 in 3D). Misclassified clear (sharp/spread) runs are counted.
usage: landing_time.py   (writes results/landing_time.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from drop_test import one

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def fit(rows):
    x = np.array([r["H"] / np.sqrt(r["kn"]) for r in rows]); t = np.array([r["t_decel"] for r in rows])
    s, t0 = np.polyfit(x, t, 1)
    rms = float(np.sqrt(np.mean(((s * x + t0) / t - 1) ** 2)))
    s1 = float(np.sum(x * t) / np.sum(x * x))                       # through the origin, for reference
    return dict(s=float(s), t0=float(t0), rms_rel=rms, s_origin=s1,
                points=[dict(name=r["name"], H=r["H"], kn=r["kn"], x=float(a), t=float(b)) for r, a, b in zip(rows, x, t)])


def main():
    drops = [one(r) for r in sorted(set(f[:-8] for f in glob.glob(os.path.join(ROOT, "runs/drop39/*.pstrobe"))))]
    F = {d: fit([r for r in drops if r["dim"] == d]) for d in (2, 3)}
    for d in (2, 3):
        f = F[d]
        print("%dD: t_land = %.2f * H/sqrt(kn) %+.3f   (rms %.0f%%; through origin s = %.2f)" % (d, f["s"], f["t0"], 100 * f["rms_rel"], f["s_origin"]))
        for p in f["points"]:
            print("     %-18s H %5.1f kn %.0e  H/sqrt(kn) %.4f  t_land %.3f" % (p["name"], p["H"], p["kn"], p["x"], p["t"]))
    ratio = F[3]["s"] / F[2]["s"]
    tl = lambda d, H, kn: F[d]["s"] * H / np.sqrt(kn) + F[d]["t0"]
    om = 2.0
    theta = om * (F[2]["s"] * 0.123 / om + F[2]["t0"])            # 2D: X = H*om/sqrt(kn) = 0.123
    Xs3 = (theta / om - F[3]["t0"]) * om / F[3]["s"]
    print("P1: s_3D/s_2D = %.2f (predicted 1.2–1.8); fit rms 2D %.0f%%, 3D %.0f%% (predicted < 15%%)" % (ratio, 100 * F[2]["rms_rel"], 100 * F[3]["rms_rel"]))
    print("P2: theta* = %.3f rad = %.0f deg; X*_3D at omega = 2: %.3f (pass if in [0.084, 0.116])" % (theta, np.degrees(theta), Xs3))
    runs = [r for r in json.load(open(os.path.join(ROOT, "results/landmap.json")))["runs"] if r["kn"] >= 5e5]
    miss_t, miss_x, n = [], [], 0
    for r in runs:
        if r["regime"] not in ("sharp", "spread"): continue
        n += 1
        th = r["om"] * tl(r["dim"], r["H"], r["kn"])
        pt = "spread" if th > theta else "sharp"
        px = "spread" if r["X"] > (0.12 if r["dim"] == 2 else 0.10) else "sharp"
        if pt != r["regime"]: miss_t.append((r["name"], r["dim"], round(r["X"], 3), round(float(np.degrees(th))), r["regime"]))
        if px != r["regime"]: miss_x.append((r["name"], r["dim"], round(r["X"], 3), r["regime"]))
    print("P3: clear runs %d; misclassified by one landing-time threshold: %d; by law v8's two X thresholds: %d" % (n, len(miss_t), len(miss_x)))
    for m in miss_t: print("   time rule misses", m)
    for m in miss_x: print("   X rule misses   ", m)
    out = dict(fits={str(d): F[d] for d in F}, ratio=ratio, theta=theta, theta_deg=float(np.degrees(theta)), X3_star_omega2=Xs3,
               P1_pass=bool(1.2 <= ratio <= 1.8 and F[2]["rms_rel"] < 0.15 and F[3]["rms_rel"] < 0.15),
               P2_pass=bool(0.084 <= Xs3 <= 0.116), P3_pass=bool(len(miss_t) <= len(miss_x)),
               clear_runs=n, miss_time=miss_t, miss_X=miss_x)
    json.dump(out, open(os.path.join(ROOT, "results", "landing_time.json"), "w"), indent=1, default=float)
    print("P1 %s, P2 %s, P3 %s" % tuple("pass" if out[k] else "FAIL" for k in ("P1_pass", "P2_pass", "P3_pass")))


if __name__ == "__main__":
    main()
