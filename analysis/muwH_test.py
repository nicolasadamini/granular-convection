#!/usr/bin/env python3
"""Note 35: does the flight lag depend on μw and H only through μw·H?

Three 2D settings with μw·H ≈ 15 (μw = 1, H = 15; μw = 0.5, H = 30; μw = 0.25, H = 60), Γ = 3, ω = 2, kn = 2e6
(all sharp landings), two seeds each, pstrobe_every = 5 (runs/muwH). The Coulomb-block model of note 34 §5 says the
three lags are equal; law v8 says they differ ×2.0 (results/muwH_predictions.json, committed before the runs).
Grain budgets as in analysis/lagrangian.py; give-back profile as in analysis/giveback_profile.py.
usage: muwH_test.py   (writes results/muwH_test.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian
from giveback_profile import profile
import flight_lag as FL

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    pred = json.load(open(os.path.join(ROOT, "results/muwH_predictions.json")))["runs"]
    out = []
    print("run                        μw    H    | lag (grains)   law v8 lag | E mid   v8 E   local E | drift tracked     law v8")
    for r in sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs/muwH/*.pstrobe"))):
        o = lagrangian.one(r); key = os.path.basename(r).rsplit("_s", 1)[0]
        G, om, H, mw = o["G"], o["om"], o["H"], o["muw"]
        lag8 = FL.lag_v8(G, om, mw, H); E8 = FL.giveback_v8(G, om, H)
        x = H * G / om / 13.5; Eloc = np.log((1 + 0.8 * x) / (1 + 0.2 * x)) / (0.6 * x)
        d8 = FL.law_v8(G, om, mw, H, o["kn"], 2, None, 0.75)
        o.update(key=key, lag_v8=lag8, E_v8=E8, E_local=Eloc, drift_v8=d8, bands=profile(r)); o.pop("D_L")
        out.append(o)
        print("%-26s %.2f %5.1f | %.3f ± %.3f   %.3f      | %.2f    %.2f   %.2f    | %+.3f ± %.3f   %+.3f" % (
            os.path.basename(r), mw, H, -o["lag_L"], o["lag_L_sd"], lag8, o["E_L"], E8, Eloc, o["drift_tracked"], o["drift_tracked_err"], d8))
    keys = sorted({o["key"] for o in out}, key=lambda k: -[q["muw"] for q in out if q["key"] == k][0])
    lags = {k: np.mean([-o["lag_L"] for o in out if o["key"] == k]) for k in keys}
    print("\nmean lag per setting: " + ", ".join("%s %.3f" % (k, lags[k]) for k in keys))
    print("largest / smallest: %.2f   (block model: < 1.3; law v8: %.2f)" % (
        max(lags.values()) / min(lags.values()), max(p["lag_v8"] for p in pred.values()) / min(p["lag_v8"] for p in pred.values())))
    print("\ngive-back by height band, z·Aω vs E (local law 1/(1 + z·Aω/13.5)):")
    for o in out:
        print("  %-26s " % o["name"].split("/")[-1] + "  ".join("%.0f:%.2f/%.2f" % (q["z"] * o["A"] * o["om"], q["E"], 1 / (1 + q["z"] * o["A"] * o["om"] / 13.5))
                                                      for q in o["bands"][:5] if q["E"] is not None))
    json.dump(out, open(os.path.join(ROOT, "results/muwH_test.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
