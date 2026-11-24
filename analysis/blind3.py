#!/usr/bin/env python3
"""Blind tests of law v6 in 3D (notes 23 and 25): compare results/<set>_predictions.json, committed before the
runs, with the drift measured in runs/<set> (set = blind3 or blind4 in 3D, blind5 in 2D with kn per run). Also gives the landing type (depth.floor_contact), the law at the
measured depth, and the split into lag and give-back.
usage: blind3.py [blind3|blind4|blind5]   (writes results/<set>_check.json)
The law at the measured depth uses law_v6 as it is now (3D X* = 0.09; note 23 was scored with 0.10).
"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
from lib import wall_drift
from drift_budget import budget
from depth import floor_contact
from landmap import regime
from flight_lag import law_v6, law_v5, kappa, gap_ratio, k_cap

ROOT = WL.ROOT


def gm(x):
    lr = np.log(np.abs(x))
    return np.exp(np.median(lr)), np.exp(np.sqrt(np.mean(lr ** 2)))


def main():
    S = sys.argv[1] if len(sys.argv) > 1 else "blind3"
    pred = json.load(open(os.path.join(ROOT, "results/%s_predictions.json" % S)))["runs"]
    out = []
    print("run   geom     Γ   ω    μw   H est/meas | landing pred / meas (from, peak) | v6 pred   measured            ratio | v6 at H  ratio | v5 ratio | lag meas / law  E    | v6 with measured lag")
    for p in pred:
        r = os.path.join(ROOT, "runs", S, p["name"])
        if not os.path.exists(r + ".phase"):
            print("%-5s not run yet" % p["name"]); continue
        u, du = wall_drift(r); b = budget(r); f = floor_contact(r); reg = regime(f)
        G, om, mw = p["Gamma"], p["omega"], p["muw"]
        dim = 3 if "geometry" in p else 2; kn = p.get("kn", 5e5)          # blind5 is 2D with kn per run
        at_h = law_v6(G, om, mw, b["H"], kn, dim)
        L = kappa(mw) * gap_ratio(G) * G / om ** 2
        # the law's landing rule applied to the measured lag
        ml = -b["lag"]; Hs = (0.09 if dim == 3 else 0.12) * math.sqrt(kn) / om
        if b["H"] < Hs:
            g_ = k_cap(G) / b["H"]; with_lag = -(ml - g_ * (1 - math.exp(-ml / g_)))
        else:
            from giveback_height import e_mid
            with_lag = -ml * (1 - e_mid(b["H"], 10.0))
        out.append(dict(p, H=b["H"], drift=u, err=du, ratio=p["law_v6"] / u, v6_at_H=at_h, v5_ratio=p.get("law_v5", float("nan")) / u,
                        lag=b["lag"], lag_law=-L, E=b["E"], regime=reg, **f, with_measured_lag=with_lag))
        print("%-5s %-8s %.1f %.1f %.2f  %3.0f / %3.0f   | %-6s / %-7s (%2d, %4.1f)    | %+.4f  %+.4f ± %.4f  ×%.2f | %+.4f ×%.2f | ×%.2f   | %+.3f / %+.3f  %.2f | ×%.2f" % (
            p["name"], p.get("geometry", "2D %.0e" % kn), G, om, mw, p["H_est"], b["H"], p["landing"], reg, f["floor_on"], f["floor_peak"],
            p["law_v6"], u, du, p["law_v6"] / u, at_h, at_h / u, p.get("law_v5", float("nan")) / u, b["lag"], -L, b["E"], with_lag / u))
    if out:
        print("law v6 at measured H / measured: median ×%.2f, rms ×%.2f" % gm([q["v6_at_H"] / q["drift"] for q in out]))
        print("law v6 / measured: median ×%.2f, rms ×%.2f over %d runs" % (*gm([q["ratio"] for q in out]), len(out)))
        if "law_v5" in pred[0]: print("law v5 / measured: median ×%.2f, rms ×%.2f" % gm([q["v5_ratio"] for q in out]))
        print("lag measured / law v4: median ×%.2f, rms ×%.2f" % gm([q["lag"] / q["lag_law"] for q in out]))
        print("landing rule with the measured lag: median ×%.2f, rms ×%.2f" % gm([q["with_measured_lag"] / q["drift"] for q in out]))
    json.dump(out, open(os.path.join(ROOT, "results/%s_check.json" % S), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
