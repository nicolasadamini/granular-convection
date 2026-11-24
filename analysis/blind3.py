#!/usr/bin/env python3
"""Blind test of law v6 in 3D (note 23): compare results/blind3_predictions.json, committed before the runs,
with the drift measured in runs/blind3. Also gives the landing type (depth.floor_contact), the law at the
measured depth, and the split into lag and give-back.
usage: blind3.py   (writes results/blind3_check.json)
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
    pred = json.load(open(os.path.join(ROOT, "results/blind3_predictions.json")))["runs"]
    out = []
    print("run   geom     Γ   ω    μw   H est/meas | landing pred / meas (from, peak) | v6 pred   measured            ratio | v6 at H  ratio | v5 ratio | lag meas / law  E    | v6 with measured lag")
    for p in pred:
        r = os.path.join(ROOT, "runs/blind3", p["name"])
        if not os.path.exists(r + ".phase"):
            print("%-5s not run yet" % p["name"]); continue
        u, du = wall_drift(r); b = budget(r); f = floor_contact(r); reg = regime(f)
        G, om, mw = p["Gamma"], p["omega"], p["muw"]
        at_h = law_v6(G, om, mw, b["H"], 5e5, 3)
        L = kappa(mw) * gap_ratio(G) * G / om ** 2
        # the law's landing rule applied to the measured lag
        ml = -b["lag"]; Hs = 0.10 * math.sqrt(5e5) / om
        if b["H"] < Hs:
            g_ = k_cap(G) / b["H"]; with_lag = -(ml - g_ * (1 - math.exp(-ml / g_)))
        else:
            from giveback_height import e_mid
            with_lag = -ml * (1 - e_mid(b["H"], 10.0))
        out.append(dict(p, H=b["H"], drift=u, err=du, ratio=p["law_v6"] / u, v6_at_H=at_h, v5_ratio=p["law_v5"] / u,
                        lag=b["lag"], lag_law=-L, E=b["E"], regime=reg, **f, with_measured_lag=with_lag))
        print("%-5s %-8s %.1f %.1f %.2f  %3.0f / %3.0f   | %-6s / %-7s (%2d, %4.1f)    | %+.4f  %+.4f ± %.4f  ×%.2f | %+.4f ×%.2f | ×%.2f   | %+.3f / %+.3f  %.2f | ×%.2f" % (
            p["name"], p["geometry"], G, om, mw, p["H_est"], b["H"], p["landing"], reg, f["floor_on"], f["floor_peak"],
            p["law_v6"], u, du, p["law_v6"] / u, at_h, at_h / u, p["law_v5"] / u, b["lag"], -L, b["E"], with_lag / u))
    if out:
        print("law v6 / measured: median ×%.2f, rms ×%.2f over %d runs" % (*gm([q["ratio"] for q in out]), len(out)))
        print("law v5 / measured: median ×%.2f, rms ×%.2f" % gm([q["v5_ratio"] for q in out]))
        print("lag measured / law v4: median ×%.2f, rms ×%.2f" % gm([q["lag"] / q["lag_law"] for q in out]))
        print("landing rule with the measured lag: median ×%.2f, rms ×%.2f" % gm([q["with_measured_lag"] / q["drift"] for q in out]))
    json.dump(out, open(os.path.join(ROOT, "results/blind3_check.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
