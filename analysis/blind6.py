#!/usr/bin/env python3
"""Blind test of law v8 (note 28): results/blind6_predictions.json, committed before the runs, against the drift
measured in runs/blind6 (2D and 3D). Also the law at the measured depth, the landing type, and the lag and give-back
measured on the grains (.pstrobe, K = 3) against law v8's two halves.
usage: blind6.py   (writes results/blind6_check.json)
"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import wall_drift
from drift_budget import budget
from depth import floor_contact
from landmap import regime
from flight_lag import law_v8, lag_v8, giveback_v8
import lagrangian

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def gm(x):
    l = np.log(np.abs(np.array(x))); return np.exp(np.median(l)), np.exp(np.sqrt(np.mean(l ** 2)))


def main():
    P = json.load(open(os.path.join(ROOT, "results/blind6_predictions.json")))["runs"]
    out = []
    print("run   dim Γ   ω   μw   H est/meas  X     landing law/meas | law v8   measured           ratio | v8 at H | v6 ratio"
          " | grain lag meas/law   E meas/law")
    for p in P:
        r = os.path.join(ROOT, "runs/blind6", p["name"])
        if not os.path.exists(r + ".phase"):
            print("%s not run yet" % p["name"]); continue
        u, du = wall_drift(r); b = budget(r); f = floor_contact(r); reg = regime(f)
        G, om, mw, kn, d = p["Gamma"], p["omega"], p["muw"], p["kn"], p["dim"]
        at_h = law_v8(G, om, mw, b["H"], kn, d, None, 0.75)
        lg = lagrangian.one(r)
        q = dict(p, H=b["H"], drift=u, err=du, ratio=p["law_v8"] / u, v8_at_H=at_h, v6_ratio=p["law_v6"] / u, regime=reg,
                 floor_on=f["floor_on"], floor_peak=f["floor_peak"], lag_L=lg["lag_L"], E_L=lg["E_L"], drift_L=lg["drift_L"],
                 lag_law=-lag_v8(G, om, mw, b["H"]), E_law=giveback_v8(G, om, b["H"]))
        out.append(q)
        print("%-5s %d  %.1f %.1f %.2f  %4.0f / %4.0f  %.3f  %-6s/%-7s | %+.4f  %+.4f ± %.4f  ×%.2f | ×%.2f   | ×%.2f   | %+.3f / %+.3f   %.2f / %.2f" % (
            p["name"], d, G, om, mw, p["H_est"], b["H"], p["X"], p["landing"], reg, p["law_v8"], u, du, q["ratio"], at_h / u,
            q["v6_ratio"], lg["lag_L"], q["lag_law"], lg["E_L"], q["E_law"]))
    if out:
        print("law v8 as committed: median ×%.2f, rms ×%.2f over %d runs" % (*gm([q["ratio"] for q in out]), len(out)))
        print("law v8 at the measured depth: median ×%.2f, rms ×%.2f" % gm([q["v8_at_H"] / q["drift"] for q in out]))
        print("law v6 (for comparison): median ×%.2f, rms ×%.2f" % gm([q["v6_ratio"] for q in out]))
        print("grain lag / law v8 lag: median ×%.2f, rms ×%.2f" % gm([q["lag_L"] / q["lag_law"] for q in out]))
    json.dump(out, open(os.path.join(ROOT, "results/blind6_check.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
