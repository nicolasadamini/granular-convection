#!/usr/bin/env python3
"""Blind test of law v4p (note 18): compare results/blind_predictions.json, committed before the runs,
with the drift measured in runs/blind. Also reports the law evaluated at the measured depth.
usage: blind.py   (writes results/blind_check.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
from lib import wall_drift
from drift_budget import budget
from flight_lag import law_v4p, law_v2_safe

ROOT = WL.ROOT


def main():
    pred = json.load(open(os.path.join(ROOT, "results/blind_predictions.json")))["runs"]
    out = []
    print("run   Γ   ω    μw    H est/meas | predicted   measured            ratio | at measured H  ratio | law v2  ratio | lag    E")
    for p in pred:
        r = os.path.join(ROOT, "runs/blind", p["name"])
        if not os.path.exists(r + ".phase"):
            print("%-5s not run yet" % p["name"]); continue
        u, du = wall_drift(r); b = budget(r)
        at_h = law_v4p(p["Gamma"], p["omega"], p["muw"], b["H"]); v2 = law_v2_safe(r)
        out.append(dict(p, H=b["H"], drift=u, err=du, ratio=p["predicted_drift"] / u, law_at_H=at_h, law_v2=v2, lag=b["lag"], E=b["E"]))
        print("%-5s %.1f %.1f %.2f  %3.0f / %3.0f   | %+.4f    %+.4f ± %.4f  ×%.2f | %+.4f       ×%.2f | %+.4f ×%.2f | %+.3f %.2f" % (
            p["name"], p["Gamma"], p["omega"], p["muw"], p["H_est"], b["H"], p["predicted_drift"], u, du, p["predicted_drift"] / u,
            at_h, at_h / u, v2, v2 / u, b["lag"], b["E"]))
    if out:
        lr = np.log([abs(q["ratio"]) for q in out])
        print("predicted / measured: median ×%.2f, rms ×%.2f over %d runs" % (np.exp(np.median(lr)), np.exp(np.sqrt(np.mean(lr ** 2))), len(out)))
        lr = np.log([abs(q["law_v2"] / q["drift"]) for q in out])
        print("law v2 / measured:    median ×%.2f, rms ×%.2f" % (np.exp(np.median(lr)), np.exp(np.sqrt(np.mean(lr ** 2)))))
    json.dump(out, open(os.path.join(ROOT, "results/blind_check.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
