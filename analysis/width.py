#!/usr/bin/env python3
"""Landing give-back against the container size (note 18).

2D runs at Γ = 3, ω = 2, μw = 0.5 with box widths W = 6–40 and depths H ≈ 15, 29, 58 (runs/width plus
the matching runs of runs/sweep and runs/stress). For each: wall drift, the lag / give-back split on
the mid band (drift_budget), the give-back by height and its decay length ℓ (giveback_height), and
the two-length rule of note 15.
usage: width.py   (writes results/width.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
from lib import load_meta, wall_drift
from drift_budget import budget
from giveback_height import bands, e_mid

ROOT = WL.ROOT
OLD = ["sweep/s_ref", "stress/q_ref", "sweep/s_N300", "stress/q_N300", "sweep/s_N1200", "stress/q_N1200",
       "stress/q_W10", "stress/q_W40"]


def fit(bs):
    q = [(b["z"], b["E"]) for b in bs if b["E"] is not None and 0.03 < b["E"] < 1.2]
    if len(q) < 3: return None
    p = np.polyfit([a for a, _ in q], np.log([e for _, e in q]), 1)
    return -1 / p[0] if p[0] < 0 else None


def row(r):
    m = load_meta(r); u, du = wall_drift(r); b = budget(r); _, bs = bands(r)
    rule = b["lag"] * (1 - e_mid(b["H"], 23.0 if b["rest"] < 0.36 else 10.0))
    return dict(name=os.path.basename(r), W=m["W"], H=b["H"], drift=u, err=du, bdrift=b["drift"], lag=b["lag"],
                E=b["E"], rest=b["rest"], ell=fit(bs), rule=rule, Ebands=[(q["z"], q["E"]) for q in bs])


def main():
    runs = sorted(p[:-6] for p in glob.glob(os.path.join(ROOT, "runs/width/*.phase")))
    runs += [os.path.join(ROOT, "runs", o) for o in OLD if os.path.exists(os.path.join(ROOT, "runs", o + ".phase"))]
    rows = sorted((row(r) for r in runs), key=lambda q: (round(q["H"] / 15), q["W"]))
    print("run         W    H   W/H  | drift            lag     E    rest  ℓ    | rule/meas | E by height")
    for q in rows:
        print("%-11s %3.0f %4.0f %5.2f | %+.3f ± %.3f  %+.3f %5.2f %.2f %4s | ×%.2f     | %s" % (
            q["name"], q["W"], q["H"], q["W"] / q["H"], q["drift"], q["err"], q["lag"], q["E"], q["rest"],
            "%.0f" % q["ell"] if q["ell"] else "-", q["rule"] / q["bdrift"] if q["bdrift"] else float("nan"),
            " ".join("%2.0f:%s" % (z, "%.2f" % e if e is not None else " - ") for z, e in q["Ebands"])))
    json.dump(rows, open(os.path.join(ROOT, "results/width.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
