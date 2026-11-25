#!/usr/bin/env python3
"""Seed-to-seed scatter of the drift and of the give-back share in 2D (note 30).

Seven 2D settings, each run with its original seed and with seeds 101 and 102 (runs/seeds2d, pstrobe_every=5):
the four runs whose give-back share is furthest above law v8 (note 29) and three that law v8 fits.
For each: tracked drift, grain lag and E against law v8, then the pooled seed scatter.
usage: seed_scatter.py   (writes results/seed_scatter.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flight_lag import lag_v8, giveback_v8
import lagrangian

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ORIG = {"blind5_b5_3": "lagr_k5/blind5_b5_3", "b6_1": "blind6/b6_1", "stiff_k_3e6": "lagr_k5/stiff_k_3e6",
        "depth_w3_g_N400": "lagr_k5/depth_w3_g_N400", "sweep_s_ref": "lagr2d/sweep_s_ref",
        "depth_h_N750": "lagr2d/depth_h_N750", "sweep_s_G2.5": "lagr2d/sweep_s_G2.5"}


def main():
    out = []; dres = []; eres = []; rel = []
    for k, o in ORIG.items():
        rs = [lagrangian.one(os.path.join(ROOT, "runs", p)) for p in (o, "seeds2d/%s_s101" % k, "seeds2d/%s_s102" % k)]
        print(k)
        for lab, r in zip(("seed %s" % ("29" if "blind6" in o else "orig"), "seed 101", "seed 102"), rs):
            El = giveback_v8(r["G"], r["om"], r["H"]); Ll = -lag_v8(r["G"], r["om"], r["muw"], r["H"])
            print("  %-9s drift %+.3f ± %.3f | lag grains %+.3f, law %+.3f | E grains %.2f, law %.2f, gap %+.2f" % (
                lab, r["drift_tracked"], r["drift_tracked_err"], r["lag_L"], Ll, r["E_L"], El, r["E_L"] - El))
            out.append(dict(setting=k, run=r["name"], drift=r["drift_tracked"], err=r["drift_tracked_err"], lag_L=r["lag_L"],
                            lag_law=Ll, E_L=r["E_L"], E_law=El))
        l = np.log([abs(r["drift_tracked"]) for r in rs]); e = np.array([r["E_L"] for r in rs])
        dres += list(l - l.mean()); eres += list(e - e.mean())
        rel.append(np.std(l, ddof=1) / np.mean([r["drift_tracked_err"] / abs(r["drift_tracked"]) for r in rs]))
        print("  seed scatter: drift ×%.2f, E %.3f" % (np.exp(np.std(l, ddof=1)), np.std(e, ddof=1)))
    n = len(ORIG)
    print("pooled over %d settings: drift rms ×%.3f, E sd %.3f; the seed scatter is %.1f× the quoted error (median)" % (
        n, np.exp(np.sqrt(np.sum(np.square(dres)) / (2 * n))), np.sqrt(np.sum(np.square(eres)) / (2 * n)), np.median(rel)))
    json.dump(out, open(os.path.join(ROOT, "results/seed_scatter.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
