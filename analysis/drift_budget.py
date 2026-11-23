#!/usr/bin/env python3
"""Cut-free split of the wall drift into the lag built in flight and the share the landing gives back (note 11).

For each run: rel(φ) = V_wall-layer − V_centre (mid band 20–80% of the bed height), D(φ) its running
integral over two cycles. lag L = the largest drop of D within one cycle (whatever the start),
drift = D over one cycle, give-back E = (drift − L)/(−L). No flight/landing cut is needed.
Also: rest = share of the cycle in which the floor carries more than half the weight, P = peak floor force / weight.
usage: drift_budget.py            (all 37 runs with wall friction; writes results/drift_budget.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL, shear_band as SB
from lib import load_meta


def budget(r):
    x = WL.measured_inputs(r); m = load_meta(r); ph = WL.load_phase(r, m); h = x["H"]
    hs = slice(int(.2 * h), int(.8 * h))
    with np.errstate(invalid="ignore", divide="ignore"):
        VW = np.nansum(ph["VW"][:, hs], 1) / np.nansum(ph["NW"][:, hs], 1)
    rel = np.nan_to_num(VW - x["VC"]); dt = x["T"] / 48
    D = np.r_[0, np.cumsum(np.r_[rel, rel]) * dt]
    L = min(D[j] - D[i] for i in range(48) for j in range(i, i + 49))
    drift = D[48]
    floor = ph["floor"][:, 0] / ph["cnt"][:, 0] / np.sum(m["radii"] ** 2 * 4)
    return dict(name=x["name"], G=x["G"], om=x["om"], muw=x["muw"], H=h, drift=drift, lag=L,
                E=(drift - L) / -L, rest=float(np.mean(floor > 0.5)), P=float(floor.max()))


def main():
    rows = [budget(r) for r in SB.runs()]
    print("run        Γ    ω    μw    H     drift   lag     give-back E | rest  peak floor")
    for d in rows:
        print("%-9s %4.1f %4.1f %4.2f %5.1f  %+.3f  %+.3f  %.2f        | %.2f  %4.1f" % tuple(
            d[k] for k in ("name", "G", "om", "muw", "H", "drift", "lag", "E", "rest", "P")))
    ok = [d for d in rows if abs(d["lag"]) > 0.05]
    E = np.array([d["E"] for d in ok])
    for k in ("rest", "P", "H", "G"):
        print("corr(E, %s) = %+.2f" % (k, np.corrcoef([d[k] for d in ok], E)[0, 1]))
    json.dump(rows, open(os.path.join(WL.ROOT, "results/drift_budget.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
