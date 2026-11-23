#!/usr/bin/env python3
"""3D spheres (sim/dem3d.c, runs/d3) against the 2D disks at the same settings (note 16).

For each 3D run: wall drift from tracked wall grains (lib.wall_drift), the lag / give-back split
(drift_budget.budget), the floor-anchored give-back by height (giveback_height.bands), law v2, and the
same numbers for the 2D run with the same Γ, ω, μw and depth.
usage: compare3d.py   (writes results/compare3d.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
from lib import load_meta, wall_drift
from drift_budget import budget
from giveback_height import bands

ROOT = WL.ROOT
TWIN = {"d_ref": "sweep/s_ref", "d_mw0": "stress/q_mw0", "d_mw1.0": "sweep/s_mw1.0", "d_mw0.15": "mw/m_0.15", "d_G1.5": "sweep/s_G1.5",
        "d_G2": "sweep/s_G2", "d_G4": "sweep/s_G4", "d_N1600": "sweep/s_N300", "d_N6400": "sweep/s_N1200",
        "d_w4": "sweep/s_w4", "d_seed2": "sweep/s_ref", "d_Ly10": "sweep/s_ref", "d_mu0.2": "sweep/s_mu0.2"}


def find(rel):
    for p in (os.path.join(ROOT, "runs", rel), *glob.glob(os.path.join(ROOT, "runs", "*", os.path.basename(rel)))):
        if os.path.exists(p + ".phase"): return p
    return None


def row(r):
    m = load_meta(r); u, du = wall_drift(r); b = budget(r); x = WL.measured_inputs(r)
    _, bs = bands(r)
    return dict(name=os.path.basename(r), dim=int(m.get("dim", 2)), G=m["Gamma"], om=m["omega"], muw=m["muw"],
                H=b["H"], drift=u, err=du, lag=b["lag"], E=b["E"], rest=b["rest"], law=float(WL.law_v2(x)),
                Ebands=[(q["z"], q["E"]) for q in bs])


def main():
    out = []
    runs = sorted(p[:-6] for p in glob.glob(os.path.join(ROOT, "runs/d3/*.phase")))
    print("run       Γ   μw   H    | 3D drift          lag    E    rest  law v2 | 2D twin  drift   lag    E   | 3D/2D")
    for r in runs:
        a = row(r); tw = find(TWIN.get(a["name"], "")) if a["name"] in TWIN else None
        b = row(tw) if tw else None
        out.append(dict(d3=a, d2=b))
        print("%-9s %.1f %4.2f %4.0f | %+.3f ± %.3f  %+.3f %5.2f %.2f  %+.3f | %-8s %s" % (
            a["name"], a["G"], a["muw"], a["H"], a["drift"], a["err"], a["lag"], a["E"], a["rest"], a["law"],
            b["name"] if b else "-",
            "%+.3f %+.3f %5.2f | ×%.2f" % (b["drift"], b["lag"], b["E"], a["drift"] / b["drift"]) if b else ""))
        print("          E by height 3D: " + " ".join("%2.0f:%s" % (z, "%.2f" % e if e is not None else " - ") for z, e in a["Ebands"]))
        if b: print("          E by height 2D: " + " ".join("%2.0f:%s" % (z, "%.2f" % e if e is not None else " - ") for z, e in b["Ebands"]))
    json.dump(out, open(os.path.join(ROOT, "results/compare3d.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
