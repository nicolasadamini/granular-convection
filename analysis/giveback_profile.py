#!/usr/bin/env python3
"""The give-back share by height, measured on the grains (note 34).

For each sharp-landing grain budget of results/grain_pool.json, the wall grains are split into height bands
(by their height at phase 0, in sixths of the bed). Each band gets its own Lagrangian D_L(φ), lag and give-back
share E, exactly as analysis/lagrangian.py does for the 20–80% band. The test: is E(z) = exp(−z/ℓ) with a decay
length ℓ = ℓ0/(Aω) (ℓ in d, Aω in √(gd)), the same ℓ0 for every run?

usage: giveback_profile.py   (writes results/giveback_profile.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta
from lagrangian import frames, budget_L

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NB = 6


def profile(r):
    m = load_meta(r); F = frames(r, m); W = m["W"]
    Ds = [[] for _ in range(NB)]; zs = [[] for _ in range(NB)]
    for f in F:
        x0, y0 = f[0, :, 0], f[0, :, 1]
        h = 2 * y0.mean(); dy = f[:, :, 1] - y0
        near = (x0 < 1.0) | (W - x0 < 1.0)
        for b in range(NB):
            hs = (y0 > b * h / NB) & (y0 < (b + 1) * h / NB)
            wall = hs & near
            if wall.sum() < 2:
                continue
            Ds[b].append(dy[:, wall].mean(1) - dy[:, hs].mean(1)); zs[b].append(y0[wall].mean())
    out = []
    for b in range(NB):
        if not Ds[b]:
            continue
        L, drift = budget_L(np.mean(Ds[b], 0))
        out.append(dict(band=b, z=float(np.mean(zs[b])), lag=L, drift=drift, E=(drift - L) / -L if L < 0 else None))
    return out


def main():
    pool = [p for p in json.load(open(os.path.join(ROOT, "results/grain_pool.json"))) if p["sharp"]]
    res = []
    for p in pool:
        r = os.path.join(ROOT, "runs", p["name"])
        if not os.path.exists(r + ".pstrobe"):
            print("missing", p["name"]); continue
        pr = profile(r)
        res.append(dict(name=p["name"], dim=p["dim"], muw=p["muw"], kn=p["kn"], G=p["G"], om=p["om"], A=p["A"], H=p["H"], Aom=p["A"] * p["om"], E_mid=p["E_L"], bands=pr))
        print("%-32s Aω %.2f H %4.1f | " % (p["name"], p["A"] * p["om"], p["H"]) +
              "  ".join("z%4.1f E %s" % (q["z"], "%.2f" % q["E"] if q["E"] is not None else " -- ") for q in pr))
    json.dump(res, open(os.path.join(ROOT, "results/giveback_profile.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
