#!/usr/bin/env python3
"""Note 56: omega pairs at fixed X, Gamma and H, with a 4x different ideal flight gap (1.2 d vs 4.8 d).

Scores results/note56_predictions.json on runs/n56 with note 54's return-map measure (return_map.one):
- R: geometric mean over (Gamma, x_rel, seed) of SD(phi_T) at gap 4.8 d / SD(phi_T) at gap 1.2 d;
  J1 R in [0.50, 0.78] (jitter fixed in grain units), J2 [0.80, 1.25] (no omega dependence),
  J3 [1.8, 3.5] (jitter scales with elastic compression);
- C1: spread count at gap 1.2 d >= spread count at gap 4.8 d + 2;
- M2: SD(ell) / (|s_b ball| SD(phi_T)) in [0.75, 1.5] for >= 75% of runs with >= 30 chains.

usage: omega_pairs.py      (writes results/omega_pairs.json)
"""
import glob, json, math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import return_map as rm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    rows = {}
    for p in sorted(glob.glob(os.path.join(ROOT, "runs", "n56", "*.pstrobe"))):
        r = rm.one(p[:-8])
        G, g, x, s = re.search(r"G(\d+)_g(\d+)_x(\d+)_s(\d+)", r["name"]).groups()
        r.update(gap=int(g) / 10, xr=int(x) / 100, seed=int(s))
        rows[r["name"]] = r
        print("%-28s G%.1f gap %.1f X %.3f (X/X* %.2f) rise %2d %-7s n%2d SD(phiT) %s SD(ell) %s" % (
            r["name"], r["G"], r["gap"], r["X"], r["x_rel"], r["rise"], r["landing"], r["chains"],
            *("%5.1f" % r[k] if r.get(k) is not None else "  -  " for k in ("phiT_sd", "ell_sd"))), flush=True)
    R = list(rows.values())
    pairs = []
    for a in R:
        if a["gap"] != 1.2: continue
        b = [q for q in R if q["gap"] == 4.8 and q["G"] == a["G"] and q["xr"] == a["xr"] and q["seed"] == a["seed"]]
        if b and a.get("phiT_sd") and b[0].get("phiT_sd"):
            pairs.append(dict(G=a["G"], xr=a["xr"], seed=a["seed"], small=a["name"], large=b[0]["name"],
                              sd_small=a["phiT_sd"], sd_large=b[0]["phiT_sd"], ratio=b[0]["phiT_sd"] / a["phiT_sd"],
                              class_small=a["landing"], class_large=b[0]["landing"],
                              X_small=a["X"], X_large=b[0]["X"]))
    Rg = float(np.exp(np.mean([math.log(p["ratio"]) for p in pairs]))) if pairs else None
    S = dict(n_pairs=len(pairs), R=Rg,
             R_by_gamma={str(G): float(np.exp(np.mean([math.log(p["ratio"]) for p in pairs if p["G"] == G]))) for G in sorted(set(p["G"] for p in pairs))},
             J1=bool(Rg is not None and 0.50 <= Rg <= 0.78), J2=bool(Rg is not None and 0.80 <= Rg <= 1.25),
             J3=bool(Rg is not None and 1.8 <= Rg <= 3.5))
    sp_s = sum(r["landing"] == "spread" for r in R if r["gap"] == 1.2)
    sp_l = sum(r["landing"] == "spread" for r in R if r["gap"] == 4.8)
    S["C1"] = dict(spread_gap12=sp_s, spread_gap48=sp_l, pass_=bool(sp_s >= sp_l + 2))
    ok = [r for r in R if r.get("s_b_ball") and r.get("phiT_sd")]
    rat = [r["ell_sd"] / (abs(r["s_b_ball"]) * r["phiT_sd"]) for r in ok]
    S["M2"] = dict(n=len(rat), median=float(np.median(rat)) if rat else None,
                   frac_in=float(np.mean([0.75 <= v <= 1.5 for v in rat])) if rat else None,
                   pass_=bool(rat and np.mean([0.75 <= v <= 1.5 for v in rat]) >= 0.75))
    for p in pairs:
        print("G%.1f x%.1f s%d  SD %5.1f -> %5.1f  ratio %.2f  class %s -> %s" % (
            p["G"], p["xr"], p["seed"], p["sd_small"], p["sd_large"], p["ratio"], p["class_small"], p["class_large"]))
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, pairs=pairs, runs=R), open(os.path.join(ROOT, "results", "omega_pairs.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
