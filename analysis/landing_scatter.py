#!/usr/bin/env python3
"""Note 55: what makes the landing scatter above X*. Scores results/note55_predictions.json.

Fresh 2D runs (runs/n55, runs/n55b) at omega lowered so an inelastic ball rises about 3 d at every Gamma
(1.6-3.0), measured cycle by cycle with note 54's pre-registered return-map pass (analysis/return_map.one).
- A1/A2: landing class (floor-load rise) against note 47's X0/(Gamma-1) and note 51's Floquet X*, at the
  measured X;
- M1: spread <=> cycle-to-cycle landing scatter SD(ell) > 20 deg;
- M2: SD(ell) = |s_b ball| x SD(phi_T) within [0.75, 1.5];
- M3: takeoff jitter SD(phi_T) set by phi_w = 2X/0.629 alone (pooled with note 54's V1 runs).

usage: landing_scatter.py      (writes results/landing_scatter.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import return_map as rm
import xstar_floquet_and_p2 as xf

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    rows = []
    for d in ("n55", "n55b"):
        for p in sorted(glob.glob(os.path.join(ROOT, "runs", d, "*.pstrobe"))):
            r = rm.one(p[:-8])
            r["pred47"] = "spread" if r["X"] > xf.xstar_note47(r["G"]) else "sharp"
            r["predF"] = "spread" if r["X"] > xf.xstar_floquet(r["G"]) else "sharp"
            r["phi_w"] = 2 * r["X"] / 0.629
            rows.append(r)
            print("%-22s G%.1f X %.3f (47 %.3f, F %.3f) rise %2d %-7s n%2d  SD(phiT) %s  SD(ell) %s  ratio %s" % (
                r["name"], r["G"], r["X"], xf.xstar_note47(r["G"]), xf.xstar_floquet(r["G"]), r["rise"], r["landing"],
                r["chains"], *("%5.1f" % r[k] if r.get(k) is not None else "  -  " for k in ("phiT_sd", "ell_sd")),
                "%.2f" % (r["ell_sd"] / (abs(r["s_b_ball"]) * r["phiT_sd"])) if r.get("s_b_ball") else "-"), flush=True)
    cl = [r for r in rows if r["landing"] != "between"]
    S = {}
    # A1
    disc = [r for r in cl if r["pred47"] != r["predF"]]
    a1 = {}
    for G in sorted(set(r["G"] for r in disc)):
        g = [r for r in disc if r["G"] == G]
        a1[str(G)] = dict(n=len(g), note47_right=sum(r["landing"] == r["pred47"] for r in g),
                          floquet_right=sum(r["landing"] == r["predF"] for r in g),
                          runs=[(r["name"], round(r["X"], 3), r["landing"]) for r in g])
    g16 = a1.get("1.6"); g30 = a1.get("3.0")
    S["A1"] = dict(by_gamma=a1, pass_=bool(g16 and g16["floquet_right"] > g16["n"] / 2 and g30 and g30["note47_right"] > g30["n"] / 2))
    # A2
    better = lambda r: r["predF"] if r["G"] <= 2.0 else r["pred47"]
    hit = sum(r["landing"] == better(r) for r in cl)
    S["A2"] = dict(n=len(cl), hits=hit, frac=hit / len(cl) if cl else None, mark="10/14 = 0.714",
                   pass_=bool(cl and hit / len(cl) >= 10 / 14),
                   note47_hits=sum(r["landing"] == r["pred47"] for r in cl), floquet_hits=sum(r["landing"] == r["predF"] for r in cl))
    # M1, M2
    ok = [r for r in rows if r.get("ell_sd") is not None]
    okc = [r for r in ok if r["landing"] != "between"]
    m1 = [(r["landing"] == "spread") == (r["ell_sd"] > 20) for r in okc]
    S["M1"] = dict(n=len(okc), frac=float(np.mean(m1)) if m1 else None, pass_=bool(m1 and np.mean(m1) >= 0.85))
    rat = [r["ell_sd"] / (abs(r["s_b_ball"]) * r["phiT_sd"]) for r in ok if r.get("s_b_ball")]
    S["M2"] = dict(n=len(rat), median=float(np.median(rat)) if rat else None,
                   frac_in=float(np.mean([0.75 <= x <= 1.5 for x in rat])) if rat else None,
                   pass_=bool(rat and np.mean([0.75 <= x <= 1.5 for x in rat]) >= 0.75))
    # M3 (phi_w = 2X/0.629 as written, for every run)
    v1 = [r for r in json.load(open(os.path.join(ROOT, "results", "return_map_v1.json")))["runs"] if r.get("phiT_sd") is not None]
    pool = [(2 * r["X"] / 0.629, r["phiT_sd"], r["G"]) for r in ok + v1]
    pw, sd, G = map(np.array, zip(*pool))
    rho = rm.spearman(sd, pw); c = np.polyfit(pw, np.log(sd), 1); res = np.log(sd) - np.polyval(c, pw)
    rG = rm.spearman(res, G)
    S["M3"] = dict(n=len(pool), n_new=len(ok), rho_sd_phiw=rho, fit=list(map(float, c)), rho_res_gamma=rG,
                   pass_=bool(rho >= 0.6 and abs(rG) < 0.3))
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, runs=rows), open(os.path.join(ROOT, "results", "landing_scatter.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
