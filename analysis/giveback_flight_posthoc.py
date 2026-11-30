#!/usr/bin/env python3
"""Note 59 §3 (descriptive, after scoring): what f is when give-back is booked per flight.

Reads results/giveback_flight.json (per-flight lag, drift, window length n_cyc). On the sharp-or-between vs
spread pairs: pooled f weighted by each pair's bootstrap error over flights, pair scatter vs that noise,
the split into one-cycle (n_cyc < 1.5) and two-cycle flights, and the zero-parameter flight-merging f with
note 50's cage law (per-flight lag vs lag per plate cycle).

usage: giveback_flight_posthoc.py   (writes results/giveback_flight_posthoc.json)
"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import return_map as rm
from giveback_overburden import E_n50
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def flights(d):
    return d["flights"]


def Eagg(g):
    return 1 - sum(f["drift"] for f in g) / sum(f["lag"] for f in g)


def main():
    R = {x["name"]: x for x in json.load(open(os.path.join(ROOT, "results", "giveback_flight.json")))["runs"]}
    rng = np.random.default_rng(1)
    P = []
    for k in R:
        for a, b in (("_spread_", "_sharp_"), ("_soft_", "_stiff_")):
            s = k.replace(a, b)
            if a in k and s in R and R[s]["landing"] in ("sharp", "between") and R[k]["landing"] in ("spread", "between"):
                P.append((R[s], R[k]))
    rows = []
    for sh, sp in P:
        gs, gp = flights(sh), flights(sp)
        f = Eagg(gp) / Eagg(gs)
        bs = []
        for _ in range(2000):
            a = [gs[i] for i in rng.integers(0, len(gs), len(gs))]; b = [gp[i] for i in rng.integers(0, len(gp), len(gp))]
            v = Eagg(b) / Eagg(a)
            if v > 0: bs.append(math.log(v))
        g1 = [x for x in gp if x["n_cyc"] < 1.5]; g2 = [x for x in gp if x["n_cyc"] >= 1.5]
        L = np.array([-x["lag"] for x in gp]); n = np.array([x["n_cyc"] for x in gp])
        w2 = float(L[n >= 1.5].sum() / L.sum())
        def fmerge(d, g):
            m = load_meta(os.path.join(ROOT, "runs", d["name"])); H = d["H"]; e = lambda l: E_n50(H / 2, H, l, m["muw"], m.get("mu", 0.5))
            LL = np.array([-x["lag"] for x in g]); nn = np.array([x["n_cyc"] for x in g])
            return float((LL * np.array([e(l) for l in LL])).sum() / LL.sum() / e(LL.sum() / nn.sum()))
        rows.append(dict(sharp=sh["name"], spread=sp["name"], dim=sp["dim"], G=sp["G"], f=f, sd_log_boot=float(np.std(bs)),
                         E_sharp=Eagg(gs), w2=w2, E1=Eagg(g1) if g1 else None, E2=Eagg(g2) if len(g2) >= 3 else None,
                         f_merge=fmerge(sp, gp) / fmerge(sh, gs)))
    y = np.array([math.log(r["f"]) for r in rows]); s = np.array([r["sd_log_boot"] for r in rows]); w = 1 / s ** 2
    mu = float((w * y).sum() / w.sum()); se = 1 / math.sqrt(w.sum())
    S = dict(n=len(rows), f_pooled=math.exp(mu), ci95=[math.exp(mu - 1.96 * se), math.exp(mu + 1.96 * se)],
             f_geo=math.exp(y.mean()), sd_log_f=float(y.std()), median_sd_log_boot=float(np.median(s)),
             chi2=float(((y - mu) ** 2 * w).sum()), dof=len(rows) - 1)
    for dim in (2, 3):
        i = [j for j, r in enumerate(rows) if r["dim"] == dim]
        S["f_pooled_%dD" % dim] = math.exp(float((w[i] * y[i]).sum() / w[i].sum()))
    S["rho_logf_Esharp"] = rm.spearman([r["E_sharp"] for r in rows], list(y))
    S["rho_logf_w2"] = rm.spearman([r["w2"] for r in rows], list(y))
    D = [r for r in rows if r["E2"] is not None]
    S["E2_over_E1_geo"] = math.exp(float(np.mean([math.log(r["E2"] / r["E1"]) for r in D])))
    S["E1_over_Esharp_geo"] = math.exp(float(np.mean([math.log(r["E1"] / r["E_sharp"]) for r in D])))
    S["w2_range"] = [min(r["w2"] for r in D), max(r["w2"] for r in D)]
    rms = lambda fs: math.exp(float(np.sqrt(np.mean([math.log(a / r["f"]) ** 2 for a, r in zip(fs, rows)]))))
    S["f_merge_range"] = [min(r["f_merge"] for r in rows), max(r["f_merge"] for r in rows)]
    S["rms_merge"] = rms([r["f_merge"] for r in rows]); S["rms_075"] = rms([0.75] * len(rows))
    print(json.dumps(S, indent=1))
    json.dump(dict(summary=S, pairs=rows), open(os.path.join(ROOT, "results", "giveback_flight_posthoc.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
