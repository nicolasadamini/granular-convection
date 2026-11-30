#!/usr/bin/env python3
"""Note 60 §2-3 (descriptive, after scoring): how noisy is a 60-cycle give-back, and what f follows across settings.

- Autocorrelation of the per-flight give-back residual g_k = drift_k - (1 - E) lag_k (lags 1-6 flights).
- Block bootstrap (blocks of 1, 3, 6, 10 flights) of log(E_first half / E_second half) and log(E_s11 / E_s12),
  against the observed SDs in results/giveback_slow.json.
- Mean log(E_h2 / E_h1): is there a trend (unfinished transient)?
- Setting-level f (geometric mean over seeds of note 59's pair f) against the share of lag in two-cycle flights
  w2, X/X*_47 and Gamma.

usage: giveback_slow_posthoc.py   (writes results/giveback_slow_posthoc.json)
"""
import collections, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import giveback_slow as gs
import return_map as rm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def E(fl):
    L = sum(f["lag"] for f in fl); return 1 - sum(f["drift"] for f in fl) / L


def main():
    rng = np.random.default_rng(7)
    G = json.load(open(os.path.join(ROOT, "results", "giveback_slow.json")))
    R = G["runs"]; Sc = G["scores"]
    FL = {d["name"]: gs.flights(os.path.join(ROOT, "runs", d["name"]))[1] for d in R}
    ac = []
    for fl in FL.values():
        e = E(fl); g = np.array([f["drift"] - (1 - e) * f["lag"] for f in fl]); g = g - g.mean()
        if g.std() > 0: ac.append([np.corrcoef(g[:-l], g[l:])[0, 1] for l in (1, 2, 3, 4, 6)])
    out = dict(autocorr_lags_1_2_3_4_6=np.mean(ac, 0).tolist())

    def bb(fl, B):
        n = len(fl); nb = int(math.ceil(n / B))
        for _ in range(600):
            st = rng.integers(0, n - B + 1, nb); yield [fl[j] for i in st for j in range(i, i + B)][:n]
    blocks = {}
    pairs = [(k, k[:-4] + "_s12") for k in FL if k.endswith("_s11") and k[:-4] + "_s12" in FL]
    for B in (1, 3, 6, 10):
        sh, ss = [], []
        for fl in FL.values():
            n = len(fl); v = [math.log(E(s[:n // 2]) / E(s[n // 2:])) for s in bb(fl, B) if E(s[:n // 2]) > 0 and E(s[n // 2:]) > 0]
            sh.append(np.std(v))
        for a, b in pairs:
            v = [math.log(E(x) / E(y)) for x, y in zip(bb(FL[a], B), bb(FL[b], B)) if E(x) > 0 and E(y) > 0]
            ss.append(np.std(v))
        blocks[str(B)] = dict(noise_halves=float(np.median(sh)), noise_seed_pairs=float(np.median(ss)))
    out["block_bootstrap"] = blocks
    out["observed"] = dict(sd_halves=Sc["S1"]["sd_halves"], sd_seed=Sc["S1b"]["sd_seed"])
    x = np.array([math.log(d["E_h2"] / d["E_h1"]) for d in R if d["E_h1"] > 0 and d["E_h2"] > 0])
    out["trend_halves"] = dict(n=len(x), mean=float(x.mean()), se=float(x.std() / math.sqrt(len(x))))
    for cl in ("sharp/sharp", "spread/spread"):
        out["sd_seed_" + cl.split("/")[0]] = float(np.std([q["dlogE"] for q in Sc["seed_pairs"] if q["landing"] == cl]))
    P = json.load(open(os.path.join(ROOT, "results", "giveback_flight_posthoc.json")))["pairs"]
    F = {x["name"]: x for x in json.load(open(os.path.join(ROOT, "results", "giveback_flight.json")))["runs"]}
    g = collections.defaultdict(list)
    for p in P:
        sp = F[p["spread"]]
        g[p["spread"].rsplit("_s1", 1)[0]].append((math.log(p["f"]), p["w2"], sp["X"] / rm.xstar47(sp["G"], sp["dim"]), p["G"], p["dim"]))
    rows = [dict(setting=k, f=math.exp(np.mean([v[0] for v in L])), w2=float(np.mean([v[1] for v in L])),
                 xr=float(np.mean([v[2] for v in L])), G=L[0][3], dim=L[0][4], n=len(L)) for k, L in g.items()]
    lf = [math.log(r["f"]) for r in rows]
    out["settings"] = rows
    out["rho_logf"] = {k: rm.spearman([r[k] for r in rows], lf) for k in ("w2", "xr", "G", "dim")}
    print(json.dumps({k: v for k, v in out.items() if k != "settings"}, indent=1))
    json.dump(out, open(os.path.join(ROOT, "results", "giveback_slow_posthoc.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
