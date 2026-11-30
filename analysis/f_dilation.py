#!/usr/bin/env python3
"""Note 62: the spread give-back factor f against the spread bed's dilation over its sharp partner.

dil = h_spread / h_sharp - 1, with h = twice the mean grain height at the on-plate midpoint of each flight window
(note 59's booking, giveback_slow.flights), averaged over the run. Pairs share settings and seed; only kn differs.
f_obs = E(spread) / E(sharp), run totals per flight (as notes 59-61).

usage:
  f_dilation.py fit     in-sample: the 8 sets of notes 58-61 -> results/f_dilation_fit.json (descriptive)
  f_dilation.py score   blind: runs/n62, runs/n62_3d, runs/n62m -> results/f_dilation_blind.json
                        (laws frozen in results/note62_predictions.json)
"""
import glob, itertools, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import giveback_slow as gs
import return_map as rm
from gamma_threshold import rise as gt_rise

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIT_SETS = ("xstar51", "xstar51_3d", "spread52", "spread52_3d", "n58", "n58_3d", "n61", "n61_3d")
BLIND_SETS = ("n62", "n62_3d", "n62m")
# frozen in results/note62_predictions.json (fitted by `fit` on FIT_SETS)
B_DIL = 20.44
DIL_COEF = (0.1296, -0.1764, -0.2408, 0.1907)   # dil = c0 + c1 ln A + c2 ln Gamma + c3 ln(gap/d)


def f_of_dil(dil):
    return math.exp(-B_DIL * dil)


def dil_pred(A, G, gap):
    c0, c1, c2, c3 = DIL_COEF
    return c0 + c1 * math.log(A) + c2 * math.log(G) + c3 * math.log(gap)


def one(r):
    m, fl = gs.flights(r)
    dim = int(m.get("dim", 2)); G = m["Gamma"]; A = G / m["omega"] ** 2
    h = float(np.mean([f["h"] for f in fl]))
    rs = gt_rise(r)[0]
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=dim, G=G, A=A, omega=m["omega"], kn=m["kn"],
                mu=m.get("mu"), muw=m.get("muw"), e=m.get("e"), h=h, gap=rm.ideal_gap_max(G, A),
                xr=float(h * m["omega"] / math.sqrt(m["kn"]) / rm.xstar47(G, dim)), rise=int(rs),
                landing=rm.landing_class(rs), n_flights=len(fl), E=gs.E_of(fl))


def load(sets):
    runs = sorted(p[:-8] for d in sets for p in glob.glob(os.path.join(ROOT, "runs", d, "*.pstrobe")))
    R = {}
    for r in runs:
        d = one(r); R[d["name"]] = d
        print("%-36s %dD G%.1f A %.2f gap %.2f X/X* %.2f rise %2d %-7s h %.2f E %.3f" % (
            d["name"], d["dim"], d["G"], d["A"], d["gap"], d["xr"], d["rise"], d["landing"], d["h"], d["E"]), flush=True)
    return R


def pairs(R):
    P = []
    for k, sp in R.items():
        for a, b in (("_spread_", "_sharp_"), ("_soft_", "_stiff_")):
            sh = R.get(k.replace(a, b)) if a in k else None
            if not sh: continue
            valid = sh["landing"] in ("sharp", "between") and sp["landing"] in ("spread", "between") and sh["E"] > 0 and sp["E"] > 0
            dil = sp["h"] / sh["h"] - 1
            P.append(dict(spread=k, sharp=sh["name"], setting=k.rsplit("_s", 1)[0], dim=sp["dim"], G=sp["G"], A=sp["A"], gap=sp["gap"],
                          mu=sp["mu"], muw=sp["muw"], e=sp["e"], valid=bool(valid), dil=dil, dil_pred=dil_pred(sp["A"], sp["G"], sp["gap"]),
                          f_obs=sp["E"] / sh["E"] if sh["E"] > 0 and sp["E"] > 0 else None, f_dil=f_of_dil(dil),
                          f_set=f_of_dil(dil_pred(sp["A"], sp["G"], sp["gap"]))))
    return P


def rms_log(V, key):
    return float(np.sqrt(np.mean([math.log((p[key] if isinstance(key, str) else key) / p["f_obs"]) ** 2 for p in V])))


def fit():
    R = load(FIT_SETS); P = pairs(R)
    V = [p for p in P if p["valid"]]
    y = np.array([math.log(p["f_obs"]) for p in V]); d = np.array([p["dil"] for p in V])
    b = -float(np.sum(d * y) / np.sum(d * d))
    out = dict(n_pairs=len(P), n_valid=len(V), b_dil=b, rms_fdil=float(np.sqrt(np.mean((y + b * d) ** 2))),
               rms_075=rms_log(V, 0.75), rho_dil_logf=rm.spearman(d, y), f_geo=float(math.exp(y.mean())))
    # dil(settings): all subsets of up to 3 candidates, leave-one-setting-out CV
    cand = dict(lA=lambda p: math.log(p["A"]), lG=lambda p: math.log(p["G"]), lgap=lambda p: math.log(p["gap"]),
                d3=lambda p: float(p["dim"] == 3), lxr=lambda p: math.log(R[p["spread"]]["xr"]),
                lh=lambda p: math.log(R[p["sharp"]]["h"]), lv=lambda p: math.log(p["A"] * R[p["spread"]]["omega"]))
    sets = sorted(set(p["setting"] for p in V)); models = []
    for n in (1, 2, 3):
        for c in itertools.combinations(cand, n):
            X = np.column_stack([np.ones(len(V))] + [[cand[v](p) for p in V] for v in c])
            coef = np.linalg.lstsq(X, d, rcond=None)[0]; err = []
            for s in sets:
                tr = [i for i, p in enumerate(V) if p["setting"] != s]; te = [i for i, p in enumerate(V) if p["setting"] == s]
                err += list(d[te] - X[te] @ np.linalg.lstsq(X[tr], d[tr], rcond=None)[0])
            models.append(dict(vars=list(c), coef=[float(x) for x in coef], cv_rms=float(np.sqrt(np.mean(np.square(err)))),
                               r2=float(1 - np.sum((d - X @ coef) ** 2) / np.sum((d - d.mean()) ** 2))))
    models.sort(key=lambda m: m["cv_rms"])
    out.update(dil_sd=float(d.std()), dil_models_top=models[:8])
    for p in V: p["f_set_insample"] = f_of_dil(dil_pred(p["A"], p["G"], p["gap"]))
    out["rms_fset_insample"] = rms_log(V, "f_set_insample")
    print(json.dumps({k: v for k, v in out.items() if k != "dil_models_top"}, indent=1))
    for mo in models[:8]: print(mo)
    json.dump(dict(summary=out, pairs=P), open(os.path.join(ROOT, "results", "f_dilation_fit.json"), "w"), indent=1, default=float)


def score():
    R = load(BLIND_SETS); P = pairs(R)
    V = [p for p in P if p["valid"]]
    A_ = [p for p in V if not p["spread"].startswith("n62m/")]
    S = dict(n_pairs=len(P), n_valid=len(V), n_valid_armA=len(A_), rms_fdil=rms_log(V, "f_dil"), rms_075=rms_log(V, 0.75),
             f_obs_geo=float(math.exp(np.mean([math.log(p["f_obs"]) for p in V]))))
    S["D1"] = bool(S["rms_fdil"] < S["rms_075"])
    S["D2"] = dict(rho=rm.spearman([p["dil"] for p in V], [math.log(p["f_obs"]) for p in V])); S["D2"]["pass_"] = bool(S["D2"]["rho"] <= -0.4)
    S["D3"] = dict(rms_fset=rms_log(A_, "f_set"), rms_075=rms_log(A_, 0.75)); S["D3"]["pass_"] = bool(S["D3"]["rms_fset"] < S["D3"]["rms_075"])
    sa = [p for p in A_]
    err = [p["dil"] - p["dil_pred"] for p in sa]
    S["D4"] = dict(n=len(sa), rms=float(np.sqrt(np.mean(np.square(err)))) if sa else None,
                   rho=rm.spearman([p["dil_pred"] for p in sa], [p["dil"] for p in sa]) if len(sa) > 2 else None)
    S["D4"]["pass_"] = bool(sa and S["D4"]["rms"] <= 0.0085 and S["D4"]["rho"] >= 0.5)
    # arm B: changes against the base variant of the same setting and seed
    M = {p["spread"]: p for p in V if p["spread"].startswith("n62m/")}
    deltas = []
    for k, p in M.items():
        if "_base_" in k: continue
        stem = k.split("/")[1].split("_")   # n62m_G28_e05_spread_s31
        bk = "n62m/" + "_".join([stem[0], stem[1], "base", "spread", stem[-1]])
        if bk in M:
            deltas.append(dict(spread=k, ddil=p["dil"] - M[bk]["dil"], dlogf=math.log(p["f_obs"] / M[bk]["f_obs"])))
    S["D5"] = dict(n=len(deltas), rho=rm.spearman([x["ddil"] for x in deltas], [x["dlogf"] for x in deltas]) if len(deltas) > 2 else None)
    S["D5"]["pass_"] = bool(S["D5"]["rho"] is not None and S["D5"]["rho"] <= -0.4)
    e6 = []
    for G in ("G28", "G33"):
        hi, lo = M.get("n62m/n62m_%s_e095_spread_s31" % G), M.get("n62m/n62m_%s_e05_spread_s31" % G)
        if hi and lo: e6.append(hi["dil"] > lo["dil"])
    S["D6"] = dict(n=len(e6), pass_=bool(e6 and all(e6)))
    for p in P:
        print("%-36s valid %-5s dil %+.4f (pred %+.4f)  f_obs %s  f_dil %.2f  f_set %.2f" % (
            p["spread"], p["valid"], p["dil"], p["dil_pred"], "%.2f" % p["f_obs"] if p["f_obs"] else "-", p["f_dil"], p["f_set"]))
    for x in deltas: print("  %-36s ddil %+.4f dlogf %+.3f" % (x["spread"], x["ddil"], x["dlogf"]))
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, pairs=P, deltas=deltas, runs=list(R.values())), open(os.path.join(ROOT, "results", "f_dilation_blind.json"), "w"),
              indent=1, default=float)


if __name__ == "__main__":
    {"fit": fit, "score": score}[sys.argv[1]]()
