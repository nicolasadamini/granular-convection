#!/usr/bin/env python3
"""Note 61: blind test of the spread give-back factor as a function of two-cycle flights, f = 1 - C w2.

w2 = share of a run's flight lag carried by flights whose window spans >= 1.5 plate cycles (the bed skips a
takeoff), with note 59's per-flight booking. Both laws were fitted on note 59-60's in-sample runs and are
frozen in results/note61_predictions.json:
- f(w2) = 1 - 0.578 w2;
- w2(settings), spread runs only: 0.284 + 0.452 ln(X/X*_47) + 0.158 [3D] - 0.25 ln(gap/d), clipped to [0, 1],
  with X from the measured bed height and gap the ideal inelastic-ball flight gap.
Per pair (same settings and seed, sharp vs spread kn): f_obs = E(spread)/E(sharp) (run totals, per flight);
f_law = f(w2_pred(spread)); f_mech = f(w2_meas(spread)) / f(w2_meas(sharp)).

usage: f_w2_blind.py      (writes results/f_w2_blind.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import giveback_slow as gs
import return_map as rm
from gamma_threshold import rise as gt_rise
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
C = 0.578


def f_of(w2):
    return 1 - C * w2


def w2_pred(xr, dim, gap):
    return float(min(1.0, max(0.0, 0.284 + 0.452 * math.log(xr) + 0.158 * (dim == 3) - 0.25 * math.log(gap))))


def one(r):
    m, fl = gs.flights(r)
    dim = int(m.get("dim", 2)); G = m["Gamma"]; A = G / m["omega"] ** 2
    h = float(np.mean([f["h"] for f in fl]))
    L = np.array([-f["lag"] for f in fl]); n = np.array([f["n_cyc"] for f in fl])
    xr = h * m["omega"] / math.sqrt(m["kn"]) / rm.xstar47(G, dim); gap = rm.ideal_gap_max(G, A)
    rs = gt_rise(r)[0]
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=dim, G=G, kn=m["kn"], h=h, xr=float(xr), gap=float(gap),
                rise=int(rs), landing=rm.landing_class(rs), n_flights=len(fl), E=gs.E_of(fl),
                w2=float(L[n >= 1.5].sum() / L.sum()), w2_pred=w2_pred(xr, dim, gap))


def main():
    runs = sorted(p[:-8] for d in ("n61", "n61_3d") for p in glob.glob(os.path.join(ROOT, "runs", d, "*.pstrobe")))
    R = {}
    for r in runs:
        d = one(r); R[d["name"]] = d
        print("%-30s %dD G%.1f X/X* %.2f gap %.2f rise %2d %-7s nfl %3d E %.3f w2 %.2f (pred %.2f)" % (
            d["name"], d["dim"], d["G"], d["xr"], d["gap"], d["rise"], d["landing"], d["n_flights"], d["E"], d["w2"], d["w2_pred"]), flush=True)
    P = []
    for k, sp in R.items():
        if "_spread_" not in k: continue
        sh = R.get(k.replace("_spread_", "_sharp_"))
        if not sh: continue
        valid = sh["landing"] in ("sharp", "between") and sp["landing"] in ("spread", "between") and sh["E"] > 0 and sp["E"] > 0
        P.append(dict(spread=k, sharp=sh["name"], dim=sp["dim"], G=sp["G"], valid=bool(valid),
                      f_obs=sp["E"] / sh["E"] if sh["E"] > 0 else None, f_law=f_of(sp["w2_pred"]),
                      f_mech=f_of(sp["w2"]) / f_of(sh["w2"]), w2_spread=sp["w2"], w2_pred=sp["w2_pred"]))
    V = [p for p in P if p["valid"] and p["f_obs"] > 0]
    rms = lambda key: float(np.sqrt(np.mean([math.log((p[key] if isinstance(key, str) else key) / p["f_obs"]) ** 2 for p in V])))
    S = dict(n_pairs=len(P), n_valid=len(V), rms_law=rms("f_law"), rms_mech=rms("f_mech"), rms_075=rms(0.75), rms_1=rms(1.0),
             f_obs_geo=float(math.exp(np.mean([math.log(p["f_obs"]) for p in V]))))
    S["B1"] = bool(S["rms_law"] < S["rms_075"])
    S["B2"] = bool(S["rms_mech"] < S["rms_075"])
    S["B3"] = dict(rho=rm.spearman([p["w2_spread"] for p in V], [math.log(p["f_obs"]) for p in V]))
    S["B3"]["pass_"] = bool(S["B3"]["rho"] <= -0.4)
    sp = [d for d in R.values() if "_spread_" in d["name"] and d["landing"] in ("spread", "between")]
    within = [abs(d["w2"] - d["w2_pred"]) <= 0.20 for d in sp]
    S["B4"] = dict(n=len(sp), within=int(sum(within)), rho=rm.spearman([d["w2_pred"] for d in sp], [d["w2"] for d in sp]))
    S["B4"]["pass_"] = bool(sp and np.mean(within) >= 0.7 and S["B4"]["rho"] >= 0.5)
    for p in P:
        print("%-30s valid %-5s f_obs %s  law %.2f  mech %.2f  w2 %.2f (pred %.2f)" % (
            p["spread"], p["valid"], "%.2f" % p["f_obs"] if p["f_obs"] else "-", p["f_law"], p["f_mech"], p["w2_spread"], p["w2_pred"]))
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, pairs=P, runs=list(R.values())), open(os.path.join(ROOT, "results", "f_w2_blind.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
