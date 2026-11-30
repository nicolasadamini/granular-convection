#!/usr/bin/env python3
"""Note 58: the spread give-back factor f from the landing phase. Scores results/note58_predictions.json.

Per recorded cycle: lag_c and drift_c (cycle_giveback.per_cycle) and the landing phase ell_c of the flight that
starts in that cycle (note 54's 0.3 d bottom crossings, in the cycle's own frame). Per run:
- E_agg = 1 - sum drift / sum lag over all recorded cycles (note 52's metric);
- H = sum L_c h(ell_c) / sum L_c, h(ell) = 1 - cos(ell) for ell <= 360 deg, 0 beyond.
Per pair (same Gamma, dim, seed): f_obs = E_agg(spread)/E_agg(sharp), f_pred = H(spread)/H(sharp).

usage: giveback_landing.py      (writes results/giveback_landing.json)
"""
import glob, json, math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cycle_giveback as cg
import lagrangian
import return_map as rm
from gamma_threshold import rise as gt_rise
from skips import cycle_ids
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NPH = 48


def flights(r, m):
    """Flights by the recorded cycle they start in: {cycle: (phi_T, ell)} in degrees of that cycle's frame."""
    F = lagrangian.frames(r, m); ids = cycle_ids(r, m)
    bot = np.percentile(F[..., 1], 5, axis=2); rest = float(np.median(bot.min(1)))
    segs, cur = [], []
    for c in range(len(ids)):
        if cur and ids[c] != ids[cur[-1]] + 1: segs.append(cur); cur = []
        cur.append(c)
    if cur: segs.append(cur)
    out = {}
    for s in segs:
        b = np.concatenate([bot[c, :NPH] for c in s] + [bot[s[-1], NPH:]]) - rest; t0 = ids[s[0]]
        for a, e in rm.stretches(b):
            ta, te = t0 + a / NPH, t0 + e / NPH; c = int(math.floor(ta))
            out[c] = (360 * (ta - c), 360 * (te - c))
    return ids, out


def h(ell):
    return 1 - math.cos(math.radians(ell)) if ell <= 360 else 0.0


def one(r):
    m, lc = cg.per_cycle(r)
    ids, fl = flights(r, m)
    lag, dr = lc[:, 0], lc[:, 1]
    E_agg = float(1 - dr.sum() / lag.sum())
    ok = lag < 0.25 * np.median(lag)
    cyc = []
    for i, c in enumerate(ids):
        if ok[i] and c in fl:
            cyc.append(dict(c=int(c), ell=fl[c][1], L=float(-lag[i]), G=float(dr[i] - lag[i])))
    L = np.array([q["L"] for q in cyc]); hh = np.array([h(q["ell"]) for q in cyc])
    rs = gt_rise(r)[0]
    H = 2 * lagrangian.frames(r, m)[0, 0, :, 1].mean()
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=int(m.get("dim", 2)), G=m["Gamma"], kn=m["kn"],
                X=float(H * m["omega"] / math.sqrt(m["kn"])), rise=int(rs), landing=rm.landing_class(rs), E_agg=E_agg,
                Hh=float((L * hh).sum() / L.sum()) if len(L) else None, n_cyc=len(cyc),
                ell_med=float(np.median([q["ell"] for q in cyc])) if cyc else None, cycles=cyc)


def main():
    runs = sorted(p[:-8] for d in ("n58", "n58_3d") for p in glob.glob(os.path.join(ROOT, "runs", d, "*.pstrobe")))
    R = {}
    for r in runs:
        d = one(r); R[d["name"]] = d
        print("%-28s %dD G%.1f X %.3f rise %2d %-7s E_agg %.3f H %.3f n%3d ell_med %.0f" % (
            d["name"], d["dim"], d["G"], d["X"], d["rise"], d["landing"], d["E_agg"], d["Hh"] or float("nan"), d["n_cyc"],
            d["ell_med"] or float("nan")), flush=True)
    pairs = []
    for k, sp in R.items():
        mm = re.search(r"n58_(\d)d_G(\d+)_spread_s(\d+)", k)
        if not mm: continue
        sh = R.get(k.replace("_spread_", "_sharp_"))
        if not sh: continue
        valid = sh["landing"] in ("sharp", "between") and sp["landing"] in ("spread", "between") and sh["E_agg"] > 0
        f_obs = sp["E_agg"] / sh["E_agg"] if sh["E_agg"] > 0 else None
        f_pred = sp["Hh"] / sh["Hh"] if sh["Hh"] else None
        pairs.append(dict(spread=k, sharp=sh["name"], dim=sp["dim"], G=sp["G"], valid=valid, f_obs=f_obs, f_pred=f_pred,
                          E_sharp=sh["E_agg"], E_spread=sp["E_agg"], ell_sharp=sh["ell_med"], ell_spread=sp["ell_med"]))
    V = [p for p in pairs if p["valid"] and p["f_obs"] and p["f_obs"] > 0 and p["f_pred"] and p["f_pred"] > 0]
    rms = lambda fs: float(np.sqrt(np.mean([math.log(f / p["f_obs"]) ** 2 for f, p in zip(fs, V)]))) if V else None
    S = dict(n_pairs=len(pairs), n_valid=len(V),
             rms_h=rms([p["f_pred"] for p in V]), rms_075=rms([0.75] * len(V)), rms_050=rms([0.50] * len(V)))
    S["F1"] = bool(V and S["rms_h"] < S["rms_075"] and S["rms_h"] < S["rms_050"])
    close = [abs(math.log(p["f_pred"] / p["f_obs"])) <= math.log(1.3) for p in V]
    S["F2"] = dict(frac=float(np.mean(close)) if close else None, pass_=bool(close and np.mean(close) >= 0.7))
    allc = [q for d in R.values() for q in d["cycles"]]
    bins = {}
    for lo, hi in ((290, 305), (305, 320), (320, 335), (335, 350)):
        g = [q for q in allc if lo <= q["ell"] < hi]
        bins["%d-%d" % (lo, hi)] = dict(n=len(g), E=float(sum(q["G"] for q in g) / sum(q["L"] for q in g)) if g else None)
    ok = [b for b in bins.values() if b["n"] >= 10]
    S["F3"] = dict(bins=bins, pass_=bool(len(ok) == 4 and all(ok[i]["E"] > ok[i + 1]["E"] for i in range(3)) and ok[-1]["E"] < 0.15))
    for p in pairs:
        print("%-26s valid %s  E sharp %.3f spread %.3f  f_obs %s f_pred %s  ell %.0f -> %.0f" % (
            p["spread"], p["valid"], p["E_sharp"], p["E_spread"], "%.2f" % p["f_obs"] if p["f_obs"] is not None else "-",
            "%.2f" % p["f_pred"] if p["f_pred"] is not None else "-", p["ell_sharp"] or float("nan"), p["ell_spread"] or float("nan")))
    print(json.dumps(S, indent=1))
    for d in R.values(): d.pop("cycles")
    json.dump(dict(scores=S, pairs=pairs, runs=list(R.values())), open(os.path.join(ROOT, "results", "giveback_landing.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
