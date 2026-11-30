#!/usr/bin/env python3
"""Note 59: give-back booked per flight, from one takeoff to the next, instead of per plate cycle.

Note 58 found that cutting the motion at plate phase 0 credits a late landing's give-back to the next cycle.
Here each flight k owns the window from the on-plate midpoint before its takeoff (halfway between the previous
landing and this takeoff, note 54's 0.3 d bottom crossings) to the on-plate midpoint before the next takeoff,
within a stretch of consecutive recorded cycles (windows cut by a gap in the record are dropped). Cutting at
the takeoff itself would split the on-plate slip that precedes it (note 53) from its flight. In each window:
- wall and band grains are chosen at the window start as cycle_giveback.per_cycle does at phase 0 (20-80% of the bed
  height, within 1 d of a side wall);
- D(t) = mean vertical displacement of the wall grains minus that of the band since the window start;
- lag_k = largest drop of D inside the window, drift_k = D(t_{k+1}), E_k = (drift_k - lag_k)/(-lag_k);
- height_k = largest bottom gap (5th-percentile height minus rest) in the window, ell_k = landing phase in deg
  of the takeoff's plate cycle (> 360 if it lands in the next cycle), n_cyc_k = window length in cycles.
Per run: E_agg_flight = 1 - sum drift_k / sum lag_k; the per-cycle E_agg (note 52) for comparison; E_high,
E_low = mean E_k of flights above / at or below the run's median height, over flights with a measurable lag
(lag_k < 0.25 median lag, as cycle_giveback); the old per-cycle E_high/E_low (rise split, notes 51-52);
the Jensen factor J = sum L_k E50(L_k) / (sum L_k * E50(mean L)) with note 50's law at z = H/2.

usage: giveback_flight.py [RUN ...]   (no argument: the registered sets; writes results/giveback_flight.json)
"""
import glob, json, math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cycle_giveback as cg
import lagrangian
import return_map as rm
from gamma_threshold import rise as gt_rise
from giveback_overburden import E_n50
from skips import cycle_ids
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NPH = 48
SETS = ("xstar51", "xstar51_3d", "spread52", "spread52_3d", "n58", "n58_3d")


def segments(ids):
    segs, cur = [], []
    for c in range(len(ids)):
        if cur and ids[c] != ids[cur[-1]] + 1: segs.append(cur); cur = []
        cur.append(c)
    if cur: segs.append(cur)
    return segs


def flights(r):
    m = load_meta(r); F = lagrangian.frames(r, m); ids = cycle_ids(r, m); W = m["W"]
    bot = np.percentile(F[..., 1], 5, axis=2); rest = float(np.median(bot.min(1)))
    out = []
    for s in segments(ids):
        P = np.concatenate([F[c, :NPH] for c in s] + [F[s[-1], NPH:]])          # (bins+1, N, 2), continuous
        b = np.percentile(P[..., 1], 5, axis=1) - rest
        st = rm.stretches(b)
        t0 = ids[s[0]]
        for (_, ep), (a, e), (a2, _) in zip(st[:-2], st[1:-1], st[2:]):
            m0, m1 = 0.5 * (ep + a), 0.5 * (e + a2)                                # on-plate midpoints
            i0, i1 = int(round(m0)), int(round(m1))
            if i1 <= i0 + 2: continue
            x0, y0 = P[i0, :, 0], P[i0, :, 1]
            h = 2 * y0.mean(); hs = (y0 > 0.2 * h) & (y0 < 0.8 * h)
            wall = hs & ((x0 < 1.0) | (W - x0 < 1.0))
            dy = P[i0:i1 + 1, :, 1] - y0
            D = dy[:, wall].mean(1) - dy[:, hs].mean(1)
            lag = min(D[j] - D[i] for i in range(len(D)) for j in range(i, len(D)))
            ta = t0 + a / NPH; c = math.floor(ta)
            out.append(dict(t=float(ta), lag=float(lag), drift=float(D[-1]), height=float(b[i0:i1 + 1].max()),
                            phiT=float(360 * (ta - c)), ell=float(360 * (t0 + e / NPH - c)), n_cyc=float((a2 - a) / NPH)))
    return m, out


def cycle_split(r):
    """Notes 51-52's per-cycle E_low/E_high (rise split) and E_agg, recomputed with their code path."""
    c = cg.one(r)
    Ec = [x for x in c["Ec"] if x is not None]
    ri = [c["rise"][i] for i, x in enumerate(c["Ec"]) if x is not None]
    med = float(np.median(ri))
    lo = [e for e, h in zip(Ec, ri) if h <= med]; hi = [e for e, h in zip(Ec, ri) if h > med]
    return c["E_agg"], (float(np.mean(lo)) if lo else None), (float(np.mean(hi)) if hi else None)


def one(r):
    m, fl = flights(r)
    H = 2 * lagrangian.frames(r, m)[0, 0, :, 1].mean()
    L = np.array([f["lag"] for f in fl]); Dr = np.array([f["drift"] for f in fl]); ht = np.array([f["height"] for f in fl])
    ok = L < 0.25 * np.median(L)
    E = np.where(ok, (Dr - L) / np.where(ok, -L, 1), np.nan)
    med = float(np.median(ht[ok])) if ok.any() else float("nan")
    hi, lo = ok & (ht > med), ok & (ht <= med)
    for f, e in zip(fl, E): f["E"] = None if not np.isfinite(e) else float(e)
    mu = m.get("mu", 0.5); Lp = -L[ok]
    J = float((Lp * np.array([E_n50(H / 2, H, x, m["muw"], mu) for x in Lp])).sum() / (Lp.sum() * E_n50(H / 2, H, Lp.mean(), m["muw"], mu))) if ok.any() else None
    Ec_agg, Ec_lo, Ec_hi = cycle_split(r)
    rs = gt_rise(r)[0]
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=int(m.get("dim", 2)), G=m["Gamma"], kn=m["kn"],
                omega=m["omega"], H=float(H), X=float(H * m["omega"] / math.sqrt(m["kn"])), rise=int(rs), landing=rm.landing_class(rs),
                n_flights=len(fl), n_ok=int(ok.sum()),
                E_agg_flight=float(1 - Dr.sum() / L.sum()) if len(fl) else None, E_agg_cycle=Ec_agg,
                E_high=float(np.nanmean(E[hi])) if hi.any() else None, E_low=float(np.nanmean(E[lo])) if lo.any() else None,
                E_high_sum=float(1 - Dr[hi].sum() / L[hi].sum()) if hi.any() else None,
                E_low_sum=float(1 - Dr[lo].sum() / L[lo].sum()) if lo.any() else None,
                E_high_cycle=Ec_hi, E_low_cycle=Ec_lo, J=J, lag_mean=float(-L.mean()) if len(fl) else None,
                ell_med=float(np.median([f["ell"] for f in fl])) if fl else None, flights=fl)


def main():
    if len(sys.argv) > 1:
        runs = sys.argv[1:]
    else:
        runs = sorted(p[:-8] for d in SETS for p in glob.glob(os.path.join(ROOT, "runs", d, "*.pstrobe")))
    R = []
    for r in runs:
        d = one(r); R.append(d)
        g = lambda k: "%6.3f" % d[k] if d[k] is not None else "   -  "
        print("%-34s %dD G%.1f rise %2d %-7s nfl %3d ok %3d | E_agg fl %s cyc %s | hi/lo fl %s %s cyc %s %s | J %s" % (
            d["name"], d["dim"], d["G"], d["rise"], d["landing"], d["n_flights"], d["n_ok"], g("E_agg_flight"), g("E_agg_cycle"),
            g("E_high"), g("E_low"), g("E_high_cycle"), g("E_low_cycle"), g("J")), flush=True)
    if len(sys.argv) > 1: return
    S = score(R)
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, runs=R), open(os.path.join(ROOT, "results", "giveback_flight.json"), "w"), indent=1, default=float)


def pairs(R):
    by = {d["name"]: d for d in R}; out = []
    for k, sp in by.items():
        if "_spread_" in k: sh = by.get(k.replace("_spread_", "_sharp_"))
        elif "_soft_" in k: sh = by.get(k.replace("_soft_", "_stiff_"))
        else: continue
        if sh: out.append((sh, sp))
    return out


def score(R):
    S = {}
    col = [d for d in R if d["E_high_cycle"] is not None and d["E_high_cycle"] <= 0.10]
    S["collapse_runs"] = [d["name"] for d in col]
    q1 = [d["E_high"] is not None and d["E_high"] >= 0.20 for d in col]
    q2 = [d["E_high"] is not None and d["E_low"] and d["E_high"] / d["E_low"] >= 0.40 for d in col]
    S["Q1"] = dict(n=len(col), k=int(sum(q1)), pass_=bool(col and np.mean(q1) >= 0.75))
    S["Q2"] = dict(n=len(col), k=int(sum(q2)), pass_=bool(col and np.mean(q2) >= 0.75))
    sh = [d for d in R if d["landing"] == "sharp" and d["E_agg_cycle"] and d["E_agg_flight"] is not None]
    q3 = [abs(d["E_agg_flight"] / d["E_agg_cycle"] - 1) <= 0.15 for d in sh]
    S["Q3"] = dict(n=len(sh), k=int(sum(q3)), pass_=bool(sh and np.mean(q3) >= 0.8))
    P = [(a, b) for a, b in pairs(R) if a["name"].startswith(("n58/", "n58_3d/")) and a["landing"] in ("sharp", "between")
         and b["landing"] in ("spread", "between") and a["E_agg_cycle"] > 0 and a["E_agg_flight"] > 0]
    rows = []
    for a, b in P:
        fc = b["E_agg_cycle"] / a["E_agg_cycle"]; ff = b["E_agg_flight"] / a["E_agg_flight"]; fj = b["J"] / a["J"]
        rows.append(dict(sharp=a["name"], spread=b["name"], f_cycle=fc, f_flight=ff, f_J=fj))
    q3b = [abs(math.log(x["f_flight"] / x["f_cycle"])) <= math.log(1.2) for x in rows]
    S["Q3b"] = dict(n=len(rows), k=int(sum(q3b)), pass_=bool(rows and sum(q3b) >= 7), pairs=rows)
    fj = [x["f_J"] for x in rows]
    rms = lambda fs: float(np.sqrt(np.mean([math.log(f / x["f_flight"]) ** 2 for f, x in zip(fs, rows) if x["f_flight"] > 0])))
    S["Q4"] = dict(mean_fJ=float(np.mean(fj)) if fj else None, rms_J=rms(fj) if rows else None, rms_075=rms([0.75] * len(rows)) if rows else None)
    S["Q4"]["pass_"] = bool(fj and 0.9 <= S["Q4"]["mean_fJ"] <= 1.0 and S["Q4"]["rms_J"] > S["Q4"]["rms_075"])
    spf = [f for d in R if d["landing"] == "spread" for f in d["flights"] if f["E"] is not None]
    if len(spf) >= 20:
        S["Q5"] = dict(n=len(spf), rho=rm.spearman([f["ell"] for f in spf], [f["E"] for f in spf]))
        S["Q5"]["pass_"] = bool(S["Q5"]["rho"] <= -0.3)
    return S


if __name__ == "__main__":
    main()
