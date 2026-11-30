#!/usr/bin/env python3
"""Note 54: Piece #5 as a two-stage return map (graft from impact oscillators with sticking).

Stage 1 (ball): takeoff phase phi_T(k) -> landing ell(k). Stage 2 (memory): landing ell(k) -> next takeoff
phi_T(k+1). For a rigid inelastic ball stage 2 is flat (it always leaves at sin(phi) = 1/Gamma); an elastic bed
remembers how it landed. The flight doubles where the composite slope lambda = s_b * s_m reaches -1.

Measures and predictions are fixed in results/note54_predictions.json (committed before this script ran).
For every run with .pstrobe frames (every cycle) and Gamma > 1:
- b(t): 5th percentile of grain heights in the box frame minus its rest value, over consecutive recorded cycles;
- airborne stretches: b > 0.3 d, stretches shorter than 3 bins dropped, gaps shorter than 2 bins merged;
- takeoff t_T(k), landing t_L(k): start and end of the k-th stretch (linear interpolation at 0.3 d);
- s_b = slope of ell(k) on phi_T(k); s_m = slope of phi_T(k+1) on ell(k); lambda = s_b s_m;
  lambda_direct = slope of phi_T(k+1) on phi_T(k);
- s_b ball: same derivative for the exact inelastic ball.

usage: return_map.py [--v1]     (writes results/return_map.json, or return_map_v1.json for the quality-cut pass V1:
                                 local rest level, only runs whose ideal ball gap reaches 1.5 d)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian
from skips import cycle_ids
from gamma_threshold import rise as gt_rise
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NPH = 48
THR = 0.3
SKIP_CYCLES = 20
MIN_CHAINS = 30


def xstar47(G, dim):
    return (0.247 if dim == 2 else 0.188) / (G - 1.0)


def landing_class(rs):
    return "sharp" if rs <= 7 else ("spread" if rs >= 11 else "between")


def ball_crossings(G, A, p0):
    """Up- and down-crossing phases (deg, unwrapped) of the 0.3 d gap for an inelastic ball leaving at p0."""
    D = np.linspace(0, 4 * np.pi, 40001)
    gap = A * (np.sin(p0) + np.cos(p0) * D - D ** 2 / (2 * G) - np.sin(p0 + D))
    up = np.where((gap[:-1] <= THR) & (gap[1:] > THR))[0]
    if not len(up): return None, None
    i = up[0]; tu = D[i] + (THR - gap[i]) / (gap[i + 1] - gap[i]) * (D[1] - D[0])
    dn = np.where((gap[i + 1:-1] > THR) & (gap[i + 2:] <= THR))[0]
    if not len(dn): return math.degrees(p0 + tu), None
    j = i + 1 + dn[0]; td = D[j] + (gap[j] - THR) / (gap[j] - gap[j + 1]) * (D[1] - D[0])
    return math.degrees(p0 + tu), math.degrees(p0 + td)


def ball_slope(G, A, phiT_deg):
    """d ell / d phi_T for the exact ball, at the separation phase whose 0.3 d up-crossing is phiT_deg."""
    p_lo = math.asin(1 / G)
    ps = np.linspace(p_lo, p_lo + math.radians(80), 161)
    ups = np.array([ball_crossings(G, A, p)[0] or np.nan for p in ps])
    ok = np.isfinite(ups)
    if not ok.any(): return None
    k = int(np.nanargmin(np.abs(ups - phiT_deg)))   # clamps at sin(p0) = 1/Gamma if the bed leaves earlier
    p = ps[k]; h = math.radians(0.5)
    a = ball_crossings(G, A, p); b = ball_crossings(G, A, p + h)
    if None in a or None in b or b[0] == a[0]: return None
    return float((b[1] - a[1]) / (b[0] - a[0]))


def ols(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if len(x) < 3 or x.std() == 0: return None, None
    c = np.polyfit(x, y, 1); res = y - np.polyval(c, x)
    se = math.sqrt(res.var() * len(x) / (len(x) - 2) / (len(x) * x.var()))
    return float(c[0]), float(se)


def stretches(b):
    """Airborne stretches of one contiguous series as (start, end) in bins, interpolated at THR."""
    air = b > THR; out = []
    i = 0; n = len(b)
    while i < n:
        if air[i]:
            j = i
            while j < n and air[j]: j += 1
            out.append([i, j])          # air on [i, j)
            i = j
        else:
            i += 1
    merged = []
    for s in out:
        if merged and s[0] - merged[-1][1] < 2: merged[-1][1] = s[1]
        else: merged.append(s)
    res = []
    for i, j in merged:
        if j - i < 3 or i == 0 or j >= n: continue
        t0 = i - 1 + (THR - b[i - 1]) / (b[i] - b[i - 1])
        t1 = j - 1 + (b[j - 1] - THR) / (b[j - 1] - b[j])
        res.append((t0, t1))
    return res


def ideal_gap_max(G, A):
    p0 = math.asin(1 / G); D = np.linspace(1e-4, 4 * np.pi, 40001)
    gap = A * (np.sin(p0) + np.cos(p0) * D - D ** 2 / (2 * G) - np.sin(p0 + D))
    neg = np.where(gap < 0)[0]
    return float(gap[: neg[0]].max()) if len(neg) else float(gap.max())


def one(r, local=False):
    m = load_meta(r); dim = int(m.get("dim", 2)); G = m["Gamma"]
    F = lagrangian.frames(r, m); ids = cycle_ids(r, m)
    bot = np.percentile(F[..., 1], 5, axis=2)                       # (cycles, 49)
    rest = float(np.median(bot.min(1)))
    H = float(2 * F[0, 0, :, 1].mean())
    X = H * m["omega"] / math.sqrt(m["kn"]); A = G / m["omega"] ** 2
    keep = ids >= SKIP_CYCLES                                       # simulation cycles 0-19 are transient
    # contiguous segments of consecutive cycles
    segs, cur = [], []
    for c, ok in zip(range(len(ids)), keep):
        if not ok: continue
        if cur and ids[c] != ids[cur[-1]] + 1: segs.append(cur); cur = []
        cur.append(c)
    if cur: segs.append(cur)
    ev = []                                                          # (t_T, t_L) in cycles, absolute
    for s in segs:
        b = np.concatenate([bot[c, :NPH] for c in s] + [bot[s[-1], NPH:]]) - rest
        if local:                                                    # V1: rest = min over this and the previous cycle
            raw = b + rest; base = np.empty_like(raw)
            for i in range(len(raw)): base[i] = raw[max(0, (i // NPH - 1) * NPH): (i // NPH + 1) * NPH].min()
            b = raw - base
        t0 = ids[s[0]]
        for a, e in stretches(b):
            ev.append((t0 + a / NPH, t0 + e / NPH, len(ev)))
    # chains: takeoff k, its landing, the next takeoff within one or two cycles
    phT, ell, phN, phT_all = [], [], [], []
    for (a, e, _), (a2, e2, _) in zip(ev[:-1], ev[1:]):
        if not (e <= a2 and a2 - e < 1.5): continue
        fa = math.floor(a)
        phT.append(360 * (a - fa)); ell.append(360 * (e - fa)); phN.append(360 * (a2 - math.floor(a2)))
    rs = gt_rise(r)[0]
    out = dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=dim, G=G, kn=m["kn"], e=m.get("e", 0.8),
               muw=m["muw"], mu=m.get("mu", 0.5), H=H, X=X, xstar47=xstar47(G, dim), x_rel=X / xstar47(G, dim),
               rise=int(rs), landing=landing_class(rs), chains=len(phT), gap_ideal=ideal_gap_max(G, A))
    if len(phT) < MIN_CHAINS: return out
    s_b, se_b = ols(phT, ell); s_m, se_m = ols(ell, phN); ld, se_ld = ols(phT, phN)
    out.update(phiT_med=float(np.median(phT)), phiT_sd=float(np.std(phT)), ell_med=float(np.median(ell)),
               ell_sd=float(np.std(ell)), s_b=s_b, se_b=se_b, s_m=s_m, se_m=se_m,
               lam=s_b * s_m if s_b is not None and s_m is not None else None, lam_direct=ld, se_direct=se_ld,
               s_b_ball=ball_slope(G, A, float(np.median(phT))))
    return out


def _ranks(v):
    v = np.asarray(v, float); o = np.argsort(v, kind="mergesort"); r = np.empty(len(v)); r[o] = np.arange(len(v))
    for x in np.unique(v): r[v == x] = r[v == x].mean()   # ties share the average rank
    return r


def spearman(a, b):
    return float(np.corrcoef(_ranks(a), _ranks(b))[0, 1])


def score(rows):
    ok = [d for d in rows if d.get("s_m") is not None]
    nonspread = [d for d in ok if d["landing"] != "spread"]
    sharp = [d for d in ok if d["landing"] == "sharp"]; spread = [d for d in ok if d["landing"] == "spread"]
    S = {}
    # P1
    rho = spearman([d["s_m"] for d in nonspread], [d["x_rel"] for d in nonspread])
    low = [abs(d["s_m"]) for d in nonspread if d["x_rel"] < 0.3]
    S["P1"] = dict(n=len(nonspread), rho=rho, n_low=len(low), med_abs_s_m_low=float(np.median(low)) if low else None,
                   pass_=bool(rho >= 0.4 and low and np.median(low) < 0.2))
    # P2
    x = np.array([d["x_rel"] for d in nonspread]); y = np.array([d["lam"] for d in nonspread])
    c = np.polyfit(x, y, 1); xc = (-1 - c[1]) / c[0] if c[0] != 0 else None
    fr_sp = float(np.mean([d["lam_direct"] <= -0.5 for d in spread])) if spread else None
    fr_sh = float(np.mean([d["lam_direct"] > -0.5 for d in sharp])) if sharp else None
    S["P2"] = dict(fit_slope=float(c[0]), fit_icpt=float(c[1]), x_rel_at_minus1=xc, n_spread=len(spread),
                   frac_spread_le_m05=fr_sp, n_sharp=len(sharp), frac_sharp_gt_m05=fr_sh,
                   pass_a=bool(xc is not None and 0.7 <= xc <= 1.4),
                   pass_b=bool(fr_sp is not None and fr_sp >= 0.75 and fr_sh is not None and fr_sh >= 0.85))
    # P3
    d2 = [d for d in nonspread if d["dim"] == 2]
    lx = np.log([d["X"] for d in d2]); sm = np.array([d["s_m"] for d in d2])
    cc = np.polyfit(lx, sm, 1); res = sm - np.polyval(cc, lx)
    rho_mw = spearman(res, [d["muw"] for d in d2])
    base = res[[d["e"] == 0.8 for d in d2]]; odd = res[[d["e"] != 0.8 for d in d2]]
    fr_e = float(np.mean(np.abs(odd - base.mean()) <= 2 * base.std())) if len(odd) else None
    S["P3"] = dict(n=len(d2), rho_res_muw=rho_mw, n_e_other=int(len(odd)), frac_e_within_2sd=fr_e,
                   pass_=bool(abs(rho_mw) < 0.3 and fr_e is not None and fr_e >= 0.8))
    # P4
    sb = [d for d in sharp if d.get("s_b_ball") is not None]
    sg = float(np.mean([np.sign(d["s_b"]) == np.sign(d["s_b_ball"]) for d in sb])) if sb else None
    cl = float(np.mean([abs(d["s_b"] - d["s_b_ball"]) <= 0.3 for d in sb])) if sb else None
    S["P4"] = dict(n=len(sb), frac_sign=sg, frac_within_03=cl, pass_=bool(sg is not None and sg >= 0.8 and cl >= 0.7))
    return S


def main():
    v1 = "--v1" in sys.argv
    runs = sorted(p[:-8] for p in glob.glob(os.path.join(ROOT, "runs", "*", "*.pstrobe")))
    rows = []
    for r in runs:
        try:
            m = load_meta(r)
            if m["Gamma"] <= 1: continue
            if v1 and ideal_gap_max(m["Gamma"], m["Gamma"] / m["omega"] ** 2) < 1.5: continue
            d = one(r, local=v1)
        except Exception as e:
            print("skip", os.path.relpath(r, ROOT), e); continue
        rows.append(d)
        if d.get("s_m") is not None:
            print("%-30s %dD G%.1f X/X* %.2f %-7s n%3d phiT %5.1f±%4.1f ell %5.1f±%4.1f s_b %+.2f (ball %s) s_m %+.2f lam %+.2f dir %+.2f" % (
                d["name"], d["dim"], d["G"], d["x_rel"], d["landing"], d["chains"], d["phiT_med"], d["phiT_sd"],
                d["ell_med"], d["ell_sd"], d["s_b"], "%+.2f" % d["s_b_ball"] if d["s_b_ball"] is not None else "-",
                d["s_m"], d["lam"], d["lam_direct"]), flush=True)
    fn = os.path.join(ROOT, "results", "return_map_v1.json" if v1 else "return_map.json")
    json.dump(dict(runs=rows), open(fn, "w"), indent=1, default=float)
    S = score(rows)
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, runs=rows), open(fn, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
