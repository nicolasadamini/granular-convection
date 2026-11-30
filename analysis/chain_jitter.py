#!/usr/bin/env python3
"""Note 57: does a disorder-free 1D elastic column (note 44's chain) jitter at takeoff and cross over at X*?

Runs sim/chain in its per-cycle mode on the grid of results/note57_predictions.json and measures, as in note 54,
takeoff phase phi_T and landing ell per cycle from the bottom gap (0.3 d), SD(phi_T), SD(ell), the memory slope
s_m and lambda_direct, plus the floor-load rise from the bin-averaged plate force (gamma_threshold's rule).

usage: chain_jitter.py      (writes results/chain_jitter.json)
"""
import json, math, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import return_map as rm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHAIN = os.path.join(ROOT, "sim", "chain")
NPH = 48; N = 28; CYC = 300; SKIP = 100
XR = [0.5, 0.7, 0.85, 1.0, 1.2, 1.4, 1.7, 2.0, 2.5]


def omega_for_gap(G, gap):
    return math.sqrt(rm.ideal_gap_max(G, G) / gap)


def run(G, gap, xr, zeta):
    w = omega_for_gap(G, gap); X = xr * rm.xstar47(G, 2); kn = (N * w / X) ** 2; k = 0.4 * kn; c = zeta * math.sqrt(2 * k)
    out = subprocess.run([CHAIN, "cycles", str(N), repr(k), repr(c), repr(G), repr(w), str(CYC), str(SKIP)],
                         capture_output=True, text=True, check=True).stdout
    a = np.array([[float(v) for v in l.split()] for l in out.split("\n") if l.strip()])
    gap_b = a[:, 2].reshape(-1, NPH); fpl = a[:, 3].reshape(-1, NPH)
    rest = float(np.median(gap_b.min(1)))
    b = np.r_[gap_b.ravel(), gap_b[-1, -1]] - rest
    ev = [(SKIP + s / NPH, SKIP + e / NPH) for s, e in rm.stretches(b)]
    phT, ell, phN = [], [], []
    for (s, e), (s2, e2) in zip(ev[:-1], ev[1:]):
        if not (e <= s2 and s2 - e < 1.5): continue
        fs = math.floor(s)
        phT.append(360 * (s - fs)); ell.append(360 * (e - fs)); phN.append(360 * (s2 - math.floor(s2)))
    f = fpl.mean(0); f = f / f.mean() if f.mean() > 0 else f
    try:
        k0 = next(i for i in range(NPH) if f[i] > 0.5 and f[i - 1] <= 0.5); rise = int((int(np.argmax(f)) - k0) % NPH)
    except StopIteration:
        rise = None
    d = dict(G=G, gap=gap, xr=xr, zeta=zeta, omega=w, X=X, kn=kn, chains=len(phT), rise=rise,
             landing=None if rise is None else rm.landing_class(rise))
    if len(phT) >= 30:
        s_b, _ = rm.ols(phT, ell); s_m, _ = rm.ols(ell, phN); ld, _ = rm.ols(phT, phN)
        d.update(phiT_sd=float(np.std(phT)), ell_sd=float(np.std(ell)), s_b=s_b, s_m=s_m, lam_direct=ld,
                 n_distinct_phiT=int(len(np.unique(np.round(phT, 1)))))
    return d


def onset(rows):
    rows = sorted(rows, key=lambda d: d["xr"])
    for i in range(len(rows) - 1):
        a, b = rows[i].get("phiT_sd"), rows[i + 1].get("phiT_sd")
        if a is not None and b is not None and a > 10 and b > 10: return rows[i]["xr"]
    if rows and (rows[-1].get("phiT_sd") or 0) > 10: return rows[-1]["xr"]
    return None


def main():
    jobs = [(G, 1.5, x, 0.3) for G in (1.6, 2.0, 2.5, 3.0) for x in XR]
    jobs += [(3.0, 4.8, x, 0.3) for x in XR]
    jobs += [(G, 1.5, x, z) for G in (2.0, 3.0) for z in (0.1, 0.6) for x in XR]
    with ThreadPoolExecutor(3) as ex:
        rows = list(ex.map(lambda j: run(*j), jobs))
    for d in rows:
        print("G%.1f gap %.1f zeta %.1f X/X* %.2f rise %s %-7s n%3d SD(phiT) %s SD(ell) %s s_m %s dir %s distinct %s" % (
            d["G"], d["gap"], d["zeta"], d["xr"], d["rise"], d["landing"], d["chains"],
            *("%6.2f" % d[k] if d.get(k) is not None else "   -  " for k in ("phiT_sd", "ell_sd", "s_m", "lam_direct")),
            d.get("n_distinct_phiT")), flush=True)
    sel = lambda G, gap, z: [d for d in rows if d["G"] == G and d["gap"] == gap and d["zeta"] == z]
    main_on = {G: onset(sel(G, 1.5, 0.3)) for G in (1.6, 2.0, 2.5, 3.0)}
    S = dict(onsets_main=main_on)
    S["P1"] = all(any((d.get("phiT_sd") or 0) > 10 for d in sel(G, 1.5, 0.3)) for G in main_on)
    S["P2"] = all(o is not None and 0.7 <= o <= 1.4 for o in main_on.values())
    ok = [o for o in main_on.values() if o is not None]
    S["P3"] = bool(len(ok) == 4 and max(ok) / min(ok) <= 1.5)
    o48 = onset(sel(3.0, 4.8, 0.3)); S["onset_G3_gap48"] = o48
    S["P4"] = bool(o48 is not None and main_on[3.0] is not None and o48 < main_on[3.0])
    below = [d for G, o in main_on.items() for d in sel(G, 1.5, 0.3) if d.get("s_m") is not None and (o is None or d["xr"] < o)]
    S["P5"] = dict(n=len(below), max_abs_s_m=max(abs(d["s_m"]) for d in below) if below else None,
                   pass_=bool(below and all(abs(d["s_m"]) < 0.2 for d in below)))
    damp = {}
    for G in (2.0, 3.0):
        damp[str(G)] = {str(z): onset(sel(G, 1.5, z)) for z in (0.1, 0.3, 0.6)}
    S["onsets_damping"] = damp

    def step_ok(v):
        idx = [XR.index(o) if o is not None else None for o in v.values()]
        return None not in idx and max(idx) - min(idx) <= 1
    S["P6"] = all(step_ok(v) for v in damp.values())
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, runs=rows), open(os.path.join(ROOT, "results", "chain_jitter.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
