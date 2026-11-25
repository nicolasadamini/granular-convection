#!/usr/bin/env python3
"""Lag and give-back measured on the grains themselves (note 27).

Notes 11–26 split the drift into a flight lag and a landing give-back using phase averages taken at a fixed
height in the box (Eulerian: drift_budget.budget). A grain carried up and down by the bed's flight passes
through heights where that average differs, so the Eulerian total is not the tracked drift: in shallow beds it
is near zero while the wall grains do sink (a Stokes-drift-like term).

Here the runs carry .pstrobe frames (sim/dem pstrobe_every=K): grain positions at the 48 phase bins of every
K-th cycle. For each such cycle the wall grains (within 1 d of a side wall, 20–80% of the bed height at
phase 0, as lib.wall_drift) are followed through the cycle. D_L(φ) = their mean vertical displacement since
phase 0 minus that of all grains in the same height band. Its end value is the tracked drift of that cycle.
The lag is the largest drop of the periodic D_L within one cycle, the give-back E = (drift − lag)/(−lag),
as in drift_budget.

usage: lagrangian.py SET [SET...]   (runs/<SET>/*.pstrobe; writes results/lagrangian.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta, wall_drift
from drift_budget import budget

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NPH = 48


def frames(r, m):
    N = int(m["N"]) + (1 if m.get("D", 0) > 0 else 0)
    a = np.fromfile(r + ".pstrobe", np.float32).reshape(-1, 2 * N + 1)
    t = a[:, 0].astype(float); xy = a[:, 1:].reshape(len(a), N, 2)
    i0 = 1 if m.get("D", 0) > 0 else 0
    cyc = []
    for c in np.unique(np.floor(t + 1e-6)):
        k = np.where((t >= c - 1e-6) & (t < c + 1 - 1e-6))[0]           # the cycle's phase bins
        k = k[np.unique(t[k], return_index=True)[1]]                      # K = 1: the previous end repeats the start
        e = np.where(np.abs(t - (c + 1)) < 1e-6)[0]                       # its end (with K = 1 also the next start)
        if len(k) == NPH and len(e):
            cyc.append(xy[np.r_[k, e[0]], i0:])
    return np.array(cyc)                      # (cycles, 49, N, 2)


def budget_L(D):
    """Lag (largest drop of the periodic cumulative within one cycle) and drift from one cycle of D (49 values)."""
    inc = np.diff(D); C = np.r_[0, np.cumsum(np.r_[inc, inc])]
    L = min(C[j] - C[i] for i in range(NPH) for j in range(i, i + NPH + 1))
    return float(L), float(D[-1])


def one(r):
    m = load_meta(r); F = frames(r, m); W = m["W"]
    Ds = []
    for f in F:
        x0, y0 = f[0, :, 0], f[0, :, 1]
        h = 2 * y0.mean(); hs = (y0 > 0.2 * h) & (y0 < 0.8 * h)
        wall = hs & ((x0 < 1.0) | (W - x0 < 1.0))
        dy = f[:, :, 1] - y0
        Ds.append(dy[:, wall].mean(1) - dy[:, hs].mean(1))
    Ds = np.array(Ds); D = Ds.mean(0)
    L, drift = budget_L(D)
    blocks = [budget_L(b.mean(0)) for b in np.array_split(Ds, 5)]
    b = budget(r); u, du = wall_drift(r)
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), G=m["Gamma"], om=m["omega"], muw=m["muw"], kn=m["kn"],
                H=b["H"], A=m["Gamma"] / m["omega"] ** 2, cycles=len(F), D_L=D.tolist(), lag_L=L, drift_L=drift,
                E_L=(drift - L) / -L, lag_L_sd=float(np.std([q[0] for q in blocks]) / np.sqrt(5)),
                lag_E=b["lag"], drift_E=b["drift"], E_E=b["E"], drift_tracked=u, drift_tracked_err=du)


def main():
    sets = sys.argv[1:] or ["lagr2d"]
    rs = sorted(q[:-8] for s in sets for q in glob.glob(os.path.join(ROOT, "runs", s, "*.pstrobe"))
                if os.path.exists(q[:-8] + ".phase"))
    out = []
    print("run                       Γ   ω    H   | tracked drift  Lagr. drift | lag: Lagr.   Eulerian | E: Lagr.  Eulerian")
    for r in rs:
        o = one(r); out.append(o)
        print("%-25s %.1f %.1f %4.0f | %+.3f ± %.3f  %+.3f      | %+.3f ± %.3f  %+.3f  | %.2f      %.2f" % (
            o["name"], o["G"], o["om"], o["H"], o["drift_tracked"], o["drift_tracked_err"], o["drift_L"], o["lag_L"],
            o["lag_L_sd"], o["lag_E"], o["E_L"], o["E_E"]))
    json.dump(out, open(os.path.join(ROOT, "results/lagrangian.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
