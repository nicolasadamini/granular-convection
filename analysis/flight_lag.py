#!/usr/bin/env python3
"""The flight lag is a share of the wall's slide past the flying bed (note 18).

In flight the box falls away from the bed and comes back. Its largest gap is pure kinematics of a
completely inelastic bouncing bed: gap_max = g(Γ)·A (`gap_ratio`). The wall slides past the bed by that
gap, and wall friction drags the wall layer along by a share κ:

    lag = κ(μw) · g(Γ) · A.

Law v4 adds the landing give-back with the two-length rule of note 15:
    drift = lag · (1 − ⟨exp(−z/ℓ)⟩ over 0.2H–0.8H), ℓ = 23 d if `rest` < 0.36, else 10 d.
Law v4p uses no measured input: ℓ = 10 d (spread landing) if H > 45 d or Γ ≥ 3.5, else 23 d.

For every 2D, 3D slab and cylinder run: measured lag (drift_budget), κ = lag / gap_max, and law v4
against the measured drift and against law v2.
usage: flight_lag.py   (writes results/flight_lag.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
import numpy as np
import wall_layer as WL
from lib import load_meta, wall_drift
from drift_budget import budget
from giveback_height import e_mid

ROOT = WL.ROOT
SETS = ["sweep", "stress", "smallA", "mw", "d3", "cyl", "width"]


def _flight(G, t0):
    """Free flight of a bed that leaves the plate z = sin t (A = ω = 1, g = 1/Γ) at t0: (flight time, largest gap)."""
    g = 1 / G; z0, v0 = np.sin(t0), np.cos(t0)
    f = lambda tau: z0 + v0 * tau - 0.5 * g * tau ** 2 - np.sin(t0 + tau)
    taus = np.linspace(1e-3, 30, 60000); fv = f(taus)
    k = np.where(fv < 0)[0][0]; lo, hi = taus[k - 1], taus[k]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return lo, float(fv[:k].max())


def gap_ratio(G, cycles=60):
    """Largest bed–plate gap per cycle over A for a completely inelastic bed (mean of the last bounces)."""
    a = np.arcsin(1 / G); b = np.pi - a; t = a; gaps = []
    for _ in range(cycles):
        tl, gm = _flight(G, t); gaps.append(gm); tl += t; ph = tl % (2 * np.pi)
        t = tl if a < ph < b else tl + ((a - ph) % (2 * np.pi))     # sticks until the plate pulls away at −g
    return float(np.mean(gaps[-6:]))


def kappa(mw):
    """Share of the wall's slide the wall layer follows (fit to the μw series at Γ = 3, ω = 2)."""
    return 0.4 * np.tanh(mw / 0.7) * min(1.0, (mw / 0.3) ** 0.5) if mw > 0 else 0.0


def law_v4p(G, om, muw, H, g=None):
    """Wall drift per cycle [d] from the control parameters only (Γ, ω in √(g/d), μw, depth H in d)."""
    g = gap_ratio(G) if g is None else g
    ell = 10.0 if (H > 45 or G >= 3.5) else 23.0
    return -kappa(muw) * g * G / om ** 2 * (1 - e_mid(H, ell))


def k_cap(G):
    """Wall material a sharp landing pushes back up, per wall, in d² (2D, note 20): 3.0, 5.2, 8.9 d² measured
    at Γ = 2, 2.5, 3; a line through them, at least 0.5 d²."""
    return max(0.5, 5.9 * (G - 1.5))


def law_v5(G, om, muw, H, g=None, Hstar=40.0, kf=1.0):
    """Wall drift per cycle [d] from Γ, ω, μw, H (2D): law v4's lag, then the capped give-back
    G_max·(1 − exp(−|lag|/G_max)), G_max = k(Γ)/H, for a sharp landing (H < H*, note 20), or the
    ℓ = 10 d rule for a spread landing (H ≥ H*, note 19). kf scales the lag (law v7)."""
    g = gap_ratio(G) if g is None else g
    L = kf * kappa(muw) * g * G / om ** 2
    if H >= Hstar:
        return -L * (1 - e_mid(H, 10.0))
    gm = k_cap(G) / H
    return -(L - gm * (1 - np.exp(-L / gm)))


def law_v6(G, om, muw, H, kn=5e5, dim=2, g=None):
    """Law v5 with the crossover depth of note 22: the landing spreads when an elastic wave needs more than
    a fixed share of the cycle to cross the bed, X = H·ω/√kn > X*, with X* = 0.12 (2D) and 0.09 (3D; 0.10 in
    note 22, moved to 0.09 after the 3D blind test of note 23). So H* = X*·√kn/ω (40 d at kn = 5e5, ω = 2 in 2D)."""
    Xs = 0.12 if dim == 2 else 0.09
    return law_v5(G, om, muw, H, g=g, Hstar=Xs * np.sqrt(kn) / om)


def depth_factor(G, H):
    """The flight lag grows with depth and falls a little with Γ (note 26): measured lag / law v4 lag
    ≈ (H/30)^0.4 · exp(−0.24 (Γ − 3)), one fit to 98 2D and 39 3D runs (kn ≥ 5e5). It is 1 at the κ fit point
    (Γ = 3, H ≈ 30)."""
    return (H / 30.0) ** 0.4 * np.exp(-0.24 * (G - 3.0))


def gm_v7(G):
    """Most wall material a sharp landing gives back per cycle, in d (note 26): about the same at any depth, and
    largest at Γ = 3: G_max = k(Γ)/30 with k = max(0.5, 10 − 6|Γ − 3|) d². Fitted with the measured lag on 90
    sharp landings (2D and 3D). It replaces note 20's k(Γ)/H, which was fitted at H ≈ 15–36 and Γ ≤ 3 only."""
    return max(0.5, 10.0 - 6.0 * abs(G - 3.0)) / 30.0


def law_v7(G, om, muw, H, kn=5e5, dim=2, g=None):
    """Law v7 (note 26). Lag: law v4's, scaled by depth_factor(Γ, H). Landing: one capped give-back for every bed,
    G·(1 − exp(−lag/G)), with G = gm_v7(Γ)·f, where f = 1 for a sharp landing and falls to 0.1 for a spread one
    across the crossover: f = 0.1 + 0.9 / (1 + exp((X/X* − 1)/0.05)), X = H·ω/√kn, X* = 0.12 (2D), 0.09 (3D)."""
    g = gap_ratio(G) if g is None else g
    L = depth_factor(G, H) * kappa(muw) * g * G / om ** 2
    xx = H * om / np.sqrt(kn) / (0.12 if dim == 2 else 0.09)
    gm = gm_v7(G) * (0.1 + 0.9 / (1 + np.exp(min(50.0, (xx - 1) / 0.05))))
    return -(L - gm * (1 - np.exp(-L / gm)))


def lag_v8(G, om, muw, H, g=None):
    """Flight lag measured on the grains (note 27): 0.89·κ(μw)·g(Γ)·A·(H/30)^0.25, the same in 2D and 3D."""
    g = gap_ratio(G) if g is None else g
    return 0.89 * kappa(muw) * g * G / om ** 2 * (H / 30.0) ** 0.25


def giveback_v8(G, om, H):
    """Share of the lag a sharp landing gives back, measured on the grains (note 27): it falls with the bed's
    depth times the plate's peak speed, Q = H·A·ω (d·√(gd)): E = 1/(1 + (Q/29)^1.25), the same in 2D and 3D."""
    return 1.0 / (1.0 + (H * G / om / 29.0) ** 1.25)


def law_v8(G, om, muw, H, kn=5e5, dim=2, g=None, spread=0.0):
    """Law v8 (note 27): drift = −lag_v8 · (1 − E). E = giveback_v8 for a sharp landing (X = H·ω/√kn < X*,
    X* = 0.12 in 2D, 0.09 in 3D) and `spread` times that for a spread one, with a smooth step over ±5% of X*."""
    L = lag_v8(G, om, muw, H, g)
    xx = H * om / np.sqrt(kn) / (0.12 if dim == 2 else 0.09)
    f = spread + (1 - spread) / (1 + np.exp(min(50.0, (xx - 1) / 0.05)))
    return -L * (1 - f * giveback_v8(G, om, H))


def law_v2_safe(r):
    """Law v2 for a run prefix (measured depth), for comparison."""
    return float(WL.law_v2(WL.measured_inputs(r)))


def one(p):
    try:
        b = budget(p); m = load_meta(p); u, du = wall_drift(p); x = WL.measured_inputs(p)
    except Exception:
        return None
    return dict(name=os.path.relpath(p, os.path.join(ROOT, "runs")), G=b["G"], om=b["om"], muw=m["muw"],
                dim=int(m.get("dim", 2)), W=m["W"], H=b["H"], lag=b["lag"], bdrift=b["drift"], rest=b["rest"],
                drift=u, law_v2=float(WL.law_v2(x)))


def score(rows, key, tgt, sel):
    lr = np.array([np.log(r[key] / r[tgt]) for r in rows if sel(r) and r[tgt] < -0.02 and r[key] < 0])
    return "median ×%.2f, rms ×%.2f (n = %d)" % (np.exp(np.median(lr)), np.exp(np.sqrt(np.mean(lr ** 2))), len(lr))


def main():
    ps = sorted(q[:-6] for d in SETS for q in glob.glob(os.path.join(ROOT, "runs", d, "*.phase"))
                if "q_per" not in q and "/n_" not in q)          # periodic box; mw/n_* have no grain rotation
    with Pool(6) as P:
        rows = [r for r in P.map(one, ps) if r]
    gr = {G: gap_ratio(G) for G in sorted(set(r["G"] for r in rows))}
    print("gap_max / A of an inelastic bouncing bed:", "  ".join("Γ=%.1f: %.2f" % kv for kv in gr.items()))
    for r in rows:
        A = r["G"] / r["om"] ** 2; r["A"] = A; r["gap"] = gr[r["G"]] * A
        r["kappa"] = -r["lag"] / r["gap"]
        r["lag_v4"] = -kappa(r["muw"]) * r["gap"]
        r["law_v4"] = r["lag_v4"] * (1 - e_mid(r["H"], 23.0 if r["rest"] < 0.36 else 10.0))
        r["law_v4p"] = law_v4p(r["G"], r["om"], r["muw"], r["H"], gr[r["G"]])
    print("\nκ = lag / gap_max (Γ ≤ 4):")
    for mw in sorted(set(r["muw"] for r in rows)):
        k = sorted(r["kappa"] for r in rows if r["muw"] == mw and r["G"] <= 4)
        print("  μw = %.2f: median %.2f, range %.2f–%.2f (n = %d); model κ = %.2f" % (mw, np.median(k), k[0], k[-1], len(k), kappa(mw)))
    print("\nμw = 0.5, by run:")
    for r in sorted((r for r in rows if r["muw"] == 0.5), key=lambda r: (r["G"], r["om"], r["H"])):
        print("  %-18s Γ=%.1f ω=%.1f A=%.3f dim=%d W=%2.0f H=%3.0f | lag/A %.2f  gap/A %.2f  κ %.2f" % (
            r["name"], r["G"], r["om"], r["A"], r["dim"], r["W"], r["H"], -r["lag"] / r["A"], gr[r["G"]], r["kappa"]))
    print()
    for nm, sel in [("all runs, Γ ≤ 4", lambda r: r["G"] <= 4),
                    ("large amplitude (A ≥ 0.3 d), Γ ≤ 4", lambda r: r["G"] <= 4 and r["A"] >= 0.3),
                    ("small amplitude (A < 0.3 d)", lambda r: r["A"] < 0.3),
                    ("law v2's range (2 ≤ Γ ≤ 4, μw ≥ 0.35)", lambda r: 2 <= r["G"] <= 4 and r["muw"] >= 0.35)]:
        print(nm)
        print("  lag v4 / measured lag           ", score(rows, "lag_v4", "lag", sel))
        print("  law v4 / wall − centre drift    ", score(rows, "law_v4", "bdrift", sel))
        print("  law v4 / wall drift (tracked)   ", score(rows, "law_v4", "drift", sel))
        print("  law v4p / wall drift (tracked)  ", score(rows, "law_v4p", "drift", sel))
        print("  law v2 / wall drift (tracked)   ", score(rows, "law_v2", "drift", sel))
    json.dump(dict(gap_ratio=gr, runs=rows), open(os.path.join(ROOT, "results/flight_lag.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
