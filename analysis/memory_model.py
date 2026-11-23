#!/usr/bin/env python3
"""'Memory until landing' model of wall-driven convection, tested against DEM runs.

Claim: a vertical wall force f(t, y) on the wall grains at height y shifts them relative to the
bulk by f * M / m_eff, where M = time remaining until the material at height y next lands
(its relative velocity is erased by the compaction front). Forces applied while the material
is jammed (between landing and lift-off) do not shift it (M = 0).

Per-cycle wall slip predicted:  S(y) = sum_phase f(phase, y) * M(phase, y) * dt
(units: force * time^2 = mass * length; dividing by an effective layer mass gives a length).

We compare S integrated over the upper bed with the measured convection flux Psi across runs
with very different force histories (knock-outs, gated friction, stiffness, wall friction).
usage: memory_model.py RUN [RUN...] [--json out]
"""
import argparse, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from lib import load_meta, load_phase, roll_flux


def landing_liftoff(VC, frac=0.15):
    """For each height column, phase indices of landing (relative velocity erased after the
    falling stage) and lift-off (start of the rising stage)."""
    NPH, NY = VC.shape
    land = np.full(NY, -1)
    lift = np.full(NY, -1)
    for h in range(NY):
        v = VC[:, h]
        if not np.all(np.isfinite(v)):
            continue
        vmin, vmax = v.min(), v.max()
        kmin = int(np.argmin(v))
        # landing: first phase after the minimum where v > frac*vmin (i.e. nearly stopped)
        for s in range(1, NPH):
            k = (kmin + s) % NPH
            if v[k] > frac * vmin:
                land[h] = k
                break
        # lift-off: first phase after landing where v > frac*vmax
        if land[h] >= 0:
            for s in range(1, NPH):
                k = (land[h] + s) % NPH
                if v[k] > frac * vmax:
                    lift[h] = k
                    break
    return land, lift


def memory_kernel(VC, T, jammed_zero=True, frac=0.15):
    NPH, NY = VC.shape
    land, lift = landing_liftoff(VC, frac)
    M = np.zeros((NPH, NY))
    dt = T / NPH
    for h in range(NY):
        if land[h] < 0:
            continue
        for k in range(NPH):
            steps_to_land = (land[h] - k) % NPH
            # jammed interval: from landing to lift-off
            in_jam = ((k - land[h]) % NPH) < ((lift[h] - land[h]) % NPH) if lift[h] >= 0 else False
            M[k, h] = 0.0 if (in_jam and jammed_zero) else (steps_to_land + 0.5) * dt
    return M, land, lift


def analyse(p, jammed_zero=True, frac=0.15):
    m = load_meta(p)
    ph = load_phase(p, m)
    cnt = ph["cnt"][:, :1]
    F = (ph["FtL"] + ph["FtR"]) / cnt  # mean vertical wall force on grains (both walls)
    with np.errstate(invalid="ignore", divide="ignore"):
        VC = ph["VC"] / ph["NC"]
    rf = roll_flux(p)
    h = 2 * rf["com"]
    NY = int(min(h, F.shape[1]))
    VCs = np.nan_to_num(VC[:, :NY])
    M, land, lift = memory_kernel(VCs, m["T"], jammed_zero, frac)
    dt = m["T"] / m["NPH"]
    S = (F[:, :NY] * M).sum(0) * dt  # per height bin, both walls
    Fbar = F[:, :NY].sum(0) * dt  # plain cycle impulse
    up = slice(int(0.35 * h), NY)
    return dict(name=os.path.basename(p), Psi=float(rf["Psi"]), Psi_err=float(rf["Psi_err"]),
                S_up=float(S[up].sum()), S_all=float(S.sum()), Imp_up=float(Fbar[up].sum()),
                muw=m["muw"], kn=m["kn"], S=S.tolist(), land=land.tolist(), lift=lift.tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--json")
    ap.add_argument("--psi0", type=float, default=None, help="flat-wall baseline to subtract")
    ap.add_argument("--nojam", action="store_true", help="do not zero memory during jammed phase")
    a = ap.parse_args()
    rows = [analyse(p, jammed_zero=not a.nojam) for p in a.runs]
    print(f"{'run':16s} {'Psi':>6s} {'±':>5s} {'S_up':>9s} {'S_all':>9s} {'Impulse_up':>10s}")
    for r in rows:
        print(f"{r['name']:16s} {r['Psi']:6.2f} {r['Psi_err']:5.2f} {r['S_up']:9.2f} {r['S_all']:9.2f} {r['Imp_up']:10.2f}")
    P = np.array([r["Psi"] for r in rows]); E = np.array([r["Psi_err"] for r in rows])
    for key in ("S_up", "S_all", "Imp_up"):
        X = np.array([r[key] for r in rows])
        A = np.vstack([np.ones_like(X), X]).T
        coef, *_ = np.linalg.lstsq(A / E[:, None], P / E, rcond=None)
        pred = A @ coef
        chi2 = np.sum(((P - pred) / E) ** 2)
        r = np.corrcoef(X, P)[0, 1]
        print(f"fit Psi = a + b*{key}: a={coef[0]:.2f} b={coef[1]:.4f}  corr={r:+.2f}  chi2/dof={chi2/(len(P)-2):.2f}")
    if a.json:
        json.dump(rows, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
