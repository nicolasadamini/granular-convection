#!/usr/bin/env python3
"""Shear across the half-width (note 10): rows of grains from the wall to the centre.

Replaces the single 3-grain wall layer of notes 07-08. Rows i = 0 (touching the wall) .. n-1, each one
grain wide; row n is the bulk (centre), which moves with the measured or predicted bulk velocity V_C.
In the bulk's frame, the velocity u_i of row i relative to the bulk obeys
    m du_i/dt = T_{i,i+1} - T_{i-1,i}        (T_{-1,0} = -F_wall)
  T between neighbouring rows: elastic-plastic (stiffness k, capped at mu_c * P) plus a rate part
      eta_S * sqrt(P) * (u_{i+1} - u_i)   (mu(I)-like: static friction plus drag ∝ sqrt(pressure));
  F_wall on row 0: Cundall-Strack contact with the wall (tangential spring kt, capped at mu_eff(mu_w) F_n),
      so the row can stick to the wall (moving with the box) or slide.
Pressure P = F_n (wall normal force per wall grain; sigma_xx ≈ N, note 06).
The drift is the mean displacement of row 0 (the grains within 1 d of the wall, as measured) per cycle.
usage: shear_band.py [key=value ...]
"""
import glob, json, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL

ROOT = WL.ROOT
PAR = dict(n=10, muc=0.1, etaS=2.0, k=200.0, kt=200.0, mus=0.744, m=1.0)


def mu_eff(muw, mus):
    return mus * np.tanh(muw / mus) if mus > 0 else muw


def drift(x, n, muc, etaS, k, kt, mus, m, sub=50, cycles=6, profile=False):
    NPH = len(x["Fn"]); N = NPH * sub; dt = x["T"] / N
    f = (np.arange(N) + 0.5) / N; ph = (np.arange(NPH) + 0.5) / NPH
    it = lambda y: np.interp(f, np.r_[ph - 1, ph, ph + 1], np.r_[y, y, y])
    Fn, VC = np.maximum(it(x["Fn"]), 0), it(x["VC"])
    capw = it(x["capw"]) if "capw" in x else mu_eff(x["muw"], mus) * Fn
    capc = muc * Fn; eta = etaS * np.sqrt(Fn)
    u = np.zeros(n + 1)           # u[n] = 0: the bulk
    s = np.zeros(n)               # elastic shear between row i and i+1
    xw = 0.0                      # wall contact spring
    # stability: explicit step on the stiff springs; sub-step if needed
    nsub = max(1, int(np.ceil(dt * np.sqrt(max(k, kt) * 4 / m) / 0.5)))
    h = dt / nsub
    U = np.zeros((NPH, n)) if profile else None
    for c in range(cycles):
        disp = 0.0
        for j in range(N):
            for _ in range(nsub):
                T = -k * s                                   # force on row i from row i+1 (static part)
                over = np.abs(T) > capc[j]
                if over.any():
                    T[over] = np.sign(T[over]) * capc[j]; s[over] = -T[over] / k
                T = T + eta[j] * (u[1:] - u[:-1])
                Fw = -kt * xw
                if abs(Fw) > capw[j]:
                    Fw = np.copysign(capw[j], Fw); xw = -Fw / kt
                F = np.empty(n)
                F[:] = T
                F[1:] -= T[:-1]
                F[0] += Fw
                u[:n] += F / m * h
                s += (u[:-1] - u[1:]) * h                    # s > 0 when row i has moved up relative to i+1
                xw += (VC[j] + u[0]) * h                     # row 0 velocity relative to the wall (box)
            disp += u[0] * dt
            if profile and c == cycles - 1:
                U[j // sub] += u[:n] / sub
    return (disp, U) if profile else disp


def landing_cap(x, cap=0.05, Fland=8.0):
    """Measured inputs with the wall friction capped at cap*F_n wherever the wall pressure exceeds Fland
    (the landing). At landing most of the wall force sits on contacts that do not slide: grains rolling
    down the wall or already at rest (note 10, wall_contacts.py), which hold back nothing."""
    mu = np.where(x["Fn"] > Fland, cap, mu_eff(x["muw"], PAR["mus"]))
    return dict(x, capw=mu * x["Fn"])


def one(r, par=None):
    par = dict(par or PAR)
    x = WL.measured_inputs(r)
    return dict(name=x["name"], G=x["G"], om=x["om"], muw=x["muw"], H=x["H"], u=x["u"],
                meas_in=drift(x, **par), meas_cap=drift(landing_cap(x), **par),
                pred_in=drift(WL.predicted_inputs(x), **par), law=WL.law_v2(x))


def _one(a):
    return one(*a)


def runs():
    return [p[:-6] for p in sorted(glob.glob(os.path.join(ROOT, "runs/stress/q_*.phase"))) +
            sorted(glob.glob(os.path.join(ROOT, "runs/sweep/s_*.phase"))) +
            sorted(glob.glob(os.path.join(ROOT, "runs/mw/m_*.phase")))
            if "q_per" not in p and "q_mw0" not in p]


def main():
    par = dict(PAR)
    for a in sys.argv[1:]:
        kk, v = a.split("="); par[kk] = float(v) if kk != "n" else int(v)
    WL.PAR["mus"] = par["mus"]
    with Pool(8) as P:
        rows = P.map(_one, [(r, par) for r in runs()])
    print(json.dumps(par))
    print("run        Γ    ω   μw    H     DEM    | meas    meas+cap pred    law v2")
    for d in rows:
        print(f"{d['name']:9s} {d['G']:4.1f} {d['om']:3.1f} {d['muw']:4.2f} {d['H']:5.1f} {d['u']:+7.3f} | "
              f"{d['meas_in']:+7.3f} {d['meas_cap']:+7.3f} {d['pred_in']:+7.3f} {d['law']:+7.3f}")
    for key in ("meas_in", "meas_cap", "pred_in", "law"):
        for nm, sel in [("all", lambda d: True), ("Γ ≤ 2", lambda d: d["G"] <= 2), ("Γ ≥ 3.5", lambda d: d["G"] >= 3.5),
                        ("Γ = 3", lambda d: d["G"] == 3)]:
            print(f"{key:8s} {nm:6s} rms ×%.2f mean ×%.2f sign %d/%d" % WL.score(rows, key, sel))


if __name__ == "__main__":
    main()
