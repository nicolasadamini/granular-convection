#!/usr/bin/env python3
"""Wall-layer model (note 07): a thin layer of grains between the bulk and the wall.

The layer (mass m_L per wall grain, ~3 grains) moves with the bulk except for a lag w = V_layer - V_bulk:
    m_L dw/dt = F_wall + F_bond - eta_S sqrt(F_n) w
  F_wall : wall friction, size |F_t| and direction against the layer's own sliding on the wall,
           -|F_t| tanh((V_bulk + w)/v0): friction cannot drag the layer past the wall's velocity.
  F_bond : elastic-plastic bond to the bulk, -k s with |F_bond| <= mu_c F_n (s' = w).
  drag   : rate-dependent part of the packing's shear resistance, mu(I)-like (∝ sqrt(pressure) × rate).
The drift per cycle is the integral of w over one (periodic) cycle.

Two ways to drive it:
  measured  : V_bulk(phase), F_n(phase) and the wall force from the DEM (mid-bed, 20-80% of the depth),
              three variants (note 09): meas_raw (|F_t| with the layer's sliding direction everywhere),
              meas_in (that in flight, the signed measured force on the floor), meas_coul (Coulomb
              mu_eff F_n everywhere, no measured F_t). None is consistent across runs: the measured wall
              force on the floor is mostly static.
  predicted : rigid inelastic bouncing ball for V_bulk (flight) and contact, law v2 for F_n in flight,
              lithostatic F_n in contact, |F_t| = mu_eff(mu_w) F_n (rolling cap, note 08). No DEM input
              except the depth H.
Constants (note 08): m_L = 3 (layer width, notes 04/06); mu_c = 0.1 (wall friction at which the drift
starts, runs/mw); mus = 0.744 (rolling cap, measured friction use in flight, runs/mw); eta_S = 2 (set
on the two Γ = 3 reference runs); k = 200, v0 = 0.02 (numerical, results insensitive).
Note 07 used mu_c = 0.2, eta_S = 1 and no rolling cap.
usage: wall_layer.py   (all runs in runs/stress and runs/sweep; writes results/wall_layer.{json,png})
"""
import math
import glob, json, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta, load_phase, roll_flux, wall_drift
from bball import flight
from scaling2_core import Nf_model

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = json.load(open(os.path.join(ROOT, "results/scaling_law_v2.json")))
PAR = dict(mL=3.0, muc=0.1, etaS=2.0, k=200.0, v0=0.02, mus=0.744)


def measured_inputs(r):
    m = load_meta(r); ph = load_phase(r, m)
    cnt = ph["cnt"][:, :1]
    h = 2 * roll_flux(r)["com"]; hs = slice(int(.2 * h), int(.8 * h))
    with np.errstate(invalid="ignore", divide="ignore"):
        VW = np.nansum(ph["VW"][:, hs], 1) / np.nansum(ph["NW"][:, hs], 1)
        VC = np.nansum(ph["VC"][:, hs], 1) / np.nansum(ph["NC"][:, hs], 1)
    nw = np.maximum((ph["NW"] / cnt)[:, hs].sum(1), 1e-9)
    Ft = ((ph["FtL"] + ph["FtR"]) / cnt)[:, hs].sum(1) / nw
    Fn = (ph["FnW"] / cnt)[:, hs].sum(1) / nw
    rel = np.nan_to_num(VW - VC)
    mass = np.sum(m["radii"] ** 2 * 4); fly = ph["floor"][:, 0] / cnt[:, 0] / mass < 0.05
    return dict(name=os.path.basename(r), G=m["Gamma"], om=m["omega"], muw=m["muw"], mu=m["mu"], T=m["T"], H=h,
                VC=np.nan_to_num(VC), Fn=Fn, At=np.abs(Ft), Ft=Ft, fly=fly, u=float(np.mean(rel) * m["T"]))


def coulomb_measured(x):
    """Measured bulk motion and wall pressure; friction from Coulomb with the rolling cap (no measured F_t)."""
    return dict(x, At=mu_eff(x["muw"]) * x["Fn"])


def flight_only(x):
    """Measured inputs, with the wall force on the floor applied as measured (signed). On the floor the
    wall contacts mostly stick: the force there is static friction carried by the jammed bed (the
    landing kick, note 09), and its direction is not that of the layer's sliding."""
    return dict(x, Fs=np.where(x["fly"], np.nan, x["Ft"]))


def predicted_inputs(x, NPH=48):
    """Rigid inelastic bouncing ball + law v2; only Γ, ω, μw and the depth H are used."""
    G, om, H = x["G"], x["om"], x["H"]
    f = flight(G); phi = (np.arange(NPH) + 0.5) / NPH * 2 * np.pi
    p0, pL = f["phi0"], f["phiL"]
    VC = np.zeros(NPH); fl = np.zeros(NPH, bool)
    for i, p in enumerate(phi):
        for k in (0, 1, 2):
            pp = p + 2 * np.pi * k
            if p0 <= pp <= pL and pp < p0 + 2 * np.pi:
                j = min(np.searchsorted(f["ph"], pp), len(f["u"]) - 1)
                VC[i] = f["u"][j] / om; fl[i] = True; break
    Nf = Nf_model(G, H, S)
    Fn = np.where(fl, Nf, S["kappa"] * S["rho"] * H / 2 * np.maximum(1 - G * np.sin(phi), 0))
    return dict(x, VC=VC, Fn=Fn, At=mu_eff(x["muw"]) * Fn, fly=fl)


def mu_eff(muw):
    """Usable wall friction (note 08): equal to mu_w while wall contacts slide, capped at mus once
    wall grains roll instead. Shape measured in flight, |F_t|/F_n = 0.457 tanh(0.614 mu_w / 0.457)
    for mu_w = 0.1-1.5; normalised to slope 1 so that mu_eff -> mu_w at small mu_w (mus = 0.457/0.614).
    PAR['mus'] = 0: plain mu_w."""
    r = PAR.get("mus", 0.0)
    return r * np.tanh(muw / r) if r > 0 else muw


def spin_step(q0, Vl, At, R, ms, v0, dt):
    """Implicit step of the wall grains' spin, as a rolling velocity q (q = V: rolling without slip).
    ms dq/dt = At tanh((Vl - q)/v0) - R tanh(q/v0): wall friction spins the grain toward rolling,
    its neighbours resist the spin with up to R. The left side is increasing in q: bisection."""
    lo, hi = min(q0, Vl, 0.0) - 1.0, max(q0, Vl, 0.0) + 1.0
    g = lambda q: ms * (q - q0) / dt - At * math.tanh((Vl - q) / v0) + R * math.tanh(q / v0)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0: hi = mid
        else: lo = mid
    return 0.5 * (lo + hi)


def drift(x, mL, muc, etaS, k, v0, ms=0.0, mur=0.45, sub=50, cycles=6, **_):
    """ms > 0 adds the spin of the wall grains (note 11): ms = I/r^2 per wall grain (0.5 for a disk),
    neighbours resist the spin with up to mur*F_n. Use it with mus=0 (no fitted rolling cap)."""
    NPH = len(x["Fn"]); n = NPH * sub; dt = x["T"] / n
    f = (np.arange(n) + 0.5) / n; ph = (np.arange(NPH) + 0.5) / NPH
    it = lambda y: np.interp(f, np.r_[ph - 1, ph, ph + 1], np.r_[y, y, y])
    Fn, At, VC = it(x["Fn"]), it(x["At"]), it(x["VC"])
    Fs = it(x["Fs"]) if "Fs" in x else np.full(n, np.nan)   # prescribed signed force (nan: Coulomb)
    sq = np.sqrt(np.maximum(Fn, 0))
    capf = muc * Fn
    eta = etaS * sq
    R = mur * np.maximum(Fn, 0)
    w = s = q = 0.0
    for c in range(cycles):
        disp = 0.0
        for j in range(n):
            if ms > 0:
                q = spin_step(q, VC[j] + w, At[j], R[j], ms, v0, dt)
            Ft = Fs[j] if Fs[j] == Fs[j] else -At[j] * np.tanh((VC[j] + w - q) / v0)
            Fc = -k * s; cap = capf[j]
            if abs(Fc) > cap:
                Fc = np.copysign(cap, Fc); s = -Fc / k
            w += (Ft + Fc - eta[j] * w) / mL * dt
            s += w * dt; disp += w * dt
    return disp


def law_v2(x):
    return -S["c"] * Nf_model(x["G"], x["H"], S) * flight(x["G"])["I_C"] / x["om"] ** 2


def _set_par(p):
    PAR.update(p)


def one(r):
    x = measured_inputs(r)
    return dict(name=x["name"], G=x["G"], om=x["om"], muw=x["muw"], H=x["H"], u=x["u"],
                meas_in=drift(flight_only(x), **PAR), meas_raw=drift(x, **PAR), meas_coul=drift(coulomb_measured(x), **PAR), pred_in=drift(predicted_inputs(x), **PAR), law=law_v2(x))


def score(rows, key, sel=lambda d: True):
    u = np.array([d["u"] for d in rows if sel(d)]); p = np.array([d[key] for d in rows if sel(d)])
    ok = np.abs(u) > 0.02; g = ok & (np.sign(p) == np.sign(u))
    lr = np.log(np.abs(p[g] / u[g]))
    return np.exp(np.sqrt(np.mean(lr ** 2))), np.exp(lr.mean()), int(g.sum()), int(ok.sum())


def main():
    save = True
    for a in sys.argv[1:]:          # optional overrides, e.g. etaS=1.5 (not saved)
        k, v = a.split("="); PAR[k] = float(v); save = False
    runs =[p[:-6] for p in sorted(glob.glob(os.path.join(ROOT, "runs/stress/q_*.phase"))) +
            sorted(glob.glob(os.path.join(ROOT, "runs/sweep/s_*.phase"))) +
            sorted(glob.glob(os.path.join(ROOT, "runs/mw/m_*.phase")))
            if "q_per" not in p and "q_mw0" not in p]
    with Pool(8, initializer=_set_par, initargs=(dict(PAR),)) as P:
        rows = P.map(one, runs)
    print(f"{'run':9s} {'Γ':>4s} {'ω':>3s} {'μw':>4s} {'H':>5s} {'DEM':>7s} | {'meas.in':>7s} {'pred.in':>7s} {'law v2':>7s}")
    for d in rows:
        print(f"{d['name']:9s} {d['G']:4.1f} {d['om']:3.1f} {d['muw']:4.2f} {d['H']:5.1f} {d['u']:+7.3f} | "
              f"{d['meas_in']:+7.3f} {d['pred_in']:+7.3f} {d['law']:+7.3f}")
    subsets = [("all", lambda d: True), ("Γ ≤ 2", lambda d: d["G"] <= 2), ("Γ ≥ 3.5", lambda d: d["G"] >= 3.5),
               ("Γ = 3 other", lambda d: d["G"] == 3)]
    summary = {}
    for key in ("meas_raw", "meas_in", "meas_coul", "pred_in", "law"):
        for nm, sel in subsets:
            a, b, g, n = score(rows, key, sel)
            summary[f"{key} {nm}"] = dict(rms=a, mean=b, sign=g, n=n)
            print(f"{key:8s} {nm:12s} rms ×{a:.2f}  mean ×{b:.2f}  sign {g}/{n}")
    if not save:
        return
    json.dump(dict(params=PAR, rows=rows, summary=summary), open(os.path.join(ROOT, "results/wall_layer.json"), "w"), indent=1)

    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    u = np.array([-d["u"] for d in rows]); G = np.array([d["G"] for d in rows])
    for a, key, title in ((ax[0], "meas_in", "wall-layer model, measured bulk motion and forces"),
                          (ax[1], "pred_in", "wall-layer model, predicted inputs (no DEM data)")):
        p = np.array([-d[key] for d in rows]); l = np.array([-d["law"] for d in rows])
        if key == "pred_in":
            a.scatter(u, np.clip(l, 1e-3, None), marker="x", c="0.6", label="law v2 (rigid memory kernel)")
        sc = a.scatter(u, np.clip(p, 1e-3, None), c=G, cmap="viridis", s=35, label="wall-layer model")
        for d, x, y in zip(rows, u, p):
            if d["G"] != 3 or d["muw"] != 0.5 or d["om"] != 2:
                a.annotate(d["name"][2:], (x, max(y, 1e-3)), fontsize=6, alpha=0.7)
        lim = [3e-3, 1.5]; a.plot(lim, lim, "k-", lw=0.8); a.plot(lim, [2 * v for v in lim], "k:", lw=0.6)
        a.plot(lim, [v / 2 for v in lim], "k:", lw=0.6)
        a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(lim); a.set_ylim(lim)
        a.set_xlabel("measured downward wall drift [d/cycle]"); a.set_title(title, fontsize=9); a.legend(fontsize=7)
    ax[0].set_ylabel("predicted downward drift [d/cycle]"); plt.colorbar(sc, ax=ax[:2], label="Γ")
    mw = sorted([d for d in rows if d["G"] == 3 and d["om"] == 2 and abs(d["H"] - 29.4) < 1.5 and
                 (d["name"].startswith("m_") or d["name"] in ("s_ref", "s_mw0.1", "s_mw0.25", "s_mw1.0"))],
                key=lambda d: d["muw"])
    m = np.array([d["muw"] for d in mw])
    src = {os.path.basename(r): r for r in runs}
    ax[2].plot(m, [-d["u"] for d in mw], "ko-", label="DEM, phase-averaged ∫(V_wall − V_bulk)")
    ax[2].errorbar(m, [-wall_drift(src[d["name"]])[0] for d in mw], [wall_drift(src[d["name"]])[1] for d in mw],
                   fmt="o", mfc="none", c="k", label="DEM, tracked wall grains")
    ax[2].plot(m, [-d["pred_in"] for d in mw], "s-", c="C2", label="wall-layer model, predicted inputs")
    ax[2].plot(m, [-d["meas_in"] for d in mw], "^--", c="C1", ms=4, label="wall-layer model, measured inputs")
    ax[2].plot(m, [-d["law"] for d in mw], "x:", c="0.5", label="law v2 (no μw)")
    ax[2].set_xlabel("wall friction μw (Γ = 3, ω = 2)"); ax[2].set_ylabel("downward wall drift [d/cycle]")
    ax[2].set_title("wall friction: rolling caps the usable friction", fontsize=9); ax[2].legend(fontsize=7)
    fig.savefig(os.path.join(ROOT, "results/wall_layer.png"), dpi=110, bbox_inches="tight")


if __name__ == "__main__":
    main()
