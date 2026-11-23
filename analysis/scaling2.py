#!/usr/bin/env python3
"""Scaling law v2: locked flight stress from the breathing budget (note 06), tested on the sweep.

  N_f    = kappa * rho * g * H * F(Gamma),   F(Gamma) = F_inf * exp(-J_qs(Gamma) / j)
  J_qs   = 1 - u_land(Gamma) / (2 pi)   share of the cycle's weight impulse the floor delivers
           quasi-statically after the impact (rigid inelastic bouncing ball; 0 when the bed
           relaunches at once, Gamma > 3.3)
  u_wall = - c * N_f * I_C(Gamma) / omega^2

F_inf, j fitted on the flight stress sigma_fl/(rho g H) of the Gamma series of the stress runs
(runs/stress, Gamma = 2..4, omega = 2); kappa = median N_f / sigma_fl over all stress runs; rho = median
bulk density. None of these use the sweep. c from the sweep reference run, as in v1.
"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
sys.path.insert(0, os.path.dirname(__file__))
from lib import roll_flux
from bball import flight


def J_qs(G):
    f = flight(G)
    if f is None:
        return 1.0
    if not f["period1"]:
        return 0.0
    return float(np.clip(1 + f["u_land"] / (2 * np.pi), 0, 1))


B = json.load(open("results/breathing.json"))
kappa = float(np.median([b["N_f"] / b["sigma_fl"] for b in B]))
rho = float(np.median([b["rho"] for b in B]))
fit = [b for b in B if b["omega"] == 2 and 2 <= b["Gamma"] <= 4 and abs(b["H"] - 29.5) < 2 and b["name"] not in ("q_W40", "q_mw0", "q_e95", "q_W10")]
Gs = np.array([b["Gamma"] for b in fit]); Fs = np.array([b["sigma_fl"] / (b["rho"] * b["H"]) for b in fit])
Js = np.array([J_qs(g) for g in Gs])
(F_inf, j), _ = curve_fit(lambda J, a, b: a * np.exp(-J / b), Js, Fs, p0=[0.07, 0.25])
F = lambda G: F_inf * np.exp(-J_qs(G) / j)
print(f"kappa = {kappa:.2f}, rho = {rho:.3f}, F_inf = {F_inf:.4f}, j = {j:.3f}   (fit on {', '.join(b['name'] for b in fit)})")
print("stress runs: sigma_fl/(rho g H) measured vs F(Gamma)")
for b in B:
    print(f"   {b['name']:8s} Γ={b['Gamma']:3.1f} ω={b['omega']:3.1f} H={b['H']:4.1f}  meas {b['sigma_fl']/(b['rho']*b['H']):.4f}  F {F(b['Gamma']):.4f}  "
          f"N_f meas {b['N_f']:.2f} pred {kappa*rho*b['H']*F(b['Gamma']):.2f}")

rows = json.load(open("results/sweep_slip.json"))
for r in rows:
    r["H"] = 2 * roll_flux(os.path.join("runs/sweep", r["name"]))["com"]
    fl = flight(r["Gamma"])
    r["zmax"] = fl["zmax"] / r["omega"] ** 2
    r["valid"] = (r["Gamma"] <= 3.3) and (r["zmax"] >= 1.5) and (r["muw"] >= 0.25) and (r["mu"] == 0.5)
    r["Nf_pred"] = kappa * rho * r["H"] * F(r["Gamma"])
    r["model"] = -r["Nf_pred"] * fl["I_C"] / r["omega"] ** 2
ref = next(r for r in rows if r["name"] == "s_ref")
c = ref["u_wall"] / ref["model"]
print(f"c = {c:.4f}")
print(f"{'run':10s} {'valid':>5s} {'N_f':>5s} {'N_pred':>6s} {'u_wall':>7s} {'model':>7s} {'ratio':>6s}")
for r in rows:
    r["pred"] = c * r["model"]
    print(f"{r['name']:10s} {str(r['valid']):>5s} {r['N_f']:5.2f} {r['Nf_pred']:6.2f} {r['u_wall']:7.3f} {r['pred']:7.3f} {r['u_wall']/r['pred']:6.2f}")
v = [r for r in rows if r["valid"] and r["name"] != "s_ref"]
lr = np.log(np.array([r["u_wall"] / r["pred"] for r in v]))
ln = np.log(np.array([r["N_f"] / r["Nf_pred"] for r in rows if r["muw"] >= 0.25 and r["mu"] == 0.5]))
print(f"N_f, all sweep runs with mu_w>=0.25, mu=0.5: rms factor {np.exp(np.sqrt(np.mean(ln**2))):.2f}, max {np.exp(np.max(np.abs(ln))):.2f}")
print(f"u_wall, valid domain ({len(v)} runs excl. ref): rms factor {np.exp(np.sqrt(np.mean(lr**2))):.2f}, max {np.exp(np.max(np.abs(lr))):.2f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
GG = np.linspace(1.05, 5, 300)
ax[0].plot(GG, [F(g) for g in GG], "k-", lw=1, label="F(Γ) = F∞·exp(−J_qs/j)")
ax[0].plot(GG, [max(0, 0.036 * (g - 1.31)) / (kappa * rho) for g in GG], "k:", lw=1, label="old linear fit (v1)")
for b in B:
    mk = "o" if b["omega"] == 2 else "s"
    ax[0].plot(b["Gamma"], b["sigma_fl"] / (b["rho"] * b["H"]), mk, color="C0" if b in fit else "C1")
for r in rows:
    if r["muw"] >= 0.25 and r["mu"] == 0.5:
        ax[0].plot(r["Gamma"], r["N_f"] / (kappa * rho * r["H"]), "x", color="C2")
ax[0].set_xlabel("Γ"); ax[0].set_ylabel("in-flight stress / (ρ g H)")
ax[0].set_title("blue: fit (stress runs ω=2); orange: other stress runs; green x: sweep N_f/κρH", fontsize=8)
ax[0].legend(fontsize=8)
for r in rows:
    ax[1].errorbar(-r["pred"], -r["u_wall"], yerr=r["u_wall_err"], fmt="o" if r["valid"] else "x", color="C0" if r["valid"] else "C3")
    ax[1].annotate(r["name"][2:], (-r["pred"], -r["u_wall"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
lim = [0.005, 1]
ax[1].plot(lim, lim, "k--", lw=0.8); ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlim(lim); ax[1].set_ylim(lim)
ax[1].set_xlabel("model v2 [d/cycle]"); ax[1].set_ylabel("measured wall-layer drift [d/cycle]")
ax[1].set_title("drift law with derived N_f (o = validity domain)", fontsize=9)
fig.tight_layout(); fig.savefig("results/scaling_law_v2.png", dpi=110)
json.dump(dict(kappa=kappa, rho=rho, F_inf=F_inf, j=j, c=c, rows=rows), open("results/scaling_law_v2.json", "w"), indent=1, default=float)
