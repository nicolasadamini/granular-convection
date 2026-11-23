#!/usr/bin/env python3
"""Closed-form scaling law for the wall-layer drift, tested on the stiff sweep.

  N_f   = k * H * (Gamma - Gamma0)                  (locked lateral stress during flight, per wall grain)
  u_wall = - c * N_f * I_C(Gamma) / omega^2          (flight memory, rigid bouncing-ball kinematics)

k, Gamma0 fitted on the measured N_f of the Gamma and depth series; c from the reference run.
Validity domain claimed in advance: Gamma <= 3.3 (period-1 flight), flight gap z_max = 7.1 g/omega^2
(at Gamma=3) >= ~1.5 d (omega <= 2.2), mu_w above the slip threshold (>= 0.25), mu = 0.5.
"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from lib import roll_flux
from bball import flight

rows = json.load(open("results/sweep_slip.json"))
for r in rows:
    r["H"] = 2 * roll_flux(os.path.join("runs/sweep", r["name"]))["com"]
    fl = flight(r["Gamma"])
    r["zmax"] = fl["zmax"] / r["omega"] ** 2
    r["valid"] = (r["Gamma"] <= 3.3) and (r["zmax"] >= 1.5) and (r["muw"] >= 0.25) and (r["mu"] == 0.5)

# fit N_f = k H (Gamma - G0) on runs that vary Gamma or depth only (mu_w = 0.5, mu = 0.5, e = 0.8, omega = 2)
fitset = [r for r in rows if r["muw"] == 0.5 and r["mu"] == 0.5 and r["e"] == 0.8 and r["omega"] == 2 and r["Gamma"] <= 4]
X = np.array([[r["H"] * r["Gamma"], -r["H"]] for r in fitset]); Y = np.array([r["N_f"] for r in fitset])
(k, kG0), *_ = np.linalg.lstsq(X, Y, rcond=None)
G0 = kG0 / k
print(f"N_f fit: k = {k:.4f}, Gamma0 = {G0:.2f}   (runs: {', '.join(r['name'] for r in fitset)})")
for r in fitset:
    print(f"   {r['name']:10s} H={r['H']:5.1f} N_f={r['N_f']:5.2f}  fit={k*r['H']*(r['Gamma']-G0):5.2f}")
ref = next(r for r in rows if r["name"] == "s_ref")
def model(r):
    Nf = k * r["H"] * max(r["Gamma"] - G0, 0)
    return -Nf * flight(r["Gamma"])["I_C"] / r["omega"] ** 2
c = ref["u_wall"] / model(ref)
print(f"c = {c:.4f}")
print(f"{'run':10s} {'valid':>5s} {'u_wall':>7s} {'model':>7s} {'ratio':>6s}")
for r in rows:
    r["pred"] = c * model(r)
    print(f"{r['name']:10s} {str(r['valid']):>5s} {r['u_wall']:7.3f} {r['pred']:7.3f} {r['u_wall']/r['pred'] if r['pred'] else np.nan:6.2f}")
v = [r for r in rows if r["valid"] and r["name"] != "s_ref"]
lr = np.log(np.array([r["u_wall"] / r["pred"] for r in v]))
print(f"valid domain ({len(v)} runs excl. ref): rms log-error {np.sqrt(np.mean(lr**2)):.2f} (factor {np.exp(np.sqrt(np.mean(lr**2))):.2f}), "
      f"max factor {np.exp(np.max(np.abs(lr))):.2f}")
fig, ax = plt.subplots(figsize=(5.5, 5))
for r in rows:
    ax.errorbar(-r["pred"], -r["u_wall"], yerr=r["u_wall_err"], fmt="o" if r["valid"] else "x",
                color="C0" if r["valid"] else "C3")
    ax.annotate(r["name"][2:], (-r["pred"], -r["u_wall"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
lim = [0.005, 1]
ax.plot(lim, lim, "k--", lw=0.8)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel("model: c·k·H·(Γ−Γ₀)·I_C(Γ)/ω²  [d/cycle]"); ax.set_ylabel("measured wall-layer drift [d/cycle]")
ax.set_title("stiff grains (kn=5e5); o = inside claimed validity domain", fontsize=9)
fig.tight_layout(); fig.savefig("results/scaling_law.png", dpi=110)
json.dump(dict(k=k, G0=G0, c=c, rows=rows), open("results/scaling_law.json", "w"), indent=1, default=float)
