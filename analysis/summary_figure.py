#!/usr/bin/env python3
"""Six-panel summary figure for FINDINGS.md -> results/summary_figure.png"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from lib import load_meta, load_phase, load_log, wall_drift

fig, ax = plt.subplots(2, 4, figsize=(21, 9.5))

# (a) stiffness
kn = [5e3, 1e4, 2e4, 5e4, 1e5, 2e5, 5e5, 1e6]
names = ["k_5e3", "k_1e4", "k_2e4", "k_5e4", "k_1e5", "k_2e5", "k_5e5", "k_1e6"]
d = [wall_drift(f"runs/stiff/{n}") for n in names]
a = ax[0, 0]
a.errorbar(kn, [-x[0] for x in d], yerr=[x[1] for x in d], fmt="o-", label="μw = 0.5")
d0 = [wall_drift(f"runs/stiff/{n}") for n in ["k0_2e4", "k0_2e5", "k0_1e6"]]
a.errorbar([2e4, 2e5, 1e6], [-x[0] for x in d0], yerr=[x[1] for x in d0], fmt="s--", label="frictionless walls")
a.axvspan(1e6, 1e7, color="0.9", label="real glass beads")
a.set_xscale("log"); a.set_xlabel("contact stiffness kn [mg/d]"); a.set_ylabel("wall-layer drift down [d/cycle]")
a.set_title("(a) soft grains over-fluidise; converged for kn ≥ 5e5", fontsize=10); a.legend(fontsize=8)
a.axhline(0, color="k", lw=0.5)

# (b) knock-outs (soft regime, kn=2e4)
ko = json.load(open("results/knockout.json"))
a = ax[0, 1]
labels = ["0–60°\nlift-off", "60–120°", "120–180°", "180–240°", "240–300°\nlanding", "300–360°"]
vals = [r["Psi"] - 2.68 for r in sorted(ko, key=lambda r: r["name"])]
errs = [np.hypot(r["Psi_err"], 0.24) for r in sorted(ko, key=lambda r: r["name"])]
a.bar(range(6), vals, yerr=errs, color=["C3" if v < 0 else "C2" for v in vals])
a.set_xticks(range(6)); a.set_xticklabels(labels, fontsize=8)
a.axhline(0, color="k", lw=0.5)
a.set_ylabel("change in roll flux Ψ when wall friction is removed")
a.set_title("(b) friction during lift-off drives, during landing opposes\n(soft grains, kn = 2e4)", fontsize=10)

# (c) flight budget (stiff)
p = "runs/stiff/k_5e5"; m = load_meta(p); ph = load_phase(p, m)
NPH = m["NPH"]; dt = m["T"] / NPH; cnt = ph["cnt"][:, :1]
h = 14
F = (ph["FtL"] + ph["FtR"]) / cnt; nW = ph["NW"] / cnt
VW = ph["VW"] / np.maximum(ph["NW"], 1); VC = ph["VC"] / np.maximum(ph["NC"], 1)
acc = F[:, h] / np.maximum(nW[:, h], 1e-9); rel = VW[:, h] - VC[:, h]
kmin = int(np.argmin(VC[:, h])); order = [(kmin + s) % NPH for s in range(NPH)]
k0 = next(k for k in order if VC[k, h] > 0.1); idx = [(k0 + s) % NPH for s in range(NPH)]
phi = np.unwrap(((np.arange(NPH) + 0.5) / NPH * 2 * np.pi)[idx])
a = ax[0, 2]
a.plot(np.degrees(phi), rel[idx], "k-", label="measured lag of wall layer behind bulk")
a.plot(np.degrees(phi), (np.cumsum(acc[idx]) * dt) / 3.0, "r--", label="∫ wall friction dt / 3 grain masses (3 = fitted layer width)")
a.axhline(0, color="gray", lw=0.5)
a.set_xlabel("phase ωt [deg] (from lift-off)"); a.set_ylabel("velocity [√(gd)]")
a.set_title("(c) the lag is the time-integral of wall friction in flight;\nlanding resets it (stiff, y = 14 d)", fontsize=10)
a.legend(fontsize=8)

# (d) scaling law
S = json.load(open("results/scaling_law_v2.json"))
a = ax[1, 0]
for r in S["rows"]:
    ok = r["valid"]
    a.errorbar(-r["pred"], -r["u_wall"], yerr=r["u_wall_err"], fmt="o" if ok else "x", color="C0" if ok else "C3")
    a.annotate(r["name"][2:], (-r["pred"], -r["u_wall"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
lim = [0.01, 1.2]; a.plot(lim, lim, "k--", lw=0.8)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(lim); a.set_ylim(lim)
a.set_xlabel("law v2: c·N_f(H, Γ)·I_C(Γ)·g/ω²"); a.set_ylabel("measured drift [d/cycle]")
a.set_title("(d) drift law, N_f from note 06: blue = claimed domain\n(within 1.44×), red = outside it", fontsize=10)

# (e) wall friction threshold
rows = {r["name"]: r for r in S["rows"]}
a = ax[1, 1]
mws = [0.1, 0.25, 0.5, 1.0]; nm = ["s_mw0.1", "s_mw0.25", "s_ref", "s_mw1.0"]
a.errorbar(mws, [-rows[n]["u_wall"] for n in nm], yerr=[rows[n]["u_wall_err"] for n in nm], fmt="o-")
a.errorbar([0.0], [-wall_drift("runs/stiff/k0_1e6")[0]], yerr=[wall_drift("runs/stiff/k0_1e6")[1]], fmt="s", color="C1")
a.set_xlabel("wall friction μw (grain friction μ = 0.5)"); a.set_ylabel("wall-layer drift down [d/cycle]")
a.set_title("(e) threshold near the packing's own friction (~0.2)", fontsize=10)
a.axhline(0, color="k", lw=0.5)

# (f) intruders (stiff)
a = ax[1, 2]
for n, lab in [("j_D4", "D = 4 d, walls μw = 0.5"), ("j_D6", "D = 6 d, walls μw = 0.5"),
               ("j_D6_per", "D = 6 d, no walls (periodic)"), ("j_D6_mw0", "D = 6 d, frictionless walls")]:
    L = load_log(f"runs/intruder_stiff/{n}")
    a.plot(L[:, 0], L[:, 4], lw=1, label=lab)
a.set_xlabel("cycle"); a.set_ylabel("intruder height [d]")
a.set_title("(f) Brazil nut (stiff): D = 4 rides the rolls exactly;\nbig ones also rise without walls", fontsize=10)
a.legend(fontsize=8)
# (g) tilt
a = ax[0, 3]
tl = [(-3, "runs/tilt/t_in3"), (0, "runs/sweep/s_ref"), (5, "runs/tilt/t_out5"), (10, "runs/tilt/t_out10"),
      (20, "runs/tilt/t_out20"), (30, "runs/tilt/t_out30")]
dd = [wall_drift(q) for _, q in tl]
a.errorbar([t for t, _ in tl], [x[0] for x in dd], yerr=[x[1] for x in dd], fmt="o-")
a.axhline(0, color="k", lw=0.5)
a.set_xlabel("wall tilt [deg]  (− inward, + outward)"); a.set_ylabel("wall-layer drift [d/cycle]  (+ = up)")
a.set_title("(g) outward-sloping walls reverse the rolls (≥ ~15°)", fontsize=10)
# (h) Gamma dependence
a = ax[1, 3]
from bball import flight
Gs = np.linspace(1.05, 3.3, 60)
from scaling2_core import Nf_model
c = S["c"]
H = 29.3
Gs = np.linspace(1.05, 3.3, 80)
a.plot(Gs, [c * Nf_model(g, H, S) * flight(g)["I_C"] / 4 for g in Gs], "k-", label="law v2 (ω = 2, H = 29)")
gn = [("s_G1.5", 1.5), ("s_G2", 2), ("s_G2.5", 2.5), ("s_ref", 3), ("s_G4", 4), ("s_G5", 5)]
a.errorbar([g for _, g in gn], [-rows[n]["u_wall"] for n, _ in gn], yerr=[rows[n]["u_wall_err"] for n, _ in gn], fmt="o", label="simulation (sweep)")
on = [(1.2, "runs/stress/q_G1.2"), (1.3, "runs/stress/q_G1.3")]
ow = [wall_drift(q) for _, q in on]
a.errorbar([g for g, _ in on], [-x[0] for x in ow], yerr=[x[1] for x in ow], fmt="s", color="C1", label="near-onset runs")
a.set_yscale("log"); a.set_ylim(2e-3, 1)
a.axvline(3.3, color="0.6", ls=":", lw=1); a.text(3.35, 0.01, "period\ndoubling", fontsize=8)
a.set_xlabel("Γ = Aω²/g"); a.set_ylabel("wall-layer drift down [d/cycle]")
a.set_title("(h) no threshold: rolls fade smoothly at low Γ", fontsize=10); a.legend(fontsize=8)
fig.tight_layout()
fig.savefig("results/summary_figure.png", dpi=105)
print("ok")
