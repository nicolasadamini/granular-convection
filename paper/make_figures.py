#!/usr/bin/env python3
"""Generate all publication figures for the manuscript directly from committed results/*.json.

Writes both vector PDF (for LaTeX inclusion) and 300-dpi PNG (for visual inspection)
into ``paper/figures/``. Requires no raw ``runs/`` directory.

Usage:
  python3 paper/make_figures.py
"""
from __future__ import annotations

import json
import math
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGDIR = os.path.join(ROOT, "paper", "figures")
os.makedirs(FIGDIR, exist_ok=True)

sys.path.insert(0, os.path.join(ROOT, "analysis"))
import convection_law as cl

# APS Physical Review E typography and colorblind-safe Okabe-Ito palette
mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 8.5,
    "axes.labelsize": 9.0,
    "axes.titlesize": 9.0,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "lines.linewidth": 1.3,
    "lines.markersize": 4.2,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.04,
})

C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GOLD = "#E69F00"
C_GRAY = "#555555"


def load_json(rel: str):
    with open(os.path.join(ROOT, rel)) as f:
        return json.load(f)


def save_fig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(os.path.join(FIGDIR, f"{stem}.pdf"))
    fig.savefig(os.path.join(FIGDIR, f"{stem}.png"), dpi=300)
    plt.close(fig)


def make_fig1() -> None:
    """Fig. 1: Rolling-wedge traction kappa(muw, mu, D) and local height-band give-back E(z)."""
    kr = load_json("results/kappa_rolling_wedge.json")
    d49 = load_json("results/depth_gamma_and_3dkappa.json")
    gp = load_json("results/giveback_profile.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.85), gridspec_kw={"wspace": 0.30})

    # Panel (a): kappa(muw) in 2D and 3D (mu = 0.5)
    mws = np.linspace(0.0, 1.5, 200)
    k2 = [cl.kappa_wall(2, m, 0.5) for m in mws]
    k3 = [cl.kappa_wall(3, m, 0.5) for m in mws]
    ax1.plot(mws, k2, color=C_BLUE, label=r"2D rolling wedge (ceiling $1/2$)")
    ax1.plot(mws, k3, color=C_ORANGE, ls="--", label=r"3D hemisphere (ceiling $2-\pi/2$)")

    # Existing & blind 2D points at mu >= 0.4
    x2, y2 = [], []
    for src in (kr.get("existing", []), kr.get("blind_2d", [])):
        for r in src:
            if float(r.get("mu", 0.5)) >= 0.4 and "kap_E" in r and r["kap_E"] is not None:
                x2.append(float(r["muw"]))
                y2.append(float(r["kap_E"]))
    ax1.scatter(x2, y2, s=22, color=C_BLUE, edgecolor="white", lw=0.4, zorder=4, label="2D DEM")

    # 3D pool from Note 49
    x3, y3 = [], []
    for r in d49["kappa_3d_pool"]["runs"]:
        if float(r.get("mu", 0.5)) >= 0.4:
            x3.append(float(r["muw"]))
            y3.append(float(r["kap_E"]))
    ax1.scatter(x3, y3, s=24, marker="s", color=C_ORANGE, edgecolor="white", lw=0.4, zorder=5, label="3D DEM")

    ax1.axhline(0.5, color=C_BLUE, ls=":", lw=0.7, alpha=0.6)
    ax1.axhline(2.0 - math.pi / 2.0, color=C_ORANGE, ls=":", lw=0.7, alpha=0.6)
    ax1.set_xlim(0, 1.55)
    ax1.set_ylim(0, 0.58)
    ax1.set_xlabel(r"Wall friction coefficient $\mu_w$ ($\mu \geq 0.4$)")
    ax1.set_ylabel(r"Wall traction coefficient $\kappa$")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="0.85")
    ax1.text(0.03, 0.94, "(a)", transform=ax1.transAxes, fontweight="bold", va="top")

    # Panel (b): Local sharp give-back E(z) across 158 interior height bands vs R_cage + R_hold
    r_tot_2, e_obs_2 = [], []
    r_tot_3, e_obs_3 = [], []
    for run in gp:
        dim = int(run["dim"])
        G, om, mw, H, kn = float(run["G"]), float(run["om"]), float(run.get("muw", run.get("mw", 0.5))), float(run["H"]), float(run["kn"])
        W = 20.0 if dim == 2 else 12.0
        pr = cl.predict(dim, G, om, mw, 0.5, H, W, kn, is_cyl=False, hertz=False, variant="v9")
        L = pr["lag"]
        for b in run["bands"]:
            if int(b["band"]) in (0, 5):
                continue
            z = float(b["z"])
            e_obs = b.get("E_L", b.get("E"))
            if e_obs is None or not np.isfinite(e_obs):
                continue
            e_pred = cl.giveback_sharp(z, H, L, mw, 0.5, D_h=None, use_silo=False, use_mu_cage=False)
            r_val = (1.0 / e_pred) - 1.0
            if dim == 2:
                r_tot_2.append(r_val)
                e_obs_2.append(float(e_obs))
            else:
                r_tot_3.append(r_val)
                e_obs_3.append(float(e_obs))

    rx = np.logspace(-2, 1.4, 250)
    ax2.plot(rx, 1.0 / (1.0 + rx), color="black", lw=1.4, zorder=5, label=r"Theory $1/(1+R_{\mathrm{cage}}+R_{\mathrm{hold}})$")
    ax2.scatter(r_tot_2, e_obs_2, s=16, alpha=0.72, color=C_BLUE, edgecolor="none", label=f"2D bands ($n={len(r_tot_2)}$)")
    ax2.scatter(r_tot_3, e_obs_3, s=20, marker="s", alpha=0.80, color=C_ORANGE, edgecolor="none", label=f"3D bands ($n={len(r_tot_3)}$)")
    ax2.set_xscale("log")
    ax2.set_xlim(0.03, 18)
    ax2.set_ylim(-0.02, 1.08)
    ax2.set_xlabel(r"Combined resistance $R_{\mathrm{cage}}(z) + R_{\mathrm{hold}}(z)$")
    ax2.set_ylabel(r"Local give-back fraction $E(z)$")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="0.85")
    ax2.text(0.96, 0.94, "RMSE = 0.105", transform=ax2.transAxes, ha="right", va="top", fontsize=7.5, color=C_GRAY)
    ax2.text(0.03, 0.78, "(b)", transform=ax2.transAxes, fontweight="bold", va="top")

    save_fig(fig, "fig1_mechanism")


def make_fig2() -> None:
    """Fig. 2: Wave-collision landing crossover X* and universal spread dilation collapse f(dil)."""
    x68 = load_json("results/xstar_ballistic_fp_blind.json")
    n70 = load_json("results/law_v9_blind.json")
    n73 = load_json("results/hertz_kov_and_restitution.json")
    n75 = load_json("results/four_gaps_blind.json")
    n64 = load_json("results/dil_energy_blind.json")
    n65 = load_json("results/dil_width_muw_blind.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.85), gridspec_kw={"wspace": 0.30})

    # Panel (a): Blind clear landings across Notes 68, 70, 73 in (Gamma, 2.1*phi_w / Delta_phi_clear_FP)
    sh_g, sh_r, sp_g, sp_r = [], [], [], []
    # Note 68 runs
    for r in x68["runs"]:
        cls = r.get("cls")
        if cls not in ("sharp", "spread"):
            continue
        ratio = float(r["phi_w"]) / max(float(r["pw_fp"]), 1e-6)
        if cls == "sharp":
            sh_g.append(float(r["G"])); sh_r.append(ratio)
        else:
            sp_g.append(float(r["G"])); sp_r.append(ratio)
    # Note 70 Part 2 runs
    for r in n70["part2_runs"]:
        cls = r.get("cls")
        if cls not in ("sharp", "spread"):
            continue
        ratio = float(r["phi_w"]) / max(float(r["pw_v9"]), 1e-6)
        if cls == "sharp":
            sh_g.append(float(r["G"])); sh_r.append(ratio)
        else:
            sp_g.append(float(r["G"])); sp_r.append(ratio)
    # Note 73 Hertz runs
    for r in n73["part_a_runs"]:
        cls = r.get("landing")
        if cls not in ("sharp", "spread"):
            continue
        pr = cl.predict(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], r["kn"], hertz=True, variant="v9")
        if cls == "sharp":
            sh_g.append(float(r["G"])); sh_r.append(pr["xr_fp"])
        else:
            sp_g.append(float(r["G"])); sp_r.append(pr["xr_fp"])

    ax1.axhspan(1.0, 4.0, color=C_ORANGE, alpha=0.07)
    ax1.axhspan(0.15, 1.0, color=C_BLUE, alpha=0.06)
    ax1.axhline(1.0, color="black", ls="--", lw=1.1, label=r"Threshold $2.1\,\phi_w = \Delta\phi_{\mathrm{clear}}^{\mathrm{FP}}$")
    ax1.scatter(sh_g, sh_r, s=22, color=C_BLUE, edgecolor="white", lw=0.35, alpha=0.90, label=f"Observed sharp ($n={len(sh_g)}$)")
    ax1.scatter(sp_g, sp_r, s=24, marker="^", color=C_ORANGE, edgecolor="white", lw=0.35, alpha=0.90, label=f"Observed spread ($n={len(sp_g)}$)")
    ax1.set_yscale("log")
    ax1.set_yticks([0.3, 0.5, 1.0, 2.0, 3.0])
    ax1.yaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
    ax1.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax1.set_xlim(1.3, 3.55)
    ax1.set_ylim(0.22, 3.6)
    ax1.set_xlabel(r"Dimensionless acceleration $\Gamma$")
    ax1.set_ylabel(r"Wave-collision ratio $2.1\,\phi_w / \Delta\phi_{\mathrm{clear}}^{\mathrm{FP}}$")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="0.85", fontsize=6.7)
    ax1.text(0.03, 0.94, "(a)", transform=ax1.transAxes, fontweight="bold", va="top")
    ax1.text(0.96, 0.93, "Spread regime", transform=ax1.transAxes, ha="right", va="top", fontsize=7.5, color=C_ORANGE)
    ax1.text(0.96, 0.06, "Sharp regime", transform=ax1.transAxes, ha="right", va="bottom", fontsize=7.5, color=C_BLUE)

    # Panel (b): Universal exponential collapse f = exp(-20.44 * dil) across blind suites
    d2, f2, d3, f3, dh, fh = [], [], [], [], [], []
    # Note 64 & 65 pairs
    for src in (n64, n65):
        for p in src.get("pairs", []):
            dil = p.get("dil_obs", p.get("dil"))
            fv = p.get("f_obs", p.get("f"))
            dim = int(p.get("dim", 2))
            if dil is None or fv is None or not (0.0 < fv < 1.5 and dil > -0.01):
                continue
            if dim == 2:
                d2.append(float(dil)); f2.append(float(fv))
            else:
                d3.append(float(dil)); f3.append(float(fv))
    # Note 70 pairs
    for p in n70["part1_pairs"]:
        if p.get("valid_dil") and p.get("valid_f"):
            if int(p["dim"]) == 2:
                d2.append(float(p["dil"])); f2.append(float(p["f_obs"]))
            else:
                d3.append(float(p["dil"])); f3.append(float(p["f_obs"]))
    # Note 75 3D porosity pairs
    for p in n75["part2_pairs"]:
        d3.append(float(p["dil_obs"])); f3.append(float(p["f_obs"]))
    # Note 73 Hertz pairs
    for p in n73["part_a_pairs"]:
        dh.append(float(p["dil_obs"])); fh.append(float(p["f_obs"]))

    xs = np.linspace(0.0, 0.14, 200)
    ax2.plot(xs, np.exp(-20.44 * xs), color="black", lw=1.4, zorder=5, label=r"Frozen $f = \exp(-20.44\,\mathrm{dil})$")
    ax2.scatter(d2, f2, s=20, alpha=0.80, color=C_BLUE, edgecolor="white", lw=0.35, label=f"2D linear blind ($n={len(d2)}$)")
    ax2.scatter(d3, f3, s=22, marker="s", alpha=0.85, color=C_ORANGE, edgecolor="white", lw=0.35, label=f"3D linear blind ($n={len(d3)}$)")
    ax2.scatter(dh, fh, s=28, marker="D", alpha=0.90, color=C_GREEN, edgecolor="white", lw=0.4, label=f"2D/3D Hertz blind ($n={len(dh)}$)")
    ax2.set_yscale("log")
    ax2.set_xlim(-0.004, 0.138)
    ax2.set_ylim(0.06, 1.35)
    ax2.set_xlabel(r"Spread-bed dilation $\mathrm{dil} = (h_{\mathrm{sp}} - h_{\mathrm{sh}}) / h_{\mathrm{sh}}$")
    ax2.set_ylabel(r"Spread give-back factor $f = E_{\mathrm{sp}} / E_{\mathrm{sh}}$")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="0.85", fontsize=6.9)
    ax2.text(0.96, 0.94, "(b)", transform=ax2.transAxes, fontweight="bold", ha="right", va="top")

    save_fig(fig, "fig2_crossover_dilation")


def make_fig3() -> None:
    """Fig. 3: 139-run corpus parity and out-of-sample blind suite RMS benchmark."""
    v7 = load_json("results/law_v7_check.json")
    b6 = load_json("results/blind6_check.json")
    ps = load_json("results/paper_summary.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.0), gridspec_kw={"wspace": 0.34, "width_ratios": [1.05, 1.15]})

    # Panel (a): Parity plot on 139 corpus runs + 9 blind6 runs under refined physical law
    groups = {"2D sharp": ([], [], C_BLUE, "o"),
              "3D sharp (slab & cyl)": ([], [], C_ORANGE, "s"),
              "2D/3D spread": ([], [], C_GREEN, "^"),
              "Blind6 (Note 28)": ([], [], C_PURPLE, "D")}
    for r in v7:
        dim, G, om, mw = int(r["dim"]), float(r["G"]), float(r["om"]), float(r["mw"])
        H, kn = float(r["H"]), float(r["kn"])
        W = float(r.get("W", 20.0 if dim == 2 else 12.0))
        is_cyl = r["name"].startswith("cyl/")
        pr = cl.predict(dim, G, om, mw, 0.5, H, W, kn, is_cyl=is_cyl, variant="refined")
        obs = abs(float(r["drift"]))
        pred = pr["drift"]
        key = "2D/3D spread" if pr["w_spread"] >= 0.5 else ("2D sharp" if dim == 2 else "3D sharp (slab & cyl)")
        groups[key][0].append(obs)
        groups[key][1].append(pred)
    import re
    for r in b6:
        dim = int(r["dim"])
        geom = r["geometry"]
        m_r = re.search(r"R=([\d.]+)", geom)
        m_w = re.search(r"W=([\d.]+)", geom)
        is_cyl = bool(m_r)
        W = 2.0 * float(m_r.group(1)) if m_r else (float(m_w.group(1)) if m_w else (20.0 if dim == 2 else 12.0))
        pr = cl.predict(dim, float(r["Gamma"]), float(r["omega"]), float(r["muw"]), 0.5,
                        float(r["H"]), W, float(r["kn"]), is_cyl=is_cyl, variant="refined")
        groups["Blind6 (Note 28)"][0].append(abs(float(r["drift"])))
        groups["Blind6 (Note 28)"][1].append(pr["drift"])

    xx = np.logspace(-2.2, 0.3, 100)
    ax1.fill_between(xx, xx / 1.5, xx * 1.5, color="0.88", alpha=0.65, label=r"$\times 1.5$ band")
    ax1.plot(xx, xx, color="black", lw=1.0)
    for lbl, (xo, yp, col, mk) in groups.items():
        ax1.scatter(xo, yp, s=20, marker=mk, color=col, alpha=0.85, edgecolor="white", lw=0.35, label=lbl)
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.008, 1.5)
    ax1.set_ylim(0.008, 1.5)
    ax1.set_xlabel(r"Observed wall drift $D_{\mathrm{obs}}$ ($d$/cycle)")
    ax1.set_ylabel(r"Predicted wall drift $D_{\mathrm{pred}}$ ($d$/cycle)")
    ax1.legend(loc="upper left", bbox_to_anchor=(0.0, 0.89), frameon=True, framealpha=0.94, edgecolor="0.85", fontsize=6.6)
    ax1.text(0.96, 0.05, "139 archive: RMS $\\times 1.298$\n(fitted v8: $\\times 1.319$)",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=7.1,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8"))
    ax1.text(0.03, 0.96, "(a)", transform=ax1.transAxes, fontweight="bold", va="top")

    # Panel (b): Strictly pre-registered out-of-sample blind RMS (ZERO post-hoc bars)
    # Columns: (label, v8_rms_or_None, v9_rms, prereg_update_rms_or_None)
    suites = [
        ("Note 28\nblind6 (9)*", ps["corpus"]["law_v8_fitted"]["blind6"]["rms"],
         ps["corpus"]["law_v9_frozen"]["blind6"]["rms"], None),
        ("Note 70\nspread (12)", ps["suites"]["note70_v9_blind"]["spread_12_v8"]["rms"],
         ps["suites"]["note70_v9_blind"]["spread_12_v9"]["rms"], None),
        ("Note 72\nsoft lin (12)", ps["suites"]["note72_soft_lag_blind"]["lin_12_D_v8"]["rms"],
         ps["suites"]["note72_soft_lag_blind"]["lin_12_D_v9"]["rms"], ps["suites"]["note72_soft_lag_blind"]["lin_12_D_cand"]["rms"]),
        ("Note 73\nHertz (16)", ps["suites"]["note73_hertz_and_restitution_blind"]["hertz_all16_D_v8"]["rms"],
         ps["suites"]["note73_hertz_and_restitution_blind"]["hertz_all16_D_v9"]["rms"], None),
        ("Note 73\nrestit. (12)", None,
         ps["suites"]["note73_hertz_and_restitution_blind"]["restitution_12"]["D_v9"]["rms"], None),
        ("Note 75\n3D sp. (4)", None,
         ps["suites"]["note75_four_gaps_blind"]["G2_porosity_3d"]["D_v9"]["rms"], ps["suites"]["note75_four_gaps_blind"]["G2_porosity_3d"]["D_ref"]["rms"]),
    ]
    y = np.arange(len(suites))
    h = 0.25
    v8s = [s[1] if s[1] is not None else np.nan for s in suites]
    v9s = [s[2] for s in suites]
    v9p = [s[3] if s[3] is not None else np.nan for s in suites]

    ax2.axvline(1.0, color="black", lw=0.8)
    ax2.barh(y + h, [v - 1.0 if np.isfinite(v) else 0 for v in v8s], left=1.0, height=h, color="0.72", label="Law v8 (fitted)")
    ax2.barh(y, [v - 1.0 for v in v9s], left=1.0, height=h, color=C_SKY, label="Law v9 (frozen)")
    ax2.barh(y - h, [v - 1.0 if np.isfinite(v) else 0 for v in v9p], left=1.0, height=h, color=C_BLUE, label="Pre-reg. refinement")
    for i, (val_v9, val_p) in enumerate(zip(v9s, v9p)):
        if np.isfinite(val_p):
            ax2.text(val_p + 0.04, y[i] - h, f"$\\times${val_p:.2f}", va="center", ha="left", fontsize=6.8, color=C_BLUE, fontweight="bold")
        else:
            ax2.text(val_v9 + 0.04, y[i], f"$\\times${val_v9:.2f}", va="center", ha="left", fontsize=6.8, color="#005a8c", fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels([s[0] for s in suites], fontsize=7.3)
    ax2.invert_yaxis()
    ax2.set_xlim(1.0, 2.95)
    ax2.set_xlabel(r"Out-of-sample drift RMS factor (1.0 = exact)")
    ax2.legend(loc="center right", bbox_to_anchor=(0.99, 0.36), frameon=True, framealpha=0.95, edgecolor="0.85", fontsize=6.7)
    ax2.text(0.96, 0.96, "(b)", transform=ax2.transAxes, fontweight="bold", ha="right", va="top")

    save_fig(fig, "fig3_corpus_and_blind")


def make_fig4() -> None:
    """Fig. 4: Hertz-Mindlin transfer, restitution invariance, and low-mu frictional cage-locking."""
    n73 = load_json("results/hertz_kov_and_restitution.json")
    fg74 = load_json("results/four_gaps_diag.json")
    n75 = load_json("results/four_gaps_blind.json")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.0, 2.45), gridspec_kw={"wspace": 0.34})

    # Panel (a): Hertz-Mindlin parity at k_ov (16 blind 2D/3D runs)
    xx = np.logspace(-1.8, -0.1, 100)
    ax1.fill_between(xx, xx / 1.5, xx * 1.5, color="0.88", alpha=0.65)
    ax1.plot(xx, xx, color="black", lw=0.9)
    for role, col, mk, lbl in (("sharp", C_BLUE, "o", "Sharp (8)"), ("spread", C_ORANGE, "^", "Spread (8)")):
        xo = [r["gs_D"] for r in n73["part_a_runs"] if r["role"] == role]
        yp = [r["D_v9"] for r in n73["part_a_runs"] if r["role"] == role]
        ax1.scatter(xo, yp, s=22, color=col, marker=mk, edgecolor="white", lw=0.35, label=lbl)
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.02, 0.65)
    ax1.set_ylim(0.02, 0.65)
    ax1.set_xticks([0.03, 0.1, 0.3])
    ax1.set_yticks([0.03, 0.1, 0.3])
    ax1.xaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
    ax1.yaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
    ax1.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax1.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax1.set_xlabel(r"Hertz $D_{\mathrm{obs}}$ ($d$/cycle)")
    ax1.set_ylabel(r"Law v9 ($k_{\mathrm{ov}}$) $D_{\mathrm{pred}}$")
    ax1.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), frameon=True, framealpha=0.94, edgecolor="0.85", fontsize=6.6)
    ax1.text(0.95, 0.06, "RMS $\\times 1.37$\n(13/13 $X^*$)", transform=ax1.transAxes, ha="right", va="bottom", fontsize=6.8)
    ax1.text(0.04, 0.96, "(a)", transform=ax1.transAxes, fontweight="bold", va="top")

    # Panel (b): Restitution invariance e = 0.50, 0.80, 0.95 (12 blind runs)
    es = [0.50, 0.80, 0.95]
    by = n73["scores"]["R2"]["by_dim_e"]
    d2_obs = [by[f"2D_e{int(round(e*100))}"]["gs_D"] for e in es]
    d2_v9 = [by[f"2D_e{int(round(e*100))}"]["D_v9"] for e in es]
    d3_obs = [by[f"3D_e{int(round(e*100))}"]["gs_D"] for e in es]
    d3_v9 = [by[f"3D_e{int(round(e*100))}"]["D_v9"] for e in es]
    ax2.plot(es, d2_v9, color=C_BLUE, ls="--", lw=1.1, label="Law v9 (2D)")
    ax2.plot(es, d3_v9, color=C_ORANGE, ls="--", lw=1.1, label="Law v9 (3D)")
    ax2.plot(es, d2_obs, "o-", color=C_BLUE, ms=4.5, label="2D DEM")
    ax2.plot(es, d3_obs, "s-", color=C_ORANGE, ms=4.5, label="3D DEM")
    ax2.set_xlim(0.45, 1.00)
    ax2.set_ylim(0.0, 0.21)
    ax2.set_xticks(es)
    ax2.set_xlabel(r"Restitution coefficient $e = e_w$")
    ax2.set_ylabel(r"Mean wall drift $D$ ($d$/cycle)")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="0.85", fontsize=6.4, ncol=2, columnspacing=0.6)
    ax2.text(0.95, 0.92, "RMS $\\times 1.15$", transform=ax2.transAxes, ha="right", va="top", fontsize=6.8)
    ax2.text(0.04, 0.94, "(b)", transform=ax2.transAxes, fontweight="bold", va="top")

    # Panel (c): Low-mu frictional cage-locking (archive + Note 75 blind)
    ax3.plot([0.35, 1.05], [0.35, 1.05], color="black", lw=0.9)
    # Archive low-mu <= 0.25
    arch_obs = [r["E_obs"] for r in fg74["gap4_low_mu_cage"]["rows"] if r["mu"] <= 0.25]
    arch_v9 = [r["E_v9"] for r in fg74["gap4_low_mu_cage"]["rows"] if r["mu"] <= 0.25]
    arch_ref = [r["E_silo_mu_cage"] for r in fg74["gap4_low_mu_cage"]["rows"] if r["mu"] <= 0.25]
    # Note 75 blind
    b_obs = [r["E_lg"] for r in n75["part3_runs"]]
    b_v9 = [r["E_v9"] for r in n75["part3_runs"]]
    b_ref = [r["E_ref"] for r in n75["part3_runs"]]

    ax3.scatter(arch_obs, arch_v9, s=18, marker="x", color="0.6", label="Base v9 (arch.)")
    ax3.scatter(b_obs, b_v9, s=24, marker="^", color=C_SKY, edgecolor="white", lw=0.35, label="Base v9 (blind)")
    ax3.scatter(arch_obs, arch_ref, s=18, color=C_ORANGE, alpha=0.75, edgecolor="white", lw=0.3, label="Refined (arch.)")
    ax3.scatter(b_obs, b_ref, s=28, marker="s", color=C_BLUE, edgecolor="white", lw=0.4, label="Refined (blind)")
    ax3.set_xlim(0.42, 1.06)
    ax3.set_ylim(0.42, 1.06)
    ax3.set_xlabel(r"Observed $E_{\mathrm{obs}}$ ($\mu \leq 0.25$)")
    ax3.set_ylabel(r"Predicted $E_{\mathrm{pred}}$")
    ax3.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="0.85", fontsize=6.2)
    ax3.text(0.04, 0.94, "(c)", transform=ax3.transAxes, fontweight="bold", va="top")

    save_fig(fig, "fig4_robustness")


def make_fig5() -> None:
    """Fig. 5: Zero-tuning benchmark against Yamada & Katsuragi (2014) and Garcimartin et al. (2002)."""
    exp9 = load_json("results/experiments_v9.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.85), gridspec_kw={"wspace": 0.30})

    # Panel (a): Yamada & Katsuragi frequency trend (d = 0.8 mm, muw = 0.5, sharp)
    ft = exp9["yamada_trends_d08_mw05"]["sharp"]["f"]
    fs = sorted(int(k) for k in ft.keys())
    r_v8 = [ft[str(f)]["v8"] for f in fs]
    r_v9m = [ft[str(f)]["v9_mid"] for f in fs]
    r_v9t = [ft[str(f)]["v9_top80"] for f in fs]
    ax1.axhline(1.0, color="black", ls=":", lw=0.8)
    ax1.plot(fs, r_v8, "s--", color="0.55", ms=4.2, label="Law v8 (fitted)")
    ax1.plot(fs, r_v9m, "o-", color=C_BLUE, ms=4.5, label="Law v9 (mid-bed, zero tuning)")
    ax1.plot(fs, r_v9t, "^-", color=C_ORANGE, ms=4.5, label="Law v9 (upper bed $z/H=0.8$)")
    ax1.set_xscale("log")
    ax1.set_xticks(fs)
    ax1.xaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
    ax1.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax1.set_xlim(45, 330)
    ax1.set_ylim(0.10, 1.15)
    ax1.set_xlabel(r"Driving frequency $f$ (Hz)")
    ax1.set_ylabel(r"Median ratio $v_{\mathrm{model}} / v_{\mathrm{Yamada}}$")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="0.85", fontsize=6.8)
    ax1.text(0.04, 0.06, "Full-grid RMS:\nv8 $\\times 3.78 \\to$ v9 $\\times 2.12$",
             transform=ax1.transAxes, ha="left", va="bottom", fontsize=7.0,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8"))
    ax1.text(0.03, 0.96, "(a)", transform=ax1.transAxes, fontweight="bold", va="top")

    # Panel (b): Garcimartin et al. (2002) depth collapse v / (A*omega*H) across H = 20..70 d
    garc = exp9["garcimartin"]["mw0.5"]["sharp"]
    cols = [C_BLUE, C_GREEN, C_ORANGE, C_PURPLE]
    for row, col in zip(garc, cols):
        Hs = row["Hs"]
        vals = row["v9_top83"]
        ax2.plot(Hs, vals, "o-", color=col, ms=4.2, label=rf"$\Gamma = {row['G']:.1f}$ (ratio {row['v9_top83_ratio']:.2f})")
    ax2.set_xlim(16, 74)
    ax2.set_ylim(0.0, 2.45)
    ax2.set_xlabel(r"Bed depth $H / d$ ($f = 110\,$Hz, $d = 0.5\,$mm)")
    ax2.set_ylabel(r"Scaled wall speed $v / (A\omega H) \times 10^3$")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="0.85", fontsize=6.5, ncol=2, columnspacing=0.7)
    ax2.text(0.03, 0.96, "(b)", transform=ax2.transAxes, fontweight="bold", va="top")

    save_fig(fig, "fig5_experiments")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print(f"Generated 5 publication figures (PDF + PNG) in {FIGDIR}")


if __name__ == "__main__":
    main()
