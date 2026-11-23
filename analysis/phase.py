#!/usr/bin/env python3
"""Phase-resolved diagnostics: when in the cycle does the wall layer slip relative to the bulk?
usage: phase.py PREFIX [PREFIX...] -o out.png"""
import argparse, sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from lib import load_meta, load_phase


def phase_quantities(p):
    m = load_meta(p)
    ph = load_phase(p, m)
    NPH = m["NPH"]
    cnt = ph["cnt"][:, 0]
    phi = (np.arange(NPH) + 0.5) / NPH * 2 * np.pi
    T = m["T"]
    # per-sample averages
    Fwall = (ph["FtL"] + ph["FtR"]) / cnt[:, None]  # vertical wall force on grains per height bin
    floor = ph["floor"][:, 0] / cnt
    com = ph["com"][:, 0] / cnt
    with np.errstate(invalid="ignore", divide="ignore"):
        VW = ph["VW"] / ph["NW"]
        VC = ph["VC"] / ph["NC"]
        slip = ph["slip"] / ph["slipcnt"]
    return dict(m=m, phi=phi, Fwall=Fwall, floor=floor, com=com, VW=VW, VC=VC, slip=slip,
                NW=ph["NW"] / cnt[:, None], FnW=ph["FnW"] / cnt[:, None], KE=ph["KE"][:, 0] / cnt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefixes", nargs="+")
    ap.add_argument("-o", default="phase.png")
    ap.add_argument("--heights", default="5,15,25")
    a = ap.parse_args()
    hs = [int(h) for h in a.heights.split(",")]
    n = len(a.prefixes)
    fig, axes = plt.subplots(4, n, figsize=(4.5 * n, 13), squeeze=False)
    for k, p in enumerate(a.prefixes):
        q = phase_quantities(p)
        m = q["m"]
        phi = q["phi"]
        A, om = m["A"], m["omega"]
        Mtot = np.sum(np.pi * m["radii"] ** 2 * 4 / np.pi)
        ax = axes[0, k]
        ax.plot(phi, q["floor"] / Mtot, label="floor force / Mg")
        ax.plot(phi, q["Fwall"].sum(1) / Mtot, label="wall vertical force / Mg")
        ax.plot(phi, A * np.sin(phi), "k--", lw=0.8, label="box position")
        ax.plot(phi, q["com"] - q["com"].mean(), label="bed COM rel. box (minus mean)")
        ax.set_title(os.path.basename(p) + f"  Γ={m['Gamma']:g} μw={m['muw']:g}", fontsize=9)
        ax.legend(fontsize=6)
        ax = axes[1, k]
        for h in hs:
            ax.plot(phi, q["Fwall"][:, h], label=f"y={h}")
        ax.set_ylabel("wall vertical force on grains, per height bin")
        ax.axhline(0, color="k", lw=0.5)
        ax.legend(fontsize=7)
        ax = axes[2, k]
        for h in hs:
            ax.plot(phi, q["VW"][:, h] - q["VC"][:, h], label=f"VW-VC y={h}")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_ylabel("wall-layer minus centre v_y (box frame)")
        ax.legend(fontsize=7)
        ax = axes[3, k]
        for h in hs:
            ax.plot(phi, q["VC"][:, h], label=f"VC y={h}")
        ax.plot(phi, -A * om * np.cos(phi), "k--", lw=0.8, label="−v_box (lab-at-rest grain)")
        ax.set_ylabel("centre v_y rel. box")
        ax.set_xlabel("phase ωt")
        ax.legend(fontsize=7)
        # net slip per cycle from phase averages
        dtph = m["T"] / m["NPH"]
        for h in hs:
            drift = np.nansum(q["VW"][:, h] - q["VC"][:, h]) * dtph
            print(f"{p} y={h}: ∫(VW-VC)dt = {drift:+.3f} d/cycle; slip frac at wall (mean) {np.nanmean(q['slip'][:, h]):.2f}")
    fig.tight_layout()
    fig.savefig(a.o, dpi=100)


if __name__ == "__main__":
    main()
