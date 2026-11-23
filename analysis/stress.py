#!/usr/bin/env python3
"""Stress state of the bed through the cycle (needs .stress from dem.c v3).

Contact stress sigma_ab = (1/A) sum_contacts f_a l_b (compression > 0), kinetic stress
(1/A) sum m dv_a dv_b. Regions: 0 = wall bands (2 d each side), 1 = centre half, 2 = all.
"""
import argparse, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from lib import load_meta, load_phase


def load_stress(p, m=None):
    m = m or load_meta(p)
    d = np.loadtxt(p + ".stress")
    NPH, NYB = m["NPH"], m["NYB"]
    cols = "ph hb reg cnt Sxx Syy Sxy Nc M Mvx Mvy Mvxx Mvyy Mvxy".split()
    out = {c: d[:, i].reshape(NPH, NYB, 3) for i, c in enumerate(cols)}
    W = m["W"]; Hb = m["Hbin"]
    width = np.array([4.0, W / 2, W]) if not m["periodic"] else np.array([np.nan, W, W])
    area = Hb * width[None, None, :]
    cnt = out["cnt"]
    S = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        for k in ("Sxx", "Syy", "Sxy"):
            S[k] = out[k] / cnt / area
        M = out["M"]
        S["Kxx"] = (out["Mvxx"] - out["Mvx"] ** 2 / M) / cnt / area
        S["Kyy"] = (out["Mvyy"] - out["Mvy"] ** 2 / M) / cnt / area
        S["rho"] = M / cnt / area
        S["T"] = 0.5 * (S["Kxx"] + S["Kyy"]) / S["rho"]
        S["Z"] = 2 * out["Nc"] / np.maximum(M / 1.0, 1e-9)  # contacts per grain (mass ~ count)
        S["vy"] = out["Mvy"] / M
    return S


def flight_mask(p, m):
    ph = load_phase(p, m)
    cnt = ph["cnt"][:, 0]
    mass = np.sum(m["radii"] ** 2 * 4)
    floor = ph["floor"][:, 0] / cnt / mass
    return floor < 0.05, floor


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("runs", nargs="+"); ap.add_argument("-o", default="results/stress.png")
    ap.add_argument("--reg", type=int, default=1)
    a = ap.parse_args()
    n = len(a.runs)
    fig, ax = plt.subplots(n, 4, figsize=(19, 3.8 * n), squeeze=False)
    for i, p in enumerate(a.runs):
        m = load_meta(p); S = load_stress(p, m)
        fly, floor = flight_mask(p, m)
        r = a.reg
        phi = (np.arange(m["NPH"]) + 0.5) / m["NPH"] * 360
        H = int(np.nanmax(np.where(S["rho"][:, :, 2].mean(0) > 0.3)[0]) + 1)
        for j, (k, t) in enumerate([("Sxx", "σxx contact"), ("Syy", "σyy contact"), ("Kxx", "kinetic σxx"), ("Sxy", "σxy contact")]):
            Z = S[k][:, :H, r]
            lim = np.nanpercentile(np.abs(Z[fly]), 97) if fly.any() else np.nanmax(np.abs(Z))
            im = ax[i, j].pcolormesh(phi, np.arange(H) + 0.5, Z.T, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
            plt.colorbar(im, ax=ax[i, j]); ax[i, j].set_title(f"{os.path.basename(p)}: {t} (colour scaled to flight)", fontsize=9)
            ax[i, j].set_xlabel("phase [deg]")
        # summary numbers in flight, mid-bed
        mid = slice(int(0.25 * H), int(0.75 * H))
        def fl(k, reg=r):
            return np.nanmean(S[k][fly][:, mid, reg])
        print(f"{os.path.basename(p)} (H≈{H}, flight bins {fly.sum()}): region {r}: "
              f"σxx {fl('Sxx'):.3f}  σyy {fl('Syy'):.3f}  σxy {fl('Sxy'):+.3f}  kin σxx {fl('Kxx'):.3f} kin σyy {fl('Kyy'):.3f}  "
              f"T {fl('T'):.4f}  Z {fl('Z'):.2f}  ρ {fl('rho'):.3f}")
    fig.tight_layout(); fig.savefig(a.o, dpi=85)


if __name__ == "__main__":
    main()
