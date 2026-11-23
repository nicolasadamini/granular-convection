#!/usr/bin/env python3
"""Zero-parameter check: does the wall friction force, acting on the wall-layer mass, account
for the wall layer's velocity lag behind the bulk during flight?

w_pred(phase) = integral from lift-off of F_wall/(m_layer) dt  (layer = grains with x<1 of a wall)
compared with measured VW - VC. Also splits the per-cycle slip into flight and landing parts.
"""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from lib import load_meta, load_phase

ap = argparse.ArgumentParser(); ap.add_argument("runs", nargs="+"); ap.add_argument("-o", default="flight_budget.png")
ap.add_argument("--heights", default="8,14,20")
a = ap.parse_args()
hs = [int(x) for x in a.heights.split(",")]
fig, axes = plt.subplots(len(a.runs), len(hs), figsize=(4.5 * len(hs), 3.6 * len(a.runs)), squeeze=False)
for i, p in enumerate(a.runs):
    m = load_meta(p); ph = load_phase(p, m)
    NPH = m["NPH"]; T = m["T"]; dt = T / NPH
    cnt = ph["cnt"][:, :1]
    F = (ph["FtL"] + ph["FtR"]) / cnt
    nW = ph["NW"] / cnt               # mean number of wall-layer grains in the bin (both walls)
    with np.errstate(invalid="ignore", divide="ignore"):
        VW = ph["VW"] / ph["NW"]; VC = ph["VC"] / ph["NC"]
    phi = (np.arange(NPH) + 0.5) / NPH * 2 * np.pi
    for j, h in enumerate(hs):
        acc = F[:, h] / np.maximum(nW[:, h], 1e-9)   # mean grain mass ~1
        rel = VW[:, h] - VC[:, h]
        # lift-off: phase where centre velocity rel box first exceeds 0.1 after its minimum
        kmin = int(np.nanargmin(VC[:, h]))
        order = [(kmin + s) % NPH for s in range(NPH)]
        k0 = next(k for k in order if VC[k, h] > 0.1)
        idx = [(k0 + s) % NPH for s in range(NPH)]
        w_pred = np.cumsum(acc[idx]) * dt + rel[idx[0]]
        ax = axes[i, j]
        ph_ord = np.unwrap(phi[idx])
        ax.plot(ph_ord, rel[idx], "k-", label="measured VW−VC")
        ax.plot(ph_ord, w_pred, "r--", label="∫ F_wall/m_layer dt (no fit)")
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(f"{os.path.basename(p)} y={h}", fontsize=9)
        ax.legend(fontsize=7)
        # slip split: flight vs landing (landing = where VC increasing from its minimum to ~0)
        land = [k for k in range(NPH) if (VC[k, h] < -0.2 and VC[(k + 1) % NPH, h] > VC[k, h] and phi[k] > 4.5) or (phi[k] > 5.0 and VC[k, h] > VC[(k - 1) % NPH, h])]
        S_all = np.nansum(rel) * dt
        S_land = np.nansum(rel[land]) * dt if land else 0
        print(f"{os.path.basename(p)} y={h}: slip/cycle {S_all:+.3f} (landing part {S_land:+.3f}); "
              f"wall impulse/grain over cycle {np.nansum(acc)*dt:+.3f}")
fig.tight_layout(); fig.savefig(a.o, dpi=90)
