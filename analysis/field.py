#!/usr/bin/env python3
"""Plot convection field + layer-tagged snapshot for one or more runs.
usage: field.py PREFIX [PREFIX...] -o out.png"""
import argparse, sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection

sys.path.insert(0, os.path.dirname(__file__))
from lib import displacement_field, load_meta


def summarize(f):
    uy, xc, yc = f["uy"], f["xc"], f["yc"]
    W = f["meta"]["W"]
    centre = np.abs(xc - W / 2) < W / 4
    # bulk centre upflow averaged over the lower 2/3 of the bed
    prof_c = np.nanmean(uy[centre, :], axis=0)
    wall = (xc < 2.5) | (xc > W - 2.5)
    prof_w = np.nanmean(uy[wall, :], axis=0)
    return prof_c, prof_w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefixes", nargs="+")
    ap.add_argument("-o", default="field.png")
    ap.add_argument("--lag", type=int, default=5)
    a = ap.parse_args()
    n = len(a.prefixes)
    fig, axes = plt.subplots(3, n, figsize=(4.2 * n, 11), squeeze=False)
    for k, p in enumerate(a.prefixes):
        f = displacement_field(p, lag=a.lag)
        m = f["meta"]
        W = m["W"]
        ax = axes[0, k]
        lim = np.nanpercentile(np.abs(f["uy"]), 95)
        im = ax.pcolormesh(f["xc"], f["yc"], f["uy"].T, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
        Xg, Yg = np.meshgrid(f["xc"], f["yc"], indexing="ij")
        ax.quiver(Xg, Yg, f["ux"], f["uy"], scale=None, width=0.004)
        ax.set_aspect("equal")
        ax.set_title(f"{os.path.basename(p)}\nΓ={m['Gamma']:g} ω={m['omega']:g} μw={m['muw']:g} per={m['periodic']}", fontsize=9)
        plt.colorbar(im, ax=ax, label="u_y [d/cycle]", shrink=0.7)
        # tagged snapshot: colour grains by initial height band at avg_from
        xy, cyc = f["xy"], f["cyc"]
        i0 = 1 if m.get("D", 0) > 0 else 0
        j0 = np.searchsorted(cyc, m["avg_from"])
        band = (xy[j0, :, 1] // 4).astype(int) % 2
        ax = axes[1, k]
        last = xy[-1]
        r = m["radii"]
        ec = EllipseCollection(2 * r, 2 * r, 0, units="xy", offsets=last, transOffset=ax.transData,
                               facecolors=np.where(band[:, None] == 1, [[0.85, 0.3, 0.2]], [[0.95, 0.85, 0.6]]),
                               edgecolors="none")
        ax.add_collection(ec)
        ax.set_xlim(0, W); ax.set_ylim(0, np.percentile(last[:, 1], 99.5) + 2)
        ax.set_aspect("equal")
        ax.set_title(f"layers tagged at cycle {m['avg_from']}, shown at cycle {cyc[-1]}", fontsize=8)
        pc, pw = summarize(f)
        ax = axes[2, k]
        ax.plot(f["yc"], pc, "o-", label="centre (|x-W/2|<W/4)")
        ax.plot(f["yc"], pw, "s-", label="wall (x<2.5)")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel("height y [d]"); ax.set_ylabel("u_y [d/cycle]")
        ax.legend(fontsize=7)
        print(f"{p}: centre u_y max {np.nanmax(pc):.4f}, wall u_y min {np.nanmin(pw):.4f}, frames {f['nframes']}")
    fig.tight_layout()
    fig.savefig(a.o, dpi=110)


if __name__ == "__main__":
    main()
