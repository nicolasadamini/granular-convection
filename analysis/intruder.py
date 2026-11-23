#!/usr/bin/env python3
"""Intruder trajectories vs the convection-riding prediction.
usage: intruder.py RUN [RUN...] --ref REF_NO_INTRUDER -o out.png"""
import argparse, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from lib import load_meta, load_log, displacement_field


def centre_profile(ref):
    f = displacement_field(ref, lag=5, dx=1.0, dy=1.0)
    W = f["meta"]["W"]
    xc = f["xc"]
    sel = np.abs(xc - W / 2) < 0.1 * W
    # remove sampling bias row by row (net flux through a line is zero)
    uy = f["uy"].copy()
    w = f["cnt"]
    with np.errstate(invalid="ignore"):
        bias = np.nansum(uy * w, axis=0) / np.nansum(w, axis=0)
    prof = np.nanmean(uy[sel], axis=0) - bias
    return f["yc"], prof


def predicted_rise(yc, prof, y0, y1):
    """time (cycles) for a tracer riding u(y) from y0 to y1"""
    ys = np.linspace(y0, y1, 400)
    u = np.interp(ys, yc, prof)
    u = np.where(u > 1e-3, u, np.nan)
    return np.nansum(np.diff(ys) / u[1:]) if np.all(np.isfinite(u[1:])) else np.inf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--ref")
    ap.add_argument("-o", default="intruder.png")
    a = ap.parse_args()
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    if a.ref:
        yc, prof = centre_profile(a.ref)
    for p in a.runs:
        m = load_meta(p)
        L = load_log(p)
        cyc, xI, yI = L[:, 0], L[:, 3], L[:, 4]
        D = m["D"]
        ax[0].plot(cyc, yI, label=f"{os.path.basename(p)} D={D:g} ρ={m['rhoI']:g}")
        ax[1].plot(xI, yI, lw=0.6)
        # time to reach 80% of final mean height
        top = np.median(yI[-50:])
        k = np.argmax(yI > yI[0] + 0.8 * (top - yI[0]))
        msg = f"{os.path.basename(p)}: D={D:g} rhoI={m['rhoI']:g} start {yI[0]:.1f} top~{top:.1f}, t80={cyc[k]:.0f}"
        if a.ref:
            tp = predicted_rise(yc, prof, yI[0], yI[0] + 0.8 * (top - yI[0]))
            msg += f", riding prediction t80={tp:.0f}"
        print(msg)
    ax[0].set_xlabel("cycle"); ax[0].set_ylabel("intruder height"); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("x"); ax[1].set_ylabel("y"); ax[1].set_aspect("equal")
    fig.tight_layout(); fig.savefig(a.o, dpi=100)


if __name__ == "__main__":
    main()
