#!/usr/bin/env python3
"""Compare the column model (.colphase) with a DEM run (.stress/.phase): kinematics through the cycle.
usage: column_compare.py COLPHASE DEMRUN
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from breathing import breathing


def load_col(fn):
    hdr = open(fn).readline().split()[1:]
    meta = {hdr[i]: float(hdr[i + 1]) for i in range(0, len(hdr), 2)}
    d = np.loadtxt(fn)
    cols = "ph vcom floor sig_mid q w N fric".split()
    return meta, {c: d[:, i] for i, c in enumerate(cols)}


def summary(floor, sig, vcom, q, om, NPH=48):
    fly = floor < 0.05
    deg = (np.arange(NPH) + 0.5) * 360 / NPH
    from breathing import flight_bins
    idx = flight_bins(fly)
    if len(idx) == 0:
        return dict(lift=np.nan, land=np.nan, tfl=0, sfl=np.nan, vimp=-vcom.min(), dq=np.nan)
    dt = 2 * np.pi / om / NPH
    return dict(lift=deg[idx[0]], land=deg[idx[-1]], tfl=len(idx) * dt, sfl=sig[idx].mean(),
                vimp=-vcom.min(), dq=q[idx[-1]] - q[idx[0]], qmin=q.min())


if __name__ == "__main__":
    meta, C = load_col(sys.argv[1])
    b = breathing(sys.argv[2])
    om = meta["omega"]
    sc = summary(C["floor"], C["sig_mid"], C["vcom"], C["q"], om)
    sd = summary(np.array([0 if f else 1 for f in b["fly"]]), np.array(b["smid"]), np.array(b["vcom"]), np.array(b["q"]), om)
    for k in ("lift", "land", "tfl", "sfl", "vimp", "dq", "qmin"):
        print(f"{k:5s} model {sc.get(k, np.nan):8.3f}   DEM {sd.get(k, np.nan):8.3f}")
