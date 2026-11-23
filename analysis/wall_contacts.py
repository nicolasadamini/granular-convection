#!/usr/bin/env python3
"""Wall contacts split into stuck and sliding (note 10), from the DEM's .wallc output.

usage: wall_contacts.py RUNPREFIX [RUNPREFIX ...]
For each phase bin, over the mid-height band (20-80% of the bed height):
  stuck share of contacts, stuck share of the wall normal force,
  sliding contacts: mobilised friction Fy/(mu_w Fn) (signed, + = up) and grain velocity V (rel. box),
  stuck contacts: grain velocity V and surface speed V + spin (0 = no slip; V != 0 with V+spin = 0 is rolling),
  and the band-averaged bulk velocity VC from the .phase file.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta
import wall_layer as WL


def load_wallc(r, NPH=48, NYB=96):
    d = np.loadtxt(r + ".wallc")
    a = d[:, 3:].reshape(NPH, NYB, 2, 5)
    return {k: a[:, :, s, i] for s, st in enumerate(("stuck", "slid")) for i, k in
            enumerate([f"{st}_{q}" for q in ("n", "Fn", "Fy", "V", "S")])}


def summary(r):
    m = load_meta(r); w = load_wallc(r); x = WL.measured_inputs(r)
    hs = slice(int(.2 * x["H"]), int(.8 * x["H"]))
    S = {k: v[:, hs].sum(1) for k, v in w.items()}
    with np.errstate(invalid="ignore", divide="ignore"):
        out = dict(
            deg=(np.arange(48) + .5) * 7.5, VC=x["VC"], Fn=x["Fn"],
            stuck_share=S["stuck_n"] / (S["stuck_n"] + S["slid_n"]),
            stuck_Fn_share=S["stuck_Fn"] / (S["stuck_Fn"] + S["slid_Fn"]),
            slid_mob=S["slid_Fy"] / (m["muw"] * S["slid_Fn"]),
            stuck_mob=S["stuck_Fy"] / (m["muw"] * S["stuck_Fn"]),
            slid_V=S["slid_V"] / S["slid_n"], stuck_V=S["stuck_V"] / S["stuck_n"],
            stuck_surf=(S["stuck_V"] + S["stuck_S"]) / S["stuck_n"],
            Fn_stuck=S["stuck_Fn"] / S["stuck_n"], Fn_slid=S["slid_Fn"] / S["slid_n"])
    return m, out


def main():
    for r in sys.argv[1:]:
        m, o = summary(r)
        print(f"{os.path.basename(r)}  Γ={m['Gamma']:g} μw={m['muw']:g}")
        print("  deg    VC  | stuck: share  Fn-share  Fn/contact  V      V+spin  F/(μwFn) | sliding: Fn/contact  V      F/(μwFn)")
        for j in range(0, 48, 2):
            print("  %3.0f %+5.2f |        %.2f   %.2f   %8.1f  %+5.2f  %+6.3f  %+5.2f   |          %6.1f  %+5.2f  %+5.2f" % (
                o["deg"][j], o["VC"][j], o["stuck_share"][j], o["stuck_Fn_share"][j], o["Fn_stuck"][j], o["stuck_V"][j],
                o["stuck_surf"][j], o["stuck_mob"][j], o["Fn_slid"][j], o["slid_V"][j], o["slid_mob"][j]))


if __name__ == "__main__":
    main()
