#!/usr/bin/env python3
"""Phase x height maps of wall traction, wall normal force, wall-layer slip velocity."""
import sys, os, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from phase import phase_quantities
ap = argparse.ArgumentParser(); ap.add_argument("prefix"); ap.add_argument("-o", default="phasemap.png"); ap.add_argument("--ymax", type=int, default=36)
a = ap.parse_args()
q = phase_quantities(a.prefix)
phi = q["phi"]; ym = a.ymax
F = q["Fwall"][:, :ym]; Fn = q["FnW"][:, :ym]
VW = q["VW"][:, :ym]; VC = q["VC"][:, :ym]
with np.errstate(invalid="ignore", divide="ignore"):
    mu_mob = F / Fn
fig, ax = plt.subplots(1, 5, figsize=(22, 5))
for k, (Z, t, cm) in enumerate([(F, "wall vertical force on grains", "RdBu_r"), (Fn, "wall normal force", "viridis"),
                                 (mu_mob, "mobilised friction F_t/F_n", "RdBu_r"), (VW, "wall-layer v_y rel. box", "RdBu_r"),
                                 (VW - VC, "wall-layer minus centre v_y", "RdBu_r")]):
    lim = np.nanpercentile(np.abs(Z), 98)
    kw = dict(vmin=-lim, vmax=lim) if cm == "RdBu_r" else {}
    im = ax[k].pcolormesh(phi, np.arange(ym) + 0.5, Z.T, cmap=cm, shading="auto", **kw)
    ax[k].set_title(t); ax[k].set_xlabel("phase ωt"); plt.colorbar(im, ax=ax[k])
ax[0].set_ylabel("height y [d]")
fig.suptitle(a.prefix)
fig.tight_layout(); fig.savefig(a.o, dpi=90)
