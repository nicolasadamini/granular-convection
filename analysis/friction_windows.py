#!/usr/bin/env python3
"""Note 36: what sets the give-back. Quick runs (2D, Γ = 3, ω = 2, N = 600, 100 cycles,
every cycle recorded, three seeds) with the wall friction switched off in one phase window (wph1/wph2 of sim/dem;
phases in degrees of the plate's sin). Reference: runs/quick/q_ref_*. Per window: lag, give-back E (mid band),
tracked drift, and E in sixths of the bed height.
usage: friction_windows.py SET [SET ...]   (runs/<SET>/*.pstrobe grouped by name before _s<seed>; writes results/friction_windows.json for the default sets, friction_windows_<sets>.json otherwise)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian
from giveback_profile import profile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    sets = sys.argv[1:] or ["quick", "q36"]
    runs = sorted(q[:-8] for s in sets for q in glob.glob(os.path.join(ROOT, "runs", s, "*.pstrobe")))
    groups = {}
    for r in runs:
        groups.setdefault(os.path.basename(r).rsplit("_s", 1)[0], []).append(r)
    out = {}
    print("%-14s n | lag            E mid        drift tracked     | E by height sixth (bottom → top, mean of seeds)" % "window")
    for g, rs in groups.items():
        os_ = [lagrangian.one(r) for r in rs]; pr = [profile(r) for r in rs]
        nb = min(len(p) for p in pr)
        Ez = [float(np.nanmean([p[b]["E"] if p[b]["E"] is not None else np.nan for p in pr])) for b in range(nb)]
        zz = [float(np.mean([p[b]["z"] for p in pr])) for b in range(nb)]
        lag = [-o["lag_L"] for o in os_]; E = [o["E_L"] for o in os_]; d = [o["drift_tracked"] for o in os_]
        out[g] = dict(n=len(rs), lag=lag, E=E, drift=d, z=zz, Ez=Ez)
        print("%-14s %d | %.3f ± %.3f  %.2f ± %.2f  %+.3f ± %.3f  | %s" % (
            g, len(rs), np.mean(lag), np.std(lag), np.mean(E), np.std(E), np.mean(d), np.std(d),
            "  ".join("%.0f:%.2f" % (z, e) for z, e in zip(zz, Ez))))
    fn = "friction_windows.json" if sets == ["quick", "q36"] else "friction_windows_%s.json" % "_".join(sets)
    json.dump(out, open(os.path.join(ROOT, "results", fn), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
