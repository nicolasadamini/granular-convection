#!/usr/bin/env python3
"""Note 37: beds that leave part of their bottom layer on the floor in flight.

For each run (from the .phase file, 48 phase bins):
- left: grains in the bottom 1 d at their fewest over the cycle, as a share of the count at rest (bin 0);
- impact bin and peak: the bin of the largest floor load and its ratio to the cycle mean;
- flight load: the mean floor load over bins 22–38 (late flight), in units of the cycle mean (≈ 0 when the
  bed flies clear and lands at once; about 1 when it comes down slowly onto grains left on the floor);
- lag, give-back E and tracked drift from the grain budgets (analysis/lagrangian.py).
usage: left_behind.py RUN [RUN ...]   (or SET names under runs/; writes results/left_behind.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
import lagrangian
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def floor_profile(r):
    m = load_meta(r); ph = WL.load_phase(r, m); cnt = ph["cnt"][:, :1]
    f = ph["floor"][:, 0] / cnt[:, 0]; f = f / f.mean()
    n0 = ((ph["NW"] + ph["NC"]) / cnt)[:, 0]
    k = int(np.argmax(f))
    return dict(left=float(n0.min() / n0[0]), impact_bin=k, peak=float(f.max()), flight_load=float(f[22:39].mean()), load=f.tolist(), n0=n0.tolist())


def main():
    args = sys.argv[1:]
    runs = []
    for a in args:
        d = os.path.join(ROOT, "runs", a)
        runs += sorted(q[:-6] for q in glob.glob(os.path.join(d, "*.phase"))) if os.path.isdir(d) else [a]
    out = []
    print("%-30s dim  μ    μw   kn     H    | left  impact peak  flight | lag    E     drift" % "run")
    for r in runs:
        m = load_meta(r); fp = floor_profile(r); o = lagrangian.one(r)
        row = dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=int(m.get("dim", 2)), mu=m["mu"], muw=m["muw"], kn=m["kn"],
                   H=o["H"], lag=-o["lag_L"], E=o["E_L"], drift=o["drift_tracked"], **fp)
        out.append(row)
        print("%-30s %d  %.2f  %.2f  %.0e  %4.1f | %.2f  %3d   %5.1f  %.2f  | %.3f  %.2f  %+.3f" % (
            row["name"], row["dim"], row["mu"], row["muw"], row["kn"], row["H"], row["left"], row["impact_bin"], row["peak"], row["flight_load"],
            row["lag"], row["E"], row["drift"]))
    json.dump(out, open(os.path.join(ROOT, "results", "left_behind.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
