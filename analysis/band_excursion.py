#!/usr/bin/env python3
"""Note 43: is the lag set by how far the bed's middle moves past the walls? Scores results/band_excursion_predictions.json.

excursion = max − min over the cycle of the box-frame displacement of the band's grains (20–80% of the bed
height at phase 0), cycle-averaged curve from early_lag.one; bottom = the same for the bottom 10%;
gap_ball = g(Γ)·A (law v8). Runs as results/wall_pull.json, without lagr2d/stiff_k_3e6.
usage: band_excursion.py SET [SET...]   (writes results/band_excursion.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import early_lag
from flight_lag import gap_ratio
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    runs = []
    for a in sys.argv[1:]:
        runs += sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs", a, "*.pstrobe")))
    out = []
    for r in runs:
        m = load_meta(r)
        if m.get("mu", 0.5) < 0.3 or m["muw"] < 0.5 or int(m.get("dim", 2)) != 2 or r.endswith("stiff_k_3e6"): continue
        try:
            d = early_lag.one(r)
        except Exception as e:
            print("skip", os.path.relpath(r, ROOT), e); continue
        b, lo = np.array(d["b"]), np.array(d["bot"])
        gb = gap_ratio(m["Gamma"]) * m["Gamma"] / m["omega"] ** 2
        out.append(dict(name=d["name"], G=d["G"], kn=d["kn"], H=d["H"], X=d["X"], excursion=float(b.max() - b.min()),
                        bottom=float(lo.max() - lo.min()), gap_ball=gb, lag=d["lag"], lag_v8=d["lag_v8"]))
    a = np.log([d["lag"] / d["lag_v8"] for d in out]); e = np.log([d["excursion"] / d["gap_ball"] for d in out])
    q = a - e; med = np.median(q); within = np.abs(q - med) <= np.log(1.25)
    r = float(np.corrcoef(a, e)[0, 1])
    for d, x, y, w in sorted(zip(out, a, e, within), key=lambda t: t[1]):
        print("%-30s G%.1f kn%.0e H%5.1f X%.3f | excursion %.2f bottom %.2f ball %.2f | lag x%.2f excursion x%.2f ratio %.2f %s" % (
            d["name"], d["G"], d["kn"], d["H"], d["X"], d["excursion"], d["bottom"], d["gap_ball"], np.exp(x), np.exp(y),
            np.exp(x - y), "" if w else "<- outside"))
    g2 = [w for d, w in zip(out, within) if d["name"].startswith("gx40/g2_")]
    score = dict(n=len(out), r=r, median_ratio=float(np.exp(med)), share_within=float(within.mean()), gx40_G2_within=[bool(w) for w in g2],
                 P_excursion_pass=bool(r >= 0.6 and within.mean() >= 0.8 and all(g2)))
    print(score)
    json.dump(dict(score=score, runs=out), open(os.path.join(ROOT, "results", "band_excursion.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
