#!/usr/bin/env python3
"""Note 41: is the flight lag set by the bed's measured flight gap? Scores results/flight_gap_predictions.json.

Per run: gap = mean over recorded cycles of the largest height of the bed's bottom (5th percentile of grain
heights, box frame) above its rest height; gap_ball = gap_ratio(Γ)·A, the inelastic ball's largest gap (law v8).
lag = the grain-budget lag (lagrangian.one, averaged curve), lag_c = mean of the per-cycle lags
(cycle_giveback.per_cycle); lag_v8 = law v8's lag. Compares lag/lag_v8 with gap/gap_ball.
usage: flight_gap.py SET [SET...]   (writes results/flight_gap.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian
from cycle_giveback import per_cycle
from flight_lag import lag_v8, gap_ratio
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def gap(F):
    bot = np.percentile(F[..., 1], 5, axis=2)                 # (cycles, 49)
    rest = float(np.median(bot.min(1)))
    return float(np.mean(bot.max(1) - rest))


def one(r):
    m = load_meta(r); F = lagrangian.frames(r, m); o = lagrangian.one(r); _, lc = per_cycle(r)
    G, om = m["Gamma"], m["omega"]; A = G / om ** 2
    g = gap(F); gb = gap_ratio(G) * A; lv = lag_v8(G, om, m["muw"], o["H"])
    return dict(name=o["name"], G=G, om=om, dim=int(m.get("dim", 2)), mu=m.get("mu", 0.5), muw=m["muw"], kn=m["kn"],
                H=o["H"], X=float(o["H"] * om / np.sqrt(m["kn"])), gap=g, gap_ball=gb, lag=-o["lag_L"],
                lag_c=float(-lc[:, 0].mean()), lag_v8=lv, drift=o["drift_tracked"])


def main():
    runs = []
    for a in sys.argv[1:]:
        runs += sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs", a, "*.pstrobe")))
    out = []
    for r in runs:
        m = load_meta(r)
        if m.get("mu", 0.5) < 0.3: continue
        try:
            d = one(r)
        except Exception as e:
            print("skip", os.path.relpath(r, ROOT), e); continue
        out.append(d)
    a = np.log([d["lag"] / d["lag_v8"] for d in out]); b = np.log([d["gap"] / d["gap_ball"] for d in out])
    q = a - b; med = np.median(q); within = np.abs(q - med) <= np.log(1.25)
    r = float(np.corrcoef(a, b)[0, 1])
    for d, x, y, w in sorted(zip(out, a, b, within), key=lambda t: t[2]):
        print("%-32s G%.1f %dD muw%.2f kn%.0e H%5.1f X%.3f | gap %.2f ball %.2f (x%.2f) | lag %.3f v8 %.3f (x%.2f) lag_c x%.2f %s" % (
            d["name"], d["G"], d["dim"], d["muw"], d["kn"], d["H"], d["X"], d["gap"], d["gap_ball"], np.exp(y), d["lag"],
            d["lag_v8"], np.exp(x), d["lag_c"] / d["lag_v8"], "" if w else "  <- outside"))
    score = dict(n=len(out), r=r, median_ratio=float(np.exp(med)), share_within=float(within.mean()),
                 P_gap_pass=bool(r >= 0.7 and within.mean() >= 0.8))
    print(score)
    json.dump(dict(score=score, runs=out), open(os.path.join(ROOT, "results", "flight_gap.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
