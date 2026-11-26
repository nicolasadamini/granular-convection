#!/usr/bin/env python3
"""Note 42: what moves when the wall layer sinks before takeoff at Γ = 2. Scores results/early_lag_predictions.json.

From the .pstrobe frames (box frame), grains picked as lagrangian.one (20–80% of the bed height at phase 0):
w = mean vertical displacement since phase 0 of the wall grains, b = that of all grains in the band,
bot = that of the bottom 10% of the bed. Per run:
- at 90°: w, b, D_L = w − b, and b − bot (how much the band has risen above the bottom: the bed stretching);
- stretch = largest b − bot over 0–90°; D90 = −D_L at 90°;
- lag, law v8's lag (flight_lag.lag_v8), and excess = lag − lag_v8.
usage: early_lag.py SET [SET...]   (writes results/early_lag.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian
from flight_lag import lag_v8
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def one(r):
    m = load_meta(r); F = lagrangian.frames(r, m); W = m["W"]; o = lagrangian.one(r)
    Ws, Bs, Lo = [], [], []
    for f in F:
        x0, y0 = f[0, :, 0], f[0, :, 1]
        h = 2 * y0.mean(); hs = (y0 > 0.2 * h) & (y0 < 0.8 * h)
        wall = hs & ((x0 < 1.0) | (W - x0 < 1.0)); lo = y0 < 0.1 * h
        dy = f[:, :, 1] - y0
        Ws.append(dy[:, wall].mean(1)); Bs.append(dy[:, hs].mean(1)); Lo.append(dy[:, lo].mean(1))
    w, b, lo = np.mean(Ws, 0), np.mean(Bs, 0), np.mean(Lo, 0)
    lv = lag_v8(m["Gamma"], m["omega"], m["muw"], o["H"])
    return dict(name=o["name"], G=m["Gamma"], om=m["omega"], dim=int(m.get("dim", 2)), mu=m.get("mu", 0.5), muw=m["muw"],
                kn=m["kn"], H=o["H"], X=float(o["H"] * m["omega"] / np.sqrt(m["kn"])),
                w90=float(w[12]), b90=float(b[12]), D90=float(b[12] - w[12]), stretch90=float(b[12] - lo[12]),
                stretch=float(np.max(b[:13] - lo[:13])), lag=-o["lag_L"], lag_v8=lv, excess=float(-o["lag_L"] - lv),
                w=w.tolist(), b=b.tolist(), bot=lo.tolist())


def main():
    runs = []
    for a in sys.argv[1:]:
        runs += sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs", a, "*.pstrobe")))
    out = []
    for r in runs:
        if load_meta(r).get("mu", 0.5) < 0.3: continue
        try:
            out.append(one(r))
        except Exception as e:
            print("skip", os.path.relpath(r, ROOT), e)
    for d in sorted(out, key=lambda d: d["stretch"]):
        print("%-32s G%.1f %dD muw%.2f kn%.0e H%5.1f X%.3f | 90°: w %+.2f b %+.2f D %.2f stretch %+.2f (max %.2f) | lag %.3f v8 %.3f excess %+.3f" % (
            d["name"], d["G"], d["dim"], d["muw"], d["kn"], d["H"], d["X"], d["w90"], d["b90"], d["D90"], d["stretch90"],
            d["stretch"], d["lag"], d["lag_v8"], d["excess"]))
    g = [d for d in out if d["muw"] >= 0.5]
    s = np.array([d["stretch"] for d in g]); D = np.array([d["D90"] for d in g]); e = np.array([d["excess"] for d in g])
    print("muw >= 0.5, %d runs: corr(stretch, D90) %.2f; corr(stretch, excess lag) %.2f; corr(D90, excess) %.2f" % (
        len(g), np.corrcoef(s, D)[0, 1], np.corrcoef(s, e)[0, 1], np.corrcoef(D, e)[0, 1]))
    score = {}
    for d in out:
        if not d["name"].startswith("gx40/g2_k2e5") or d["X"] < 0.19: continue
        w, b, D = d["w90"], d["b90"], d["D90"]
        score[d["name"]] = "M_a" if b > 0 and abs(w) < D / 3 else "M_b" if abs(b) < D / 3 and w < 0 else "M_c" if b < 0 and w < b else "none"
    print("pre-registered mechanisms (gx40 Γ = 2, X ≥ 0.2):", score)
    json.dump(dict(score=score, runs=out), open(os.path.join(ROOT, "results", "early_lag.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
