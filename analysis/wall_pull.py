#!/usr/bin/env python3
"""Note 43: in flight, does the wall pull harder, or is a thicker layer dragged? Scores results/wall_pull_predictions.json.

- flight bins: the bed's bottom (5th percentile of grain heights, .pstrobe, box frame, mean over cycles) more
  than 30% of its largest gap above rest;
- f_flight: total wall normal force on the bed (FnW summed over heights, .phase), mean over the flight bins
  over its mean over the cycle;
- profile: per grain in the 20–80% band, vertical displacement over the flight bins minus the mean of the centre
  grains (more than 5 d from both walls), binned by distance to the nearest wall (1 d); S0 = first bin,
  delta = sum(S)/S0 in d.
usage: wall_pull.py SET [SET...]   (writes results/wall_pull.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian
from flight_lag import lag_v8
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def one(r):
    m = load_meta(r); F = lagrangian.frames(r, m); W = m["W"]; o = lagrangian.one(r)
    bot = np.percentile(F[..., 1], 5, axis=2).mean(0); g = bot - bot.min()
    fl = np.where(g[:48] > 0.3 * g.max())[0]
    i0, i1 = fl.min(), fl.max() + 1
    ph = load_phase(r, m); cnt = ph["cnt"][:, 0]
    Fn = ph["FnW"].sum(1) / np.maximum(cnt, 1)
    f_flight = float(Fn[fl].mean() / Fn.mean())
    nb = int(W // 2); S = np.zeros(nb); N = np.zeros(nb)
    for f in F:
        x0, y0 = f[0, :, 0], f[0, :, 1]; h = 2 * y0.mean(); hs = (y0 > 0.2 * h) & (y0 < 0.8 * h)
        dist = np.minimum(x0, W - x0); ctr = hs & (dist > 5)
        dy = f[i1, :, 1] - f[i0, :, 1]; dy = dy - dy[ctr].mean()
        k = np.clip(dist.astype(int), 0, nb - 1)
        for j in range(nb):
            s = hs & (k == j); S[j] += dy[s].sum(); N[j] += s.sum()
    S = S / np.maximum(N, 1)
    lv = lag_v8(m["Gamma"], m["omega"], m["muw"], o["H"])
    return dict(name=o["name"], G=m["Gamma"], dim=int(m.get("dim", 2)), muw=m["muw"], kn=m["kn"], H=o["H"],
                X=float(o["H"] * m["omega"] / np.sqrt(m["kn"])), flight=[int(i0), int(i1)], gap=float(g.max()),
                f_flight=f_flight, S=S.tolist(), S0=float(S[0]), delta=float(S.sum() / S[0]) if S[0] != 0 else None,
                S0_per_gap=float(S[0] / g.max()), lag=-o["lag_L"], lag_v8=lv)


def main():
    runs = []
    for a in sys.argv[1:]:
        runs += sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs", a, "*.pstrobe")))
    out = []
    for r in runs:
        m = load_meta(r)
        if m.get("mu", 0.5) < 0.3 or m["muw"] < 0.5 or int(m.get("dim", 2)) != 2: continue
        try:
            out.append(one(r))
        except Exception as e:
            print("skip", os.path.relpath(r, ROOT), e)
    for d in sorted(out, key=lambda d: d["lag"] / d["lag_v8"]):
        print("%-30s G%.1f kn%.0e H%5.1f X%.3f | lag x%.2f | f_flight %.3f | S0 %+.3f S0/gap %+.3f delta %s | S %s" % (
            d["name"], d["G"], d["kn"], d["H"], d["X"], d["lag"] / d["lag_v8"], d["f_flight"], d["S0"], d["S0_per_gap"],
            "%.2f" % d["delta"] if d["delta"] else "-", " ".join("%+.2f" % v for v in d["S"][:6])))
    a = np.log([d["lag"] / d["lag_v8"] for d in out]); b = np.log([max(d["f_flight"], 1e-4) for d in out])
    r = float(np.corrcoef(a, b)[0, 1])
    ref = next(d for d in out if d["name"] == "lagr2d/sweep_s_G2")
    soft = [d for d in out if d["name"].startswith("gx40/g2_k2e5") and d["X"] >= 0.19]
    pw = bool(r >= 0.6 and all(d["f_flight"] >= 1.5 * ref["f_flight"] for d in soft))
    pt = bool(all(d["delta"] and d["delta"] >= 1.5 * ref["delta"] for d in soft))
    score = dict(n=len(out), r_lag_fflight=r, ref_f_flight=ref["f_flight"], ref_delta=ref["delta"],
                 soft={d["name"]: dict(f_flight=d["f_flight"], delta=d["delta"]) for d in soft},
                 P_wall_pull_pass=pw, P_thick_layer_pass=pt)
    print(json.dumps(score, indent=1))
    json.dump(dict(score=score, runs=out), open(os.path.join(ROOT, "results", "wall_pull.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
