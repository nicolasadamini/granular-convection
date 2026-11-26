#!/usr/bin/env python3
"""Note 44: the bed as a driven 1D column (sim/chain.c), calibrated on 2D drop tests, predicts how far the bed's
middle moves compared with its bottom. Scores results/column_model_predictions.json.

1. Calibration (runs/drop39, 2D only): for each drop run, a chain of round(H) layers with k = alpha*kn and
   c = zeta*sqrt(2k) is dropped from the same height. t_decel and e_eff use drop_test.one's definitions.
   alpha and zeta are chosen on a grid to match the runs' t_decel (rms of the log ratio) and their mean e_eff.
2. Prediction: each shaken 2D run of results/band_excursion.json and results/excursion_blind.json is run as a
   chain (round(H) layers, its Γ, ω, kn), 60 cycles, last 30 averaged; amp = range of the 20–80% layers' mean
   position over range of the bottom layer (box frame), against the measured excursion/bottom.
usage: column_model.py   (writes results/column_model.json)
"""
import json, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import glob
from concurrent.futures import ThreadPoolExecutor
from drop_test import one as drop_one

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHAIN = os.path.join(ROOT, "sim", "chain")


def fstr(x):
    return "%.10g" % float(x)


def drop_model(n, k, c, h):
    out = subprocess.run([CHAIN, "drop", str(n), fstr(k), fstr(c), fstr(h), "20"], capture_output=True, text=True).stdout
    a = np.array([[float(x) for x in l.split()] for l in out.splitlines()])
    t, com, v, bot = a.T
    ic = int(np.argmax(bot - bot[-1] < 0.2)); vin = v[max(ic - 1, 0)]
    i0 = ic + int(np.argmax(v[ic:] > -0.05 * abs(vin)))
    return float(t[i0] - t[ic]), float(v[ic:].max() / abs(vin))


def shake_model(n, k, c, G, w, cyc=60, avg=30):
    out = subprocess.run([CHAIN, "shake", str(n), fstr(k), fstr(c), fstr(G), fstr(w), str(cyc), str(avg)],
                         capture_output=True, text=True).stdout
    a = np.array([[float(x) for x in l.split()] for l in out.splitlines()])
    b, m = a[:, 1], a[:, 2]
    return float((m.max() - m.min()) / (b.max() - b.min())), float(m.max() - m.min()), float(b.max() - b.min())


def main():
    drops = [drop_one(r) for r in sorted(set(f[:-8] for f in glob.glob(os.path.join(ROOT, "runs/drop39/d2_*.pstrobe"))))]
    tgt_e = float(np.mean([d["e_eff"] for d in drops]))
    print("drop targets: %d runs, mean e_eff %.3f" % (len(drops), tgt_e))
    best = None
    grid = [(a, z) for a in (0.03, 0.06, 0.1, 0.2, 0.4, 0.7, 1.0) for z in (0.03, 0.1, 0.3, 0.6, 1.0)]

    def score(az):
        a, z = az; res = []
        for d in drops:
            k = a * d["kn"]; res.append(drop_model(int(round(d["H"])), k, z * np.sqrt(2 * k), d["drop"]))
        tl = np.array([r[0] for r in res]); ee = np.array([r[1] for r in res])
        et = float(np.sqrt(np.mean(np.log(tl / np.array([d["t_decel"] for d in drops])) ** 2)))
        return a, z, et, float(ee.mean())
    with ThreadPoolExecutor(4) as ex:
        sc = list(ex.map(score, grid))
    for a, z, et, ee in sc:
        print("  alpha %.4f zeta %.2f: t_decel rms log %.3f, mean e_eff %.3f" % (a, z, et, ee))
    a, z, et, ee = min(sc, key=lambda s: s[2] + abs(np.log(s[3] / tgt_e)))
    print("chosen alpha %.4f zeta %.2f (t rms %.3f, e_eff %.3f vs %.3f)" % (a, z, et, ee, tgt_e))
    runs = json.load(open(os.path.join(ROOT, "results/band_excursion.json")))["runs"] + \
        json.load(open(os.path.join(ROOT, "results/excursion_blind.json")))["runs"]
    from lib import load_meta

    def pred(d):
        m = load_meta(os.path.join(ROOT, "runs", d["name"])); k = a * m["kn"]
        amp, ex, bo = shake_model(int(round(d["H"])), k, z * np.sqrt(2 * k), m["Gamma"], m["omega"])
        return dict(name=d["name"], G=m["Gamma"], om=m["omega"], kn=m["kn"], H=d["H"], X=d["X"], amp_model=amp,
                    amp_meas=d["excursion"] / d["bottom"], ex_model=ex, bot_model=bo, ex_meas=d["excursion"], bot_meas=d["bottom"])
    with ThreadPoolExecutor(4) as ex:
        out = list(ex.map(pred, runs))
    for d in sorted(out, key=lambda d: d["amp_meas"]):
        print("%-30s G%.2f w%.0f kn%.0e H%5.1f X%.3f | amp measured %.2f model %.2f | middle %.2f/%.2f bottom %.2f/%.2f (meas/model)" % (
            d["name"], d["G"], d["om"], d["kn"], d["H"], d["X"], d["amp_meas"], d["amp_model"], d["ex_meas"], d["ex_model"],
            d["bot_meas"], d["bot_model"]))
    lm = np.log([d["amp_model"] for d in out]); lx = np.log([d["amp_meas"] for d in out])
    r = float(np.corrcoef(lm, lx)[0, 1]); within = float(np.mean(np.abs(lm - lx) <= np.log(1.18)))
    big = [d for d in out if d["G"] == 2 and d["X"] >= 0.18 and (d["name"].startswith("gx40") or d["name"] in ("ex43/e1_G2_k5e5_H66", "ex43/e6_G2_k2e5_H44_muw1"))] + \
          [d for d in out if d["name"] == "ex43/e4_G2.25_k2e5_H66"]
    small = [d for d in out if d["G"] == 3 and d["X"] <= 0.1]
    p3 = bool(all(d["amp_model"] >= 1.35 for d in big) and all(d["amp_model"] <= 1.25 for d in small))
    score = dict(alpha=a, zeta=z, t_rms=et, e_eff_model=ee, e_eff_target=tgt_e, n=len(out), r=r, share_within=within,
                 P1=bool(r >= 0.6), P2=bool(within >= 0.7), P3=p3, big_model=[round(d["amp_model"], 2) for d in big],
                 small_model_range=[round(min(d["amp_model"] for d in small), 2), round(max(d["amp_model"] for d in small), 2)])
    print(score)
    json.dump(dict(score=score, runs=out), open(os.path.join(ROOT, "results", "column_model.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
