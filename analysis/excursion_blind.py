#!/usr/bin/env python3
"""Note 43: blind test of lag = 1.29 · lag_v8 · excursion / gap_ball on runs/ex43.
Scores results/excursion_blind_predictions.json; writes results/excursion_blind.json.
excursion as analysis/band_excursion.py (box-frame range of the band's mean displacement over the cycle).
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import early_lag
from flight_lag import gap_ratio, law_v8
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
K = 1.29


def main():
    out = []
    for r in sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs", "ex43", "*.pstrobe"))):
        m = load_meta(r); d = early_lag.one(r)
        b, lo = np.array(d["b"]), np.array(d["bot"])
        gb = gap_ratio(m["Gamma"]) * m["Gamma"] / m["omega"] ** 2
        ex = float(b.max() - b.min()); pred = K * d["lag_v8"] * ex / gb
        import lagrangian
        o = lagrangian.one(r)
        out.append(dict(name=d["name"], G=d["G"], om=m["omega"], kn=d["kn"], muw=d["muw"], H=d["H"], X=d["X"],
                        excursion=ex, bottom=float(lo.max() - lo.min()), gap_ball=gb, lag=d["lag"], lag_v8=d["lag_v8"],
                        pred=pred, drift=o["drift_tracked"], drift_v8=law_v8(m["Gamma"], m["omega"], m["muw"], d["H"], kn=m["kn"])))
    for d in out:
        print("%-28s G%.2f w%.0f kn%.0e muw%.1f H%5.1f X%.3f | excursion %.2f bottom %.2f ball %.2f | lag %.3f: rule %.3f (x%.2f) law v8 %.3f (x%.2f) | drift %+.3f v8 %+.3f" % (
            d["name"], d["G"], d["om"], d["kn"], d["muw"], d["H"], d["X"], d["excursion"], d["bottom"], d["gap_ball"], d["lag"],
            d["pred"], d["lag"] / d["pred"], d["lag_v8"], d["lag"] / d["lag_v8"], d["drift"], d["drift_v8"]))
    er = np.log([d["lag"] / d["pred"] for d in out]); ev = np.log([d["lag"] / d["lag_v8"] for d in out])
    n_in = int(np.sum(np.abs(er) <= np.log(1.25)))
    score = dict(n=len(out), rule_within=n_in, rms_rule=float(np.sqrt(np.mean(er ** 2))), rms_v8=float(np.sqrt(np.mean(ev ** 2))),
                 law_v8_within=int(np.sum(np.abs(ev) <= np.log(1.25))))
    score["P_blind_pass"] = bool(n_in >= 6 and score["rms_rule"] < score["rms_v8"])
    print(score)
    json.dump(dict(score=score, runs=out), open(os.path.join(ROOT, "results", "excursion_blind.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
