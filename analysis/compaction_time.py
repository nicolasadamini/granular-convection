#!/usr/bin/env python3
"""Note 45, P4: does the bed's compaction lead or follow its give-back? Scores P4_time in results/hidden_state_predictions.json.

runs/bi37 (6 seeds x 300 cycles, pstrobe every cycle). Per recorded cycle c:
Hmin_c = 2 x the lowest mean grain height over the 48 bins; drift_c and lag_c (cycle_giveback.per_cycle);
skipped_c (skips.cycles). Each series is standardised within its run; pairs (c, c+k) are kept only when both
cycles were recorded. C(k) = pooled corr(Hmin_c, drift_{c+k}): k > 0 means compaction first.
usage: compaction_time.py   (writes results/compaction_time.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian, skips
from cycle_giveback import per_cycle

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
K = range(-6, 7)


def series(r):
    m, lc = per_cycle(r)
    F = lagrangian.frames(r, m)
    Hmin = 2 * F[:, :48, :, 1].mean(2).min(1)
    _, cs, _ = skips.cycles(r)
    ids = skips.cycle_ids(r, m)
    sk = np.array([c["skipped"] for c in cs], float)
    z = lambda v: (v - v.mean()) / v.std()
    return ids, dict(H=z(Hmin), drift=z(lc[:, 1]), lag=z(lc[:, 0]), skip=sk, H_raw=Hmin)


def pairs(ids, a, b, k):
    pos = {c: i for i, c in enumerate(ids)}
    return [(a[pos[c]], b[pos[c + k]]) for c in ids if c + k in pos]


def main():
    runs = sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs/bi37/*.pstrobe")))
    S = [series(r) for r in runs]
    out = {}
    for x, y in (("H", "drift"), ("H", "lag"), ("H", "skip"), ("drift", "drift")):
        C = {}
        for k in K:
            P = np.array(sum((pairs(ids, s[x], s[y], k) for ids, s in S), []))
            C[k] = float(np.corrcoef(P[:, 0], P[:, 1])[0, 1])
        out["%s_%s" % (x, y)] = C
        print("corr(%s_c, %s_c+k): " % (x, y) + "  ".join("%+d:%+.2f" % (k, C[k]) for k in K))
    C = out["H_drift"]
    after = np.mean([C[k] for k in (1, 2, 3)]); before = np.mean([C[k] for k in (-1, -2, -3)])
    cause = bool(after <= before - 0.1); symptom = bool(before <= after - 0.1)
    print("mean over k = +1..+3 (compaction first) %+.3f, k = -3..-1 (drift first) %+.3f -> %s" % (
        after, before, "cause" if cause else "symptom" if symptom else "neither"))
    # how much compaction does a skipped cycle bring, and how long does it last
    resp = {}
    for k in range(0, 9):
        P = np.array(sum((pairs(ids, s["skip"], s["H_raw"] - s["H_raw"].mean(), k) for ids, s in S), []))
        resp[k] = float(P[P[:, 0] == 1, 1].mean() - P[P[:, 0] == 0, 1].mean())
    print("Hmin after a skipped cycle minus after a flown one (d): " + "  ".join("%d:%+.3f" % kv for kv in resp.items()))
    json.dump(dict(corr=out, after=after, before=before, P4_cause=cause, P4_symptom=symptom, skip_response=resp),
              open(os.path.join(ROOT, "results", "compaction_time.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
