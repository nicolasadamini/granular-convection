#!/usr/bin/env python3
"""Law v8's two halves against every valid grain budget (note 29).

Pools results/lagrangian.json (the K = 4 sets of note 27 and the K = 5 reruns in runs/lagr_k5, which replace
the K = 4 budgets that one parity biased) and results/blind6_check.json (blind6, K = 3; b6_5 is left out, its
bed has period 3). A budget is valid when its grain drift is within 20% (or 0.01 d) of the tracked drift.
Reports the lag and the give-back share E of sharp landings against lag_v8 and giveback_v8, per source, then
refits both on the pool.
usage: grain_pool.py   (writes results/grain_pool.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flight_lag import kappa, gap_ratio, lag_v8, giveback_v8

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def pool():
    L = json.load(open(os.path.join(ROOT, "results/lagrangian.json")))
    redone = {r["name"].split("/")[1] for r in L if r["name"].startswith("lagr_k5/")}
    rows = []
    for r in L:
        s, n = r["name"].split("/")
        if s != "lagr_k5" and n in redone:
            continue
        rows.append(dict(r, dim=3 if s == "lagr3d" or n.startswith("gb3d") else 2,
                         src="fit" if s in ("lagr2d", "lagr3d") else "k5"))
    for q in json.load(open(os.path.join(ROOT, "results/blind6_check.json"))):
        rows.append(dict(name="blind6/" + q["name"], G=q["Gamma"], om=q["omega"], muw=q["muw"], kn=q["kn"], H=q["H"],
                         A=q["Gamma"] / q["omega"] ** 2, lag_L=q["lag_L"], drift_L=q["drift_L"], E_L=q["E_L"],
                         drift_tracked=q["drift"], dim=q["dim"], src="b6"))
    ok = []
    for r in rows:
        if abs(r["drift_L"] / r["drift_tracked"] - 1) > 0.2 and abs(r["drift_L"] - r["drift_tracked"]) > 0.01:
            continue
        r["XX"] = r["H"] * r["om"] / np.sqrt(r["kn"]) / (0.12 if r["dim"] == 2 else 0.09)
        r["Q"] = r["H"] * r["A"] * r["om"]
        r["lag_ratio"] = r["lag_L"] / -lag_v8(r["G"], r["om"], r["muw"], r["H"])
        r["sharp"] = bool(r["XX"] < 0.95 and r["G"] < 3.8)
        r["E_law"] = giveback_v8(r["G"], r["om"], r["H"])
        ok.append(r)
    return rows, ok


def gm(x):
    l = np.log(np.abs(x)); return "×%.2f, rms ×%.2f" % (np.exp(np.median(l)), np.exp(np.sqrt(np.mean(l ** 2))))


def main():
    rows, ok = pool()
    print("valid budgets: %d of %d" % (len(ok), len(rows)))
    for src, lab in [("fit", "note 27 (fit)"), ("k5", "K = 5 reruns"), ("b6", "blind6")]:
        T = [r for r in ok if r["src"] == src and r["G"] < 3.8]; S = [r for r in T if r["sharp"]]
        print("%-14s n %2d  lag grains/v8 %s | sharp n %2d, E gap rms %.3f, mean %+.3f" % (
            lab, len(T), gm([r["lag_ratio"] for r in T]), len(S),
            np.sqrt(np.mean([(r["E_L"] - r["E_law"]) ** 2 for r in S])), np.mean([r["E_L"] - r["E_law"] for r in S])))
    S = [r for r in ok if r["sharp"]]
    for d in (2, 3):
        g = [r["E_L"] - r["E_law"] for r in S if r["dim"] == d]
        print("sharp %dD: n %d, E gap rms %.3f, mean %+.3f" % (d, len(g), np.sqrt(np.mean(np.square(g))), np.mean(g)))
    print("largest E gaps:", ", ".join("%s %+.2f" % (r["name"], r["E_L"] - r["E_law"])
                                      for r in sorted(S, key=lambda r: -abs(r["E_L"] - r["E_law"]))[:5]))
    E = np.array([r["E_L"] for r in S]); Q = np.array([r["Q"] for r in S])
    f = lambda Q0, n: np.sqrt(np.mean((1 / (1 + (Q / Q0) ** n) - E) ** 2))
    b = min((f(Q0, n), Q0, n) for Q0 in np.arange(15, 60, 0.5) for n in np.arange(0.75, 2.51, 0.05))
    print("E refit on %d sharp landings: Q0 %.1f, n %.2f, rms %.3f (law v8: Q0 29, n 1.25, rms %.3f)" % (len(S), b[1], b[2], b[0], f(29, 1.25)))
    T = [r for r in ok if r["G"] < 3.8]
    y = np.log([r["lag_L"] / (-kappa(r["muw"]) * gap_ratio(r["G"]) * r["A"]) for r in T])
    X = np.column_stack([np.ones(len(T)), np.log([r["H"] / 30 for r in T])])
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    print("lag refit on %d: %.3f·(H/30)^%.3f, rms ×%.3f (law v8: 0.89·(H/30)^0.25, rms ×%.3f)" % (
        len(T), np.exp(c[0]), c[1], np.exp(np.sqrt(np.mean((y - X @ c) ** 2))),
        np.exp(np.sqrt(np.mean((y - np.log(0.89) - 0.25 * X[:, 1]) ** 2)))))
    json.dump(ok, open(os.path.join(ROOT, "results/grain_pool.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
