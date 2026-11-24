#!/usr/bin/env python3
"""How much does a sharp 3D landing give back? (note 24)

Compares runs/gb3d with results/gb3d_predictions.json (two cap forms, committed before the runs), then scores
law v6's landing rule and two alternatives on every 3D run at μw ≥ 0.3, Γ ≤ 4 (slab and cylinder):
  - v6: the 2D cap G_max = k(Γ)/H, k = 5.9 (Γ − 1.5) d², crossover X* = 0.09 (note 23);
  - c/H²: G_max = 104 (Γ − 1.5)/H² (fitted on runs/gb3d after the test);
  - c/H²·A: the same times min(1, A/0.75 d).
usage: gb3d.py   (writes results/gb3d_check.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
import wall_layer as WL
from landmap import one, meta
from flight_lag import kappa, gap_ratio, k_cap
from giveback_height import e_mid

ROOT = WL.ROOT


def load(r):
    m = meta(r)
    if m.get("dim") != 3 or m.get("Gamma", 3) > 4 or m.get("muw", 0) < 0.3:
        return None
    x = one(r)
    if x:
        x.update(G=m["Gamma"], muw=m["muw"], A=m["Gamma"] / m["omega"] ** 2)
    return x


def law(x, form, Xs=0.09):
    G, om, mw, H, A = x["G"], x["om"], x["muw"], x["H"], x["A"]
    L = kappa(mw) * gap_ratio(G) * G / om ** 2
    if H * om / math.sqrt(x["kn"]) >= Xs:
        return -L * (1 - e_mid(H, 10.0))
    g = {"v6": k_cap(G) / H, "c/H2": 104 * (G - 1.5) / H ** 2, "c/H2·A": 104 * (G - 1.5) * min(1, A / 0.75) / H ** 2}[form]
    return -(L - g * (1 - math.exp(-L / g)))


def kfit(gb, lag, H, pw):
    if not 0 < gb < -lag:
        return float("nan")
    lo, hi = 1e-3, 1e5
    for _ in range(100):
        m = (lo * hi) ** 0.5; g = m / H ** pw
        lo, hi = (m, hi) if g * (1 - math.exp(lag / g)) < gb else (lo, m)
    return m


def main():
    p = json.load(open(os.path.join(ROOT, "results/gb3d_predictions.json")))
    print("pre-registered: measured E against the two cap forms (calibrated on d_ref before the runs)")
    print("run           H     X     landing (from, peak) | lag meas / law v4  E     given back | E: k/H  c/H² | k fit (1/H)  c fit (1/H²)")
    calls = dict(k=0, c=0)
    for q in p["runs"]:
        x = one(os.path.join(ROOT, "runs/gb3d", q["name"]))
        if x is None:
            print("%-13s not run yet" % q["name"]); continue
        gb = x["E"] * -x["lag"]; ek, ec = q["cap_k_over_H"]["E"], q["cap_c_over_H2"]["E"]
        if abs(ek - x["E"]) < abs(ec - x["E"]) - 0.005: calls["k"] += 1
        elif abs(ec - x["E"]) < abs(ek - x["E"]) - 0.005: calls["c"] += 1
        print("%-13s %5.1f %.3f %-7s (%2d, %4.1f) | %+.3f / %+.3f    %.2f  %.3f      | %.2f    %.2f | %5.2f        %6.1f" % (
            q["name"], x["H"], x["X"], x["regime"], x["floor_on"], x["floor_peak"], x["lag"], q["lag_law_v4"], x["E"], gb, ek, ec,
            kfit(gb, x["lag"], x["H"], 1), kfit(gb, x["lag"], x["H"], 2)))
    print("closer: k/H %d, c/H² %d" % (calls["k"], calls["c"]))
    rs = [mf[:-5] for mf in sorted(glob.glob(os.path.join(ROOT, "runs/*/*.meta"))) if os.path.exists(mf[:-5] + ".phase") and "/test" not in mf]
    with Pool(6) as P:
        rows = [x for x in P.map(load, rs) if x and x["drift"] < -0.005]
    def sc(f, sel=lambda x: True):
        e = np.array([math.log(f(x) / x["drift"]) for x in rows if sel(x)])
        return float(np.exp(np.median(e))), float(np.exp(np.sqrt(np.mean(e ** 2)))), len(e)
    print("\nlaw against the tracked wall drift, 3D runs with drift < −0.005 (lag from law v4):")
    scores = {}
    for form in ("v6", "c/H2", "c/H2·A"):
        scores[form] = {lab: sc(lambda x: law(x, form), s_) for lab, s_ in [
            ("all", lambda x: True), ("sharp", lambda x: x["regime"] == "sharp"),
            ("blind3", lambda x: "blind3" in x["name"]), ("gb3d", lambda x: "gb3d" in x["name"])]}
        print("  %-7s " % form + " | ".join("%s: median ×%.2f, rms ×%.2f (n = %d)" % (k_, *v) for k_, v in scores[form].items()))
    print("\nlaw v6 / measured, 3D runs by X = H·ω/√kn:")
    for x in sorted(rows, key=lambda x: x["X"]):
        print("  X = %.3f  %-24s Γ %.1f  ω %.1f  H %5.1f  %-7s E %.2f  ×%.2f" % (x["X"], x["name"], x["G"], x["om"], x["H"], x["regime"], x["E"], law(x, "v6") / x["drift"]))
    json.dump(dict(calls=calls, scores=scores, runs=rows), open(os.path.join(ROOT, "results/gb3d_check.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
