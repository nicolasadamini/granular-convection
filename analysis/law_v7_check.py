#!/usr/bin/env python3
"""Law v6 against law v7 (note 26) and law v8 (note 27, spread factor 0.75) on every run with a tracked wall drift: the flight_lag sets (2D, 3D slabs,
cylinders), the landing map and stiffness series (note 22), gb3d (note 24) and the blind tests (notes 23,
25, 26). Also the measured lag against law v4's lag, with and without the depth factor.
Range: 2 ≤ Γ ≤ 4, μw ≥ 0.3, kn ≥ 5e5, 2D boxes W ≥ 12, drift < −0.005 d per cycle.
usage: law_v7_check.py   (writes results/law_v7_check.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flight_lag import law_v6, law_v7, law_v8, kappa, gap_ratio, depth_factor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = lambda f: json.load(open(os.path.join(ROOT, "results", f)))


def rows():
    rs = {}
    for r in R("flight_lag.json")["runs"]:
        rs[r["name"]] = dict(name=r["name"], src="flight_lag", dim=r["dim"], G=r["G"], om=r["om"], mw=r["muw"], H=r["H"], lag=r["lag"], drift=r["drift"], kn=5e5, W=r["W"])
    lm = R("landmap.json"); lm = lm if isinstance(lm, list) else lm["runs"]
    for r in lm:
        rs[r["name"]] = dict(name=r["name"], src="landmap", dim=r["dim"], G=3.0, om=r["om"], mw=0.5, H=r["H"], lag=r["lag"], drift=r["drift"], kn=r["kn"], W=r["W"])
    gb = R("gb3d_check.json")
    for r in (gb["runs"] if isinstance(gb, dict) and "runs" in gb else []):
        if "drift" in r and "lag" in r:          # all 3D runs, names relative to runs/
            rs[r["name"]] = dict(name=r["name"], src=r["name"].split("/")[0], dim=3, G=r["G"], om=r["om"], mw=r["muw"], H=r["H"], lag=r["lag"], drift=r["drift"], kn=r["kn"], W=r["W"])
    for s, d in [("blind3", 3), ("blind4", 3), ("blind5", 2)]:
        if not os.path.exists(os.path.join(ROOT, "results", s + "_check.json")): continue
        for q in R(s + "_check.json"):
            rs[s + "/" + q["name"]] = dict(name=s + "/" + q["name"], src=s, dim=d, G=q["Gamma"], om=q["omega"], mw=q["muw"], H=q["H"], lag=q["lag"], drift=q["drift"], kn=q.get("kn", 5e5), W=20)
    return [r for r in rs.values() if r["name"] not in ("mw/n_0.5", "wallc/w_norot") and 2 <= r["G"] <= 4 and r["mw"] >= 0.3 and r["kn"] >= 5e5 and r["drift"] < -0.005
            and not (r["dim"] == 2 and r["W"] < 12)]


def gm(x):
    l = np.log(np.abs(x)); return "median ×%.2f, rms ×%.2f (n = %d)" % (np.exp(np.median(l)), np.exp(np.sqrt(np.mean(l ** 2))), len(l))


def main():
    rs = rows(); gr = {}
    for r in rs:
        g = gr.setdefault(r["G"], gap_ratio(r["G"])); A = r["G"] / r["om"] ** 2
        r["lag_v4"] = -kappa(r["mw"]) * g * A; r["lag_v7"] = r["lag_v4"] * depth_factor(r["G"], r["H"])
        r["v6"] = law_v6(r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"], g)
        r["v7"] = law_v7(r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"], g)
        r["v8"] = law_v8(r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"], g, 0.75)
    for nm, sel in [("2D", lambda r: r["dim"] == 2), ("3D", lambda r: r["dim"] == 3),
                    ("2D, kn > 5e5", lambda r: r["dim"] == 2 and r["kn"] > 5e5), ("H < 20", lambda r: r["H"] < 20),
                    ("H ≥ 40", lambda r: r["H"] >= 40), ("|drift| ≥ 0.05", lambda r: r["drift"] < -0.05),
                    ("|drift| ≥ 0.15", lambda r: r["drift"] < -0.15), ("|drift| < 0.05", lambda r: r["drift"] > -0.05), ("blind5 (2D)", lambda r: r["src"] == "blind5"),
                    ("blind3 + blind4 (3D)", lambda r: r["src"] in ("blind3", "blind4"))]:
        s = [r for r in rs if sel(r)]
        if not s: continue
        print(nm)
        print("  lag: law v4 / measured  ", gm([r["lag_v4"] / r["lag"] for r in s]), "| with depth factor", gm([r["lag_v7"] / r["lag"] for r in s]))
        print("  drift: law v6 / measured", gm([r["v6"] / r["drift"] for r in s]), "| law v7", gm([r["v7"] / r["drift"] for r in s]),
              "| law v8", gm([r["v8"] / r["drift"] for r in s]))
    json.dump(rs, open(os.path.join(ROOT, "results/law_v7_check.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
