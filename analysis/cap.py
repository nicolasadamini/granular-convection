#!/usr/bin/env python3
"""Does a sharp landing give back a capped amount of the lag (~0.3 d), or a fixed share? (note 20)

Compares runs/cap with results/cap_predictions.json, committed before the runs. Then lists the amount
given back per landing, (wall − centre drift) − lag in d, for every 2D and 3D run at μw = 0.5
(results/flight_lag.json and results/depth.json), split by landing type.
Then fits the capped give-back of note 20 on the Γ = 3 2D sharp landings:
    given back = G_max · (1 − exp(−|lag| / G_max)),  G_max = k / H,
and compares it with the ℓ = 23 d rule (note 15), and k across Γ, 3D and narrow boxes.
usage: cap.py   (writes results/cap_check.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
from lib import wall_drift
from drift_budget import budget
from depth import floor_contact
from giveback_height import e_mid

ROOT = WL.ROOT


def main():
    pred = {p["name"]: p for p in json.load(open(os.path.join(ROOT, "results/cap_predictions.json")))["runs"]}
    out = []
    print("run           ω    H  | lag     drift (tracked)   given back  E    | floor from  peak | cap says        share says")
    for name, p in pred.items():
        r = os.path.join(ROOT, "runs/cap", name)
        if not os.path.exists(r + ".phase"):
            print("%-12s not run yet" % name); continue
        b = budget(r); u, du = wall_drift(r); f = floor_contact(r); gb = b["drift"] - b["lag"]
        out.append(dict(name=name, om=b["om"], H=b["H"], lag=b["lag"], drift=u, err=du, given_back=gb, E=b["E"], **f,
                        cap=p["cap"], share=p["share"]))
        print("%-12s %.1f %4.0f | %+.3f  %+.3f ± %.3f    %.3f      %.2f | %2d          %.1f  | %s | %s" % (
            name, b["om"], b["H"], b["lag"], u, du, gb, b["E"], f["floor_on"], f["floor_peak"], p["cap"], p["share"]))
    # every earlier run: amount given back per landing against the lag
    fl = json.load(open(os.path.join(ROOT, "results/flight_lag.json")))["runs"]
    dp = json.load(open(os.path.join(ROOT, "results/depth.json")))["depth"]
    rows = [dict(name=r["name"], G=r["G"], om=r["om"], H=r["H"], W=r["W"], dim=r["dim"], lag=r["lag"], gb=r["bdrift"] - r["lag"],
                 sharp=r["rest"] < 0.36) for r in fl if r["muw"] == 0.5 and r["G"] <= 4]
    rows += [dict(name="depth/" + q["name"], G=3.0, om=q["om"], H=q["H"], W=20, dim=2, lag=q["lag"], gb=-q["lag"] * q["E"],
                  sharp=q["floor_on"] >= 37) for q in dp]
    rows += [dict(name="cap/" + q["name"], G=3.0, om=q["om"], H=q["H"], W=20, dim=2, lag=q["lag"], gb=q["given_back"],
                  sharp=q["floor_on"] >= 37) for q in out]
    print("\nΓ = 3, 2D, W ≥ 10, sharp landings: amount given back against the lag")
    print("run                    ω    H  |  lag     given back   E")
    sel = [r for r in rows if r["G"] == 3.0 and r["dim"] == 2 and r["W"] >= 10 and r["sharp"] and r["H"] <= 36]
    for r in sorted(sel, key=lambda r: r["lag"], reverse=True):
        print("%-22s %.1f %4.0f | %+.3f   %.3f      %.2f" % (r["name"], r["om"], r["H"], r["lag"], r["gb"], r["gb"] / -r["lag"]))
    # capped give-back: fit k, compare with the ℓ = 23 d rule
    def gb_cap(r, k):
        gm = k / r["H"]; return gm * (1 - np.exp(-r["lag"] * -1 / gm))
    fit = [r for r in sel if r["lag"] + r["gb"] < -0.02]                      # drift above 0.02 d per cycle
    ks = np.linspace(4, 16, 121)
    rms = [np.sqrt(np.mean([np.log((-r["lag"] - gb_cap(r, k)) / (-r["lag"] - r["gb"])) ** 2 for r in fit])) for k in ks]
    k = float(ks[int(np.argmin(rms))])
    def score(sel_, f):
        e = np.array([np.log(f(r) / (-r["lag"] - r["gb"])) for r in sel_ if r["lag"] + r["gb"] < -0.02])
        return "median ×%.2f, rms ×%.2f, range ×%.2f–%.2f (n = %d)" % (np.exp(np.median(e)), np.exp(np.sqrt(np.mean(e ** 2))), np.exp(e.min()), np.exp(e.max()), len(e))
    cap_f = lambda r: -r["lag"] - gb_cap(r, k); l23 = lambda r: -r["lag"] * (1 - e_mid(r["H"], 23.0))
    print("\ncapped give-back, G_max = k / H, fitted on Γ = 3 2D sharp landings: k = %.1f d²" % k)
    print("  drift, cap rule  ", score(fit, cap_f))
    print("  drift, ℓ = 23 d  ", score(fit, l23))
    big = [r for r in fit if -r["lag"] > 0.8]
    print("  large lag (> 0.8 d): cap", score(big, cap_f), "| ℓ = 23 d", score(big, l23))
    print("\nsame k elsewhere (drift, cap rule):")
    for nm, s_ in [("Γ = 2–2.5, 2D", lambda r: r["G"] in (2.0, 2.5) and r["dim"] == 2 and r["sharp"]),
                   ("3D slab and cylinder", lambda r: r["dim"] == 3 and r["sharp"]),
                   ("2D, W < 10", lambda r: r["dim"] == 2 and r["W"] < 10 and r["G"] == 3.0)]:
        print("  %-22s" % nm, score([r for r in rows if s_(r)], cap_f))
    print("\nk that fits each run, by Γ (2D sharp, W ≥ 10):")
    for G in [2.0, 2.5, 3.0]:
        kk = []
        for r in rows:
            if r["G"] != G or r["dim"] != 2 or not r["sharp"] or r["W"] < 10 or not 0 < r["gb"] < -r["lag"]: continue
            lo, hi = 1e-3, 1e3
            for _ in range(100):
                m = (lo * hi) ** 0.5
                lo, hi = (m, hi) if gb_cap(r, m) < r["gb"] else (lo, m)
            kk.append(m)
        print("  Γ = %.1f: median %.1f d² (n = %d)" % (G, np.median(kk), len(kk)))
    json.dump(dict(cap_runs=out, sharp_gamma3=sel, k=k), open(os.path.join(ROOT, "results/cap_check.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
