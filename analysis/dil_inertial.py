#!/usr/bin/env python3
"""Note 63: what sets the spread bed's dilation -- an impact inertial number.

dil = h_spread/h_sharp - 1 (note 62). Candidate law, grafted from dense-granular rheology (dilatancy grows with
the inertial number I = shear rate x d / sqrt(P/rho)): at landing the bed's velocity changes by the impact speed
v over its height H under a pressure ~ rho g H, so I = v d / (H sqrt(g H)) and, at small I, dil = k I^2.
v = ideal inelastic ball's landing speed relative to the plate = A omega u(Gamma). Units d = g = 1.

Competitors (all fitted on the same 53 in-sample pairs):
  M_I : dil = k v^2 / H^3             (k = 49.1)
  M_v : dh  = c v^2, dil = c v^2 / H   (c = 0.0627; energy-like, no depth dependence of dh)
  M_62: note 62's dil = 0.1296 - 0.1764 ln A - 0.2408 ln Gamma + 0.1907 ln gap
H is the measured bed height of the sharp run (as X uses the measured height).

usage:
  dil_inertial.py fit     in-sample pairs of notes 51-62 -> results/dil_inertial_fit.json (descriptive)
  dil_inertial.py score   blind runs/n63, runs/n63_3d -> results/dil_inertial_blind.json
                          (frozen in results/note63_predictions.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import return_map as rm
from f_dilation import load, B_DIL, dil_pred as dil62

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIT_SETS = ("xstar51", "xstar51_3d", "spread52", "spread52_3d", "n58", "n58_3d", "n61", "n61_3d", "n62", "n62_3d", "n62m")
BLIND_SETS = ("n63", "n63_3d")
K_I = 49.1
C_V = 0.0627


def u_land(G):
    """Ideal inelastic ball: landing speed relative to the plate, in units of A omega."""
    p0 = math.asin(1 / G); D = np.linspace(1e-4, 4 * np.pi, 40001)
    g = np.sin(p0) + np.cos(p0) * D - D ** 2 / (2 * G) - np.sin(p0 + D)
    i = np.where(g < 0)[0][0]
    return float(abs(np.cos(p0) - D[i] / G - np.cos(p0 + D[i])))


def pairs(R):
    P = []
    for k, sp in R.items():
        for a, b in (("_spread_", "_sharp_"), ("_soft_", "_stiff_")):
            sh = R.get(k.replace(a, b)) if a in k else None
            if not sh: continue
            valid = sh["landing"] in ("sharp", "between") and sp["landing"] in ("spread", "between") and sh["E"] > 0 and sp["E"] > 0
            v = sp["A"] * sp["omega"] * u_land(sp["G"]); H = sh["h"]
            d = dict(spread=k, setting=k.rsplit("_s", 1)[0], dim=sp["dim"], G=sp["G"], A=sp["A"], gap=sp["gap"], v=v, H=H,
                     I=v / (H * math.sqrt(H)), valid=bool(valid), dil=sp["h"] / H - 1,
                     dil_I=K_I * v ** 2 / H ** 3, dil_v=C_V * v ** 2 / H, dil_62=dil62(sp["A"], sp["G"], sp["gap"]),
                     f_obs=sp["E"] / sh["E"] if sh["E"] > 0 and sp["E"] > 0 else None)
            d.update(f_dil=math.exp(-B_DIL * d["dil"]), f_I=math.exp(-B_DIL * d["dil_I"]), f_62=math.exp(-B_DIL * max(d["dil_62"], 0)))
            P.append(d)
    return P


def rms(x):
    return float(np.sqrt(np.mean(np.square(x)))) if len(x) else None


def rms_f(V, key):
    return rms([math.log((p[key] if isinstance(key, str) else key) / p["f_obs"]) for p in V])


def fit():
    R = load(FIT_SETS); P = pairs(R); V = [p for p in P if p["valid"]]
    dil = np.array([p["dil"] for p in V]); v = np.array([p["v"] for p in V]); H = np.array([p["H"] for p in V])
    k = float(np.exp(np.mean(np.log(dil) - np.log(v ** 2 / H ** 3))))
    c = float(np.exp(np.mean(np.log(dil * H) - 2 * np.log(v))))
    X = np.column_stack([np.ones(len(V)), np.log(v), np.log(H)])
    free = np.linalg.lstsq(X, np.log(dil * H), rcond=None)[0]
    out = dict(n_valid=len(V), k_I=k, c_v=c, free_dh_fit=dict(const=float(free[0]), v_exp=float(free[1]), H_exp=float(free[2])),
               rms_dil_I=rms(dil - K_I * v ** 2 / H ** 3), rms_dil_v=rms(dil - C_V * v ** 2 / H),
               rms_dil_62=rms([p["dil"] - p["dil_62"] for p in V]), sd_dil=float(dil.std()),
               rms_logdil_I=rms(np.log(dil / (K_I * v ** 2 / H ** 3))),
               rms_f_I=rms_f(V, "f_I"), rms_f_62=rms_f(V, "f_62"), rms_f_075=rms_f(V, 0.75), rms_f_dil=rms_f(V, "f_dil"),
               H_range=[float(H.min()), float(H.max())], v_range=[float(v.min()), float(v.max())])
    print(json.dumps(out, indent=1))
    json.dump(dict(summary=out, pairs=P), open(os.path.join(ROOT, "results", "dil_inertial_fit.json"), "w"), indent=1, default=float)


def score():
    R = load(BLIND_SETS); P = pairs(R); V = [p for p in P if p["valid"]]
    S = dict(n_pairs=len(P), n_valid=len(V))
    for m in ("I", "v", "62"): S["rms_dil_" + m] = rms([p["dil"] - p["dil_" + m] for p in V])
    S["G1"] = dict(pass_=bool(V and S["rms_dil_I"] < S["rms_dil_v"] and S["rms_dil_I"] < S["rms_dil_62"]))
    # G2: 2D depth ratio at equal v (settings named n63_2d_v20_H18 etc.)
    g2 = {}
    for lev in ("v20", "v32"):
        lo = [p["dil"] for p in V if p["dim"] == 2 and "_%s_H18_" % lev in p["spread"]]
        hi = [p["dil"] for p in V if p["dim"] == 2 and "_%s_H45_" % lev in p["spread"]]
        if lo and hi and min(lo + hi) > 0:
            g2[lev] = float(math.exp(np.mean(np.log(lo)) - np.mean(np.log(hi))))
    S["G2"] = dict(ratios=g2, pass_=bool(g2 and all(r >= 6 for r in g2.values())))
    S["G3"] = dict(rms_f_I=rms_f(V, "f_I"), rms_f_62=rms_f(V, "f_62"), rms_f_075=rms_f(V, 0.75))
    S["G3"]["pass_"] = bool(V and S["G3"]["rms_f_I"] < S["G3"]["rms_f_075"] and S["G3"]["rms_f_I"] < S["G3"]["rms_f_62"])
    S["G4"] = dict(rms_f_dil=rms_f(V, "f_dil")); S["G4"]["pass_"] = bool(V and S["G4"]["rms_f_dil"] <= 0.20)
    d3 = [math.log(p["dil"] / p["dil_I"]) for p in V if p["dim"] == 3 and p["dil"] > 0]
    S["G5"] = dict(n=len(d3), mean_log=float(np.mean(d3)) if d3 else None, pass_=bool(d3 and abs(np.mean(d3)) <= 0.35))
    for p in P:
        print("%-34s valid %-5s H %.1f v %.2f dil %+.4f | I %.4f v %.4f 62 %.4f | f_obs %s f_dil %.2f f_I %.2f f_62 %.2f" % (
            p["spread"], p["valid"], p["H"], p["v"], p["dil"], p["dil_I"], p["dil_v"], p["dil_62"],
            "%.2f" % p["f_obs"] if p["f_obs"] else "-", p["f_dil"], p["f_I"], p["f_62"]))
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, pairs=P, runs=list(R.values())), open(os.path.join(ROOT, "results", "dil_inertial_blind.json"), "w"),
              indent=1, default=float)


if __name__ == "__main__":
    {"fit": fit, "score": score}[sys.argv[1]]()
