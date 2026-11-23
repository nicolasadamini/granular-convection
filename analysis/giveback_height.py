#!/usr/bin/env python3
"""Landing give-back by height above the floor (note 15).

drift_budget.py splits the mid-band wall drift into the lag built in flight (L) and the share the landing
gives back (E). Here the same split is done in six height bands, then E(z) is fitted per run with
E(z) = E0 exp(-z/ell). Last, a two-length rule (ell = 23 d for sharp landings, rest < 0.36; ell = 10 d
for spread ones) is tested on the mid band: drift = L (1 - <exp(-z/ell)>_{0.2H..0.8H}).
usage: giveback_height.py   (all runs of drift_budget.py; writes results/giveback_height.json)
"""
import json, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL, shear_band as SB
from lib import load_meta

NB = 6


def bands(r):
    x = WL.measured_inputs(r); m = load_meta(r); ph = WL.load_phase(r, m); h = x["H"]; dt = x["T"] / 48
    edges = np.linspace(0, h, NB + 1).astype(int); out = []
    for a, b in zip(edges[:-1], edges[1:]):
        s = slice(a, b)
        with np.errstate(invalid="ignore", divide="ignore"):
            VW = np.nansum(ph["VW"][:, s], 1) / np.nansum(ph["NW"][:, s], 1)
            VC = np.nansum(ph["VC"][:, s], 1) / np.nansum(ph["NC"][:, s], 1)
        rel = np.nan_to_num(VW - VC)
        D = np.r_[0, np.cumsum(np.r_[rel, rel]) * dt]
        L = min(D[j] - D[i] for i in range(48) for j in range(i, i + 49)); dr = D[48]
        out.append(dict(z=(a + b) / 2, L=L, drift=dr, E=(dr - L) / -L if L < -0.03 else None))
    return x["name"], out


def fit(bs):
    z = np.array([b["z"] for b in bs if b["E"] is not None and 0.03 < b["E"] < 1.2 and b["L"] < -0.1])
    E = np.array([b["E"] for b in bs if b["E"] is not None and 0.03 < b["E"] < 1.2 and b["L"] < -0.1])
    if len(z) < 3: return None, None
    p = np.polyfit(z, np.log(E), 1)
    return (-1 / p[0] if p[0] < 0 else None), float(np.exp(p[1]))


def e_mid(H, ell):
    z = np.linspace(0.2 * H, 0.8 * H, 200)
    return float(np.mean(np.exp(-z / ell)))


def main():
    with Pool(6) as P: res = dict(P.map(bands, SB.runs()))
    B = {b["name"]: b for b in json.load(open(os.path.join(WL.ROOT, "results/drift_budget.json")))}
    rows, ratio = [], []
    print("run        Γ    ω    H   rest | E by height band (z: E)                                   | ell  E0  | drift  two-length")
    for name, bs in res.items():
        b = B[name]; ell, E0 = fit(bs)
        pred = None
        if b["lag"] < -0.1:
            pred = b["lag"] * (1 - e_mid(b["H"], 23.0 if b["rest"] < 0.36 else 10.0)); ratio.append(pred / b["drift"])
        rows.append(dict(name=name, G=b["G"], om=b["om"], H=b["H"], muw=b["muw"], rest=b["rest"], bands=bs,
                         ell=ell, E0=E0, drift=b["drift"], pred2=pred))
        print("%-9s %4.1f %4.1f %4.0f %.2f | %s | %s %s | %+.3f %s" % (
            name, b["G"], b["om"], b["H"], b["rest"],
            " ".join("%2.0f:%4.2f" % (q["z"], q["E"]) if q["E"] is not None else "%2.0f:  - " % q["z"] for q in bs),
            "%4.0f" % ell if ell else "   -", "%.2f" % E0 if E0 else "  - ", b["drift"],
            "%+.3f (×%.2f)" % (pred, pred / b["drift"]) if pred else ""))
    r = np.array(ratio)
    print("two-length rule, %d runs: median ×%.2f, rms ×%.2f, range ×%.2f–%.2f" % (
        len(r), np.median(r), np.exp(np.sqrt(np.mean(np.log(r) ** 2))), r.min(), r.max()))
    json.dump(rows, open(os.path.join(WL.ROOT, "results/giveback_height.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
