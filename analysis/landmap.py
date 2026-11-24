#!/usr/bin/env python3
"""Where does the landing switch from sharp to spread? (note 22)

Compares runs/landmap3d, runs/landmap2d and runs/landmap_kn with results/landmap_predictions.json,
committed before the runs. Two hypotheses for the crossover depth H*:
  - fixed depth: H* ≈ 40 d (note 19);
  - wave transit: H* = 40·sqrt(kn/5e5)·(2/ω) d (an elastic wave crosses the bed in a fixed share of the cycle).
Then lists every Γ = 3, μw = 0.5 run (2D W ≥ 12 and 3D) with its landing type and the wave-transit number
X = H·ω / sqrt(kn) (in d, units of sqrt(g/d) and mg/d), and law v5 with each choice of H*.
usage: landmap.py   (writes results/landmap.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
import wall_layer as WL
from depth import floor_contact
from drift_budget import budget
from lib import wall_drift
from flight_lag import law_v5, law_v6, kappa, gap_ratio

ROOT = WL.ROOT


def meta(r):
    m = {}
    for line in open(r + ".meta"):
        p = line.split()
        if len(p) == 2:
            try:
                m[p[0]] = float(p[1])
            except ValueError:
                pass
    return m


def regime(f):
    if f["floor_on"] >= 38 and f["floor_peak"] >= 6:
        return "sharp"
    if f["floor_on"] <= 35 and f["floor_peak"] <= 5:
        return "spread"
    return "between"


def one(r):
    m = meta(r)
    try:
        f = floor_contact(r); b = budget(r); u, du = wall_drift(r)
    except Exception:
        return None
    kn = m.get("kn", 5e5)
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=int(m.get("dim", 2)), om=m["omega"], kn=kn,
                W=m.get("W", 20), H=b["H"], lag=b["lag"], E=b["E"], drift=u, err=du, **f, regime=regime(f),
                X=b["H"] * m["omega"] / math.sqrt(kn))


def selected():
    out = []
    for mf in sorted(glob.glob(os.path.join(ROOT, "runs/*/*.meta"))):
        r = mf[:-5]
        if not os.path.exists(r + ".phase"):
            continue
        m = meta(r)
        if m.get("Gamma") != 3 or m.get("muw") != 0.5 or m.get("mu", .5) != .5 or m.get("e", .8) != .8:
            continue
        if m.get("tilt", 0) or m.get("periodic", 0) or m.get("rwall", 0) or m.get("D", 0) or m.get("Ifac", 1) != 1:
            continue
        if m.get("W", 20) < 12 or "test" in r:
            continue
        out.append(r)
    return out


def main():
    pred = json.load(open(os.path.join(ROOT, "results/landmap_predictions.json")))
    with Pool(6) as p:
        rows = [x for x in p.map(one, selected()) if x]
    by = {x["name"]: x for x in rows}
    print("pre-registered runs: measured landing against the two hypotheses")
    print("run                       dim  ω   kn      H   | from peak  E    | measured  fixed-depth  wave-transit")
    score = dict(fixed=[0, 0], wave=[0, 0])
    plist = [(p_, "landmap3d" if p_["dim"] == 3 else "landmap2d") for p_ in pred["runs"]]
    plist += [(p_, "landmap_kn") for p_ in pred["kn_series"]["runs"]]
    for p_, s in plist:
        nm = p_["name"] if s != "landmap_kn" else "n_k%s_N%d" % (("%.0e" % p_["kn"]).replace("e+0", "e"), p_["N"])
        q = by.get(s + "/" + nm)
        if q is None:
            print("%-25s not run yet" % (s + "/" + nm)); continue
        hw = p_.get("inverse_omega", p_.get("wave_transit"))
        for k_, h in [("fixed", p_["fixed_depth"]), ("wave", hw)]:
            if h != "borderline" and q["regime"] != "between":
                score[k_][0] += h == q["regime"]; score[k_][1] += 1
        print("%-25s %d  %.0f  %.0e  %5.1f | %2d  %5.1f  %.2f | %-8s  %-11s  %s" % (
            s + "/" + nm, q["dim"], q["om"], q["kn"], q["H"], q["floor_on"], q["floor_peak"], q["E"], q["regime"], p_["fixed_depth"], hw))
    print("right calls (runs with a clear regime): fixed depth %d/%d, wave transit %d/%d" % (*score["fixed"], *score["wave"]))
    print("\nall Γ = 3 runs by X = H·ω/sqrt(kn)  (wave transit puts the crossover at X* = 40·2/sqrt(5e5) = %.3f)" % (80 / math.sqrt(5e5)))
    for x in sorted(rows, key=lambda x: (x["dim"], x["X"])):
        print("%dD X=%.3f  ω=%.0f kn=%.0e H=%5.1f  from %2d peak %5.1f E=%5.2f  %-7s %s" % (
            x["dim"], x["X"], x["om"], x["kn"], x["H"], x["floor_on"], x["floor_peak"], x["E"], x["regime"], x["name"]))
    for dim in (2, 3):
        cl = [x for x in rows if x["dim"] == dim and x["regime"] != "between"]
        sh = [x["X"] for x in cl if x["regime"] == "sharp"]; sp = [x["X"] for x in cl if x["regime"] == "spread"]
        print("%dD: sharp X up to %.3f, spread X from %.3f (n = %d, %d)" % (dim, max(sh), min(sp), len(sh), len(sp)))
    print("\nlaw v5 (H* = 40 d) and law v6 (H* = X*·sqrt(kn)/ω) against the tracked wall drift (Γ = 3, μw = 0.5; drift < −0.005):")
    laws = {}
    for lab, sel in [("2D, kn ≥ 5e5", lambda x: x["dim"] == 2 and x["kn"] >= 5e5), ("2D, kn < 5e5", lambda x: x["dim"] == 2 and x["kn"] < 5e5),
                     ("3D slab and cylinder", lambda x: x["dim"] == 3)]:
        s = [x for x in rows if sel(x) and x["drift"] < -0.005]
        out = []
        for law in (lambda x: law_v5(3.0, x["om"], 0.5, x["H"]), lambda x: law_v6(3.0, x["om"], 0.5, x["H"], x["kn"], x["dim"])):
            e = np.array([math.log(law(x) / x["drift"]) for x in s])
            out.append((float(np.exp(np.median(e))), float(np.exp(np.sqrt(np.mean(e ** 2))))))
        laws[lab] = dict(n=len(s), v5=out[0], v6=out[1])
        print("  %-22s n = %2d | v5: median ×%.2f, rms ×%.2f | v6: median ×%.2f, rms ×%.2f" % (lab, len(s), *out[0], *out[1]))
    print("\nstiff deep beds (landmap_kn, sharp): give-back E against the capped rule with the measured lag (k = 8.7 d²)")
    for x in sorted([x for x in rows if x["name"].startswith("landmap_kn") and x["H"] > 40], key=lambda x: (x["H"], x["kn"])):
        gm = 8.7 / x["H"]; e_cap = gm * (1 - math.exp(x["lag"] / gm)) / -x["lag"]
        print("  %-24s H = %4.1f kn = %.0e  lag %+.3f (law v4 %+.3f)  E = %.2f, cap rule %.2f" % (
            x["name"], x["H"], x["kn"], x["lag"], -kappa(0.5) * gap_ratio(3.0) * 3 / x["om"] ** 2, x["E"], e_cap))
    json.dump(dict(runs=rows, score=score, laws=laws), open(os.path.join(ROOT, "results/landmap.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
