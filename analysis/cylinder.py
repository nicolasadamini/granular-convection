#!/usr/bin/env python3
"""Cylinder runs (dem3d R=..., runs/cyl) against the experimental laws (note 17).

Speed v of the wall layer = wall drift per cycle × ω/2π, in units of sqrt(g d).
  Yamada & Katsuragi 2014: v = 3.6e-3 S^0.47 L^0.82, S = (Aω)^2/(g d), L = sqrt(R H)/d.
  Garcimartín et al. 2002: v/(Aω H) = f(Γ) for all depths.
  Law v2 (2D constants): drift = -c N_f I_C / ω^2.
usage: cylinder.py   (writes results/cylinder.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
from lib import load_meta, wall_drift
from drift_budget import budget
from giveback_height import bands, e_mid


def fit(bs):
    """E(z) = E0 exp(-z/ℓ) over the bands with a lag (no lag cut: the lags here are small at ω ≥ 4)."""
    q = [(b["z"], b["E"]) for b in bs if b["E"] is not None and 0.03 < b["E"] < 1.2]
    if len(q) < 3: return None, None
    p = np.polyfit([a for a, _ in q], np.log([e for _, e in q]), 1)
    return (-1 / p[0] if p[0] < 0 else None), float(np.exp(p[1]))


def row(r):
    m = load_meta(r); u, du = wall_drift(r); b = budget(r); x = WL.measured_inputs(r)
    G, om, R, H = m["Gamma"], m["omega"], m["R"], b["H"]
    A = G / om ** 2; Aw = A * om; S = Aw ** 2
    v = -u * om / (2 * np.pi); dv = du * om / (2 * np.pi)
    vY = 3.6e-3 * S ** 0.47 * np.sqrt(R * H) ** 0.82
    _, bs = bands(r); ell, _ = fit(bs)
    rule = b["lag"] * (1 - e_mid(H, 23.0 if b["rest"] < 0.36 else 10.0))   # two-length rule (note 15)
    return dict(ell=ell, rule=rule, Ebands=[(q["z"], q["E"]) for q in bs], name=os.path.basename(r), G=G, om=om, R=R, H=H, A=A, S=S, drift=u, err=du, v=v, dv=dv,
                vY=vY, garc=v / (Aw * H), law=float(WL.law_v2(x)), bdrift=b["drift"], lag=b["lag"], E=b["E"], rest=b["rest"])


def slope(rows, key, sel):
    s = [q for q in rows if sel(q)]
    if len(s) < 2: return None
    return float(np.polyfit(np.log([q[key] for q in s]), np.log([q["v"] for q in s]), 1)[0])


def main():
    runs = sorted(p[:-6] for p in glob.glob(os.path.join(WL.ROOT, "runs/cyl/*.phase")))
    rows = [row(r) for r in runs]
    print("run      Γ   ω    R    H    A     S    | drift            v×10³  | Yamada v×10³ ratio | v/(AωH)×10³ | law v2  ratio | lag    E    rest")
    for q in rows:
        print("%-8s %.1f %.0f %5.1f %5.1f %.3f %.2f | %+.4f ± %.4f %5.2f | %5.2f  ×%.2f     | %5.2f       | %+.4f ×%.2f | %+.3f %.2f %.2f" % (
            q["name"], q["G"], q["om"], q["R"], q["H"], q["A"], q["S"], q["drift"], q["err"], 1e3 * q["v"],
            1e3 * q["vY"], q["v"] / q["vY"], 1e3 * q["garc"], q["law"], q["drift"] / q["law"], q["lag"], q["E"], q["rest"]))
    print("run      ℓ fit  | wall−centre drift  two-length rule  rule/meas | E by height")
    for q in rows:
        print("%-8s %5s  | %+.4f            %+.4f          ×%.2f | %s" % (q["name"], "%.0f" % q["ell"] if q["ell"] else "-", q["bdrift"], q["rule"], q["rule"] / q["bdrift"],
              " ".join("%2.0f:%s" % (z, "%.2f" % e if e is not None else " - ") for z, e in q["Ebands"])))
    ref = lambda q: q["G"] == 3 and q["om"] == 4
    print("exponents (Yamada: H 0.41, R 0.41, S 0.47):")
    print("  v ∝ H^%s  (R = 8, Γ = 3, ω = 4)" % (("%.2f" % slope(rows, "H", lambda q: ref(q) and q["R"] == 8)) if slope(rows, "H", lambda q: ref(q) and q["R"] == 8) is not None else "-"))
    sr = slope(rows, "R", lambda q: ref(q) and abs(q["H"] - 28) < 4)
    print("  v ∝ R^%s  (H ≈ 28, Γ = 3, ω = 4)" % ("%.2f" % sr if sr is not None else "-"))
    ss = slope(rows, "S", lambda q: q["G"] == 3 and q["R"] == 8 and abs(q["H"] - 28) < 4)
    print("  v ∝ S^%s  (Γ = 3, R = 8, H ≈ 28, ω = 2/4/6)" % ("%.2f" % ss if ss is not None else "-"))
    json.dump(rows, open(os.path.join(WL.ROOT, "results/cylinder.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
