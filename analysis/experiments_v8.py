#!/usr/bin/env python3
"""Law v8 against the experiment of Yamada & Katsuragi 2014 (note 32).

Their setup (arXiv 1404.0136, Sec. 2): glass beads d = 0.8 mm (some 0.4 mm), plexiglass cylinders R = 16.5, 37.5,
75 mm, bed heights H = 20, 50, 80, 110 mm, f = 10–300 Hz, Γ = 2–6. v = v_zmax, the largest downward speed of the
grains at the side wall (PIV through the wall), in the toroidal-roll state, which they see above f ≈ 50 Hz.
Their fit: v/√(gd) = 3.6e-3 · S^0.47 · L^0.82, S = (2πA f)²/(gd), L = √(RH)/d.
One value is stated: Γ = 4, f = 200 Hz, d = 0.8 mm, H = 50 mm, R = 37.5 mm: v = 4.9 ± 0.6 mm/s.

Law v8 (3D) gives the drift per cycle in d. Here it is evaluated at their conditions in the law's own units
(time √(d/g)): ω = 2πf·√(d/g), A = Γ/ω² d, H in d. Then v = |drift|·d·f. Unknowns: the wall friction μw (glass on
plexiglass; 0.3 and 0.5 are tried) and the landing type, which depends on the bed's wave speed. Both landing types
are reported. The law has no container-radius term (it was built at R = 8 d and in slabs).
usage: experiments_v8.py   (writes results/experiments_v8.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flight_lag import law_v8

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
g = 9.81


def law_v(G, f, H_mm, d_mm, muw, landing):
    d = d_mm * 1e-3; om = 2 * np.pi * f * np.sqrt(d / g); H = H_mm / d_mm
    kn = 1e12 if landing == "sharp" else 1.0       # forces the landing type in law_v8's smooth step
    drift = law_v8(G, om, muw, H, kn, 3, None, 0.75)
    return abs(drift) * d_mm * f, om, G / om ** 2


def yamada(G, f, H_mm, R_mm, d_mm):
    d = d_mm * 1e-3; om = 2 * np.pi * f; A = G * g / om ** 2
    S = (A * om) ** 2 / (g * d); L = np.sqrt(R_mm * H_mm) / d_mm
    return 3.6e-3 * np.sqrt(g * d) * S ** 0.47 * L ** 0.82 * 1e3, S


def gm(x):
    l = np.log(x); return np.exp(np.median(l)), np.exp(np.sqrt(np.mean((l - np.median(l)) ** 2)))


def main():
    out = []
    print("Stated value (Γ = 4, f = 200 Hz, d = 0.8 mm, H = 50 mm, R = 37.5 mm): measured 4.9 ± 0.6 mm/s")
    vy, S = yamada(4, 200, 50, 37.5, 0.8)
    print("  their fit: %.1f mm/s (S = %.2f)" % (vy, S))
    for mw in (0.3, 0.5):
        for land in ("sharp", "spread"):
            v, om, A = law_v(4, 200, 50, 0.8, mw, land)
            print("  law v8, μw %.1f, %-6s landing: %.2f mm/s  (ω = %.1f, A = %.3f d; Γ = 4 is outside the law)" % (mw, land, v, om, A))
    # grid of their conditions in the law's range (Γ ≤ 3.5), toroidal state (f ≥ 50 Hz)
    for d_mm in (0.8, 0.4):
        for G in (2.0, 2.5, 3.0, 3.5):
            for f in (50, 70, 100, 150, 200, 300):
                for H in (20, 50, 80, 110):
                    for R in (16.5, 37.5, 75):
                        vy, S = yamada(G, f, H, R, d_mm)
                        for mw in (0.3, 0.5):
                            for land in ("sharp", "spread"):
                                v, om, A = law_v(G, f, H, d_mm, mw, land)
                                out.append(dict(d=d_mm, G=G, f=f, H=H, R=R, muw=mw, landing=land, om=om, A=A, S=S,
                                                v_law=v, v_fit=vy, ratio=v / vy))
    print("\nlaw v8 / Yamada fit over their conditions (Γ = 2–3.5, f = 50–300 Hz, H = 20–110 mm, R = 16.5–75 mm):")
    print("                         median   spread(rms)")
    for d_mm in (0.8, 0.4):
        for mw in (0.3, 0.5):
            for land in ("sharp", "spread"):
                s = [q for q in out if q["d"] == d_mm and q["muw"] == mw and q["landing"] == land]
                print("  d %.1f mm μw %.1f %-6s   ×%.2f    ×%.2f" % (d_mm, mw, land, *gm([q["ratio"] for q in s])))
    s = [q for q in out if q["d"] == 0.8 and q["muw"] == 0.5 and q["landing"] == "sharp"]
    print("\nwhere they differ (d 0.8 mm, μw 0.5, sharp), median ratio by:")
    for k in ("G", "f", "H", "R"):
        vals = sorted({q[k] for q in s})
        print("  %-2s " % k + "  ".join("%g: ×%.2f" % (v, np.median([q["ratio"] for q in s if q[k] == v])) for v in vals))
    # power laws of the law itself, as in their fit: ln v/√(gd) on ln S and ln L, at fixed Γ
    for land in ("sharp", "spread"):
        s = [q for q in out if q["d"] == 0.8 and q["muw"] == 0.5 and q["landing"] == land]
        y = np.log([q["v_law"] / (np.sqrt(g * 0.8e-3) * 1e3) for q in s])
        X = np.column_stack([np.ones(len(s)), np.log([q["S"] for q in s]), np.log([np.sqrt(q["R"] * q["H"]) / 0.8 for q in s])])
        b, *_ = np.linalg.lstsq(X, y, rcond=None)
        print("law v8 (%s) fitted the same way: v/√(gd) = %.2g · S^%.2f · L^%.2f   (theirs: 3.6e-3 · S^0.47 · L^0.82)" % (land, np.exp(b[0]), b[1], b[2]))
    json.dump(out, open(os.path.join(ROOT, "results/experiments_v8.json"), "w"), indent=0, default=float)


if __name__ == "__main__":
    main()
