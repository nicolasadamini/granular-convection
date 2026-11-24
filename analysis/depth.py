#!/usr/bin/env python3
"""Landing give-back against depth, from long runs (note 19).

runs/depth: 2D, W = 20, Γ = 3, ω = 2, μw = 0.5, 500 cycles, N = 200 … 1600 (H ≈ 10 … 78 d).
runs/depth_w3: the same at ω = 3 (A = 0.33 d), N = 200 … 1200 (H ≈ 10 … 58 d).
For each run: lag and give-back in eight height bands, whether E(z) collapses on z (a fixed
length ℓ) or on z/H (a shape that scales with the depth), and how the bed meets the floor: grains left
in the bottom 1 d in mid-flight, the phase from which the floor carries more than half the mean load,
and the peak floor force. A last table checks whether the bottom lift-off and E follow H/A across
all 2D runs at μw = 0.5.
usage: depth.py   (writes results/depth.json)
"""
import glob, json, os, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wall_layer as WL
from lib import load_meta, wall_drift
from drift_budget import budget

ROOT = WL.ROOT
NB = 8
SERIES = ["depth", "depth_w3"]          # ω = 2 (A = 0.75 d) and ω = 3 (A = 0.33 d)


def bands(r):
    x = WL.measured_inputs(r); m = load_meta(r); ph = WL.load_phase(r, m); h = x["H"]; dt = x["T"] / 48
    edges = np.linspace(0, h, NB + 1).astype(int); out = []
    for a, b in zip(edges[:-1], edges[1:]):
        with np.errstate(invalid="ignore", divide="ignore"):
            VW = np.nansum(ph["VW"][:, a:b], 1) / np.nansum(ph["NW"][:, a:b], 1)
            VC = np.nansum(ph["VC"][:, a:b], 1) / np.nansum(ph["NC"][:, a:b], 1)
        rel = np.nan_to_num(VW - VC)
        D = np.r_[0, np.cumsum(np.r_[rel, rel]) * dt]
        L = min(D[j] - D[i] for i in range(48) for j in range(i, i + 49)); dr = D[48]
        out.append(dict(z=(a + b) / 2, L=float(L), drift=float(dr), E=float((dr - L) / -L) if L < -0.03 else None))
    return out


def floor_contact(r):
    """Grains in the bottom 1 d at their fewest (per 20 d of width), first phase bin with the floor load
    above half its cycle mean, and the peak floor load over that mean."""
    m = load_meta(r); ph = WL.load_phase(r, m); cnt = ph["cnt"][:, :1]
    n0 = ((ph["NW"] + ph["NC"]) / cnt)[:, 0] * 20 / m["W"]
    f = ph["floor"][:, 0] / cnt[:, 0]; f = f / f.mean()
    k0 = next(i for i in range(48) if f[i] > 0.5 and f[i - 1] <= 0.5)
    return dict(floor_grains=float(n0.min()), floor_on=int(k0), floor_peak=float(f.max()))


def h_over_a(r):
    try:
        m = load_meta(r); b = budget(r)
    except Exception:
        return None
    if abs(m["muw"] - 0.5) > 1e-6 or int(m.get("dim", 2)) != 2 or b["lag"] > -0.05:
        return None
    A = b["G"] / b["om"] ** 2
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), G=b["G"], om=b["om"], A=A, H=b["H"], W=m["W"],
                E=b["E"], **floor_contact(r))


def main():
    runs = [p for d in SERIES for p in sorted(glob.glob(os.path.join(ROOT, "runs", d, "*.phase")), key=lambda p: int(p.split("_N")[-1][:-6]))]
    rows = []
    print("run      ω  H    | wall drift        lag    E mid  rest | E by height (8 bands, floor → top)")
    for p in runs:
        r = p[:-6]; b = budget(r); u, du = wall_drift(r); bs = bands(r)
        rows.append(dict(name=os.path.basename(r), om=b["om"], H=b["H"], drift=u, err=du, lag=b["lag"], E=b["E"], rest=b["rest"], bands=bs,
                         **floor_contact(r)))
        print("%-8s %.0f %4.0f | %+.3f ± %.3f  %+.3f  %.2f  %.2f | %s" % (os.path.basename(r), b["om"], b["H"], u, du, b["lag"], b["E"], b["rest"],
              " ".join("%4.1f:%s" % (q["z"], "%.2f" % q["E"] if q["E"] is not None else " - ") for q in bs)))
    # collapse tests: interpolate every profile on a common grid of z and of z/H, compare the spread
    def spread(key):
        grid = np.linspace(0.1, 0.9, 9) if key == "zH" else np.array([3, 6, 9, 12, 16, 20, 25])
        vals = []
        for q in rows:
            z = np.array([b["z"] for b in q["bands"] if b["E"] is not None]); e = np.array([b["E"] for b in q["bands"] if b["E"] is not None])
            if len(z) < 3: continue
            x = z / q["H"] if key == "zH" else z
            vals.append(np.where((grid >= x.min()) & (grid <= x.max()), np.interp(grid, x, e), np.nan))
        v = np.array(vals)
        return grid, np.nanmean(v, 0), np.nanstd(v, 0)
    for key in ["z", "zH"]:
        g, mu, sd = spread(key)
        print("collapse on %-3s: " % key + "  ".join("%.2f: %.2f±%.2f" % t for t in zip(g, mu, sd)), "| mean spread %.3f" % np.nanmean(sd))
    print("\nhow the bed meets the floor")
    print("run      ω  H    E    | grains in bottom 1 d, fewest | floor load > ½ mean from phase /48 | peak / mean")
    for q in rows:
        print("%-8s %.0f %3.0f  %.2f | %.2f | %2d | %.1f" % (q["name"], q["om"], q["H"], q["E"], q["floor_grains"], q["floor_on"], q["floor_peak"]))
    ps = sorted(p[:-6] for d in ["sweep", "stress", "smallA", "width", "seeds", "blind"] + SERIES
                for p in glob.glob(os.path.join(ROOT, "runs", d, "*.phase")) if "q_per" not in p)
    with Pool(6) as P:
        ha = [x for x in P.map(h_over_a, ps) if x]
    print("\nall 2D runs at μw = 0.5: does H/A set the lift-off, and E?")
    print("run                   Γ   ω    A     H    W   H/A  | grains in bottom 1 d  E")
    for x in sorted(ha, key=lambda x: (x["G"], x["H"] / x["A"])):
        print("%-20s %.1f %.1f %.2f  %3.0f  %3.0f %5.0f | %5.2f  %.2f" % (x["name"], x["G"], x["om"], x["A"], x["H"], x["W"], x["H"] / x["A"], x["floor_grains"], x["E"]))
    json.dump(dict(depth=rows, h_over_a=ha), open(os.path.join(ROOT, "results/depth.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
