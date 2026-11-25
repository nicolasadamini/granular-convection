#!/usr/bin/env python3
"""Note 34: where law v8's constants come from.

Reads results/giveback_profile.json (the give-back share E per height band, analysis/giveback_profile.py) and
results/grain_pool.json, and checks:
  1. the local law E(z) = 1/(1 + z·Aω/ℓ0) against other collapse variables (z, z/H, the bed's flight dilation);
  2. that its mean over the middle 60% of the bed gives law v8's E = 1/(1 + (H·Aω/29)^1.25);
  3. the drift scores of law v8 with that one-constant give-back (results/law_v7_check.json, blind6);
  4. the flight lag by height band;
  5. a Coulomb-block model of the wall layer in flight (what it predicts for the lag);
  6. the wall speed's height profile it predicts (top / middle), and the peak correction at Yamada & Katsuragi's
     conditions (note 32).
usage: theory_giveback.py   (writes results/theory_giveback.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import flight_lag as FL
from lib import load_meta
from lagrangian import frames

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUTLIERS = {"b6_1", "blind5_b5_3", "stiff_k_3e6", "depth_w3_g_N400"}     # notes 29–31
GRID = np.exp(np.linspace(np.log(0.01), np.log(300), 1500))


def e_local(z, Aom, l0):
    return 1.0 / (1.0 + z * Aom / l0)


def e_mid(Q, l0, a=0.2, b=0.8):
    """Mean of e_local over z in [aH, bH], with Q = H·Aω."""
    x = Q / l0
    return np.log((1 + b * x) / (1 + a * x)) / ((b - a) * x)


def band_points(R, dim=None, keep_outliers=False):
    z, E, aw, H, name = [], [], [], [], []
    for r in R:
        if (not keep_outliers and r["name"].split("/")[-1] in OUTLIERS) or (dim and r["dim"] != dim):
            continue
        for q in r["bands"]:
            if q["E"] is None or q["band"] == 5:          # top sixth: free surface
                continue
            z.append(q["z"]); E.append(q["E"]); aw.append(r["Aom"]); H.append(r["H"]); name.append(r["name"])
    return np.array(z), np.array(E), np.array(aw), np.array(H), name


def best_l(E, x, f=lambda x, l: 1 / (1 + x / l)):
    return min((float(np.sqrt(np.mean((E - f(x, l)) ** 2))), float(l)) for l in GRID)


def dilation(name):
    """Largest minus smallest distance over the cycle between the grain layers at the 10% and 70% height quantiles."""
    r = os.path.join(ROOT, "runs", name); m = load_meta(r); sp = []
    for f in frames(r, m):
        y0 = f[0, :, 1]; q1, q7 = np.quantile(y0, [0.1, 0.7])
        sp.append(f[:, np.abs(y0 - q7) < 1, 1].mean(1) - f[:, np.abs(y0 - q1) < 1, 1].mean(1))
    sp = np.mean(sp, 0)
    return float(sp.max() - sp.min()), float(sp.min())


def block_kappa(G, a_g, n=4000):
    """Wall layer as a Coulomb block in the frame of the flying (rigid, completely inelastic) bed. Units A = ω = 1,
    g = 1/Γ. The wall moves at V = plate − bed velocity; the block sticks to it if a friction acceleration of
    a_g·g suffices, else slides at that acceleration toward it. Returns its displacement at landing / gap_max."""
    a = np.arcsin(1 / G); b = np.pi - a; t = a
    for _ in range(40):
        tl, _ = FL._flight(G, t); t0, t1 = t, tl + t; ph = t1 % (2 * np.pi)
        t = t1 if a < ph < b else t1 + ((a - ph) % (2 * np.pi))
    g = 1 / G; ts = np.linspace(t0, t1, n); dt = ts[1] - ts[0]
    V = np.cos(ts) - (np.cos(t0) - g * (ts - t0))
    gap = np.sin(t0) + np.cos(t0) * (ts - t0) - 0.5 * g * (ts - t0) ** 2 - np.sin(ts)
    acc = a_g * g; u = 0.0; x = 0.0
    for k in range(n - 1):
        dV = V[k + 1] - V[k]
        if abs(V[k] - u) < 1e-9 and abs(dV) <= acc * dt:
            u = V[k + 1]
        else:
            s = np.sign(V[k] - u) if abs(V[k] - u) > 1e-9 else np.sign(dV)
            un = u + s * acc * dt
            u = V[k + 1] if np.sign(V[k + 1] - un) == -s else un
        x += u * dt
    return x / gap.max()


def law(G, om, muw, H, kn, dim, Ef, spread=0.75):
    L = FL.lag_v8(G, om, muw, H); xx = H * om / np.sqrt(kn) / (0.12 if dim == 2 else 0.09)
    f = spread + (1 - spread) / (1 + np.exp(min(50.0, (xx - 1) / 0.05)))
    return -L * (1 - f * Ef(G, om, H))


def score(p, o):
    lr = np.log(np.array(p) / np.array(o))
    return float(np.exp(np.median(lr))), float(np.exp(np.sqrt(np.mean(lr ** 2)))), len(lr)


def main():
    R = json.load(open(os.path.join(ROOT, "results/giveback_profile.json")))
    out = {}
    # 1. the local law and its rivals
    print("1. Give-back share by height band (sharp landings, top sixth and the four outlier runs left out)")
    for dim, lab in ((2, "2D"), (3, "3D"), (None, "all")):
        z, E, aw, H, _ = band_points(R, dim)
        h = best_l(E, z * aw); e = best_l(E, z * aw, lambda x, l: np.exp(-x / l))
        print("   %-3s n %3d   1/(1 + z·Aω/ℓ0): ℓ0 %.1f rms %.3f   exp(−z·Aω/ℓ0): ℓ0 %.1f rms %.3f" % (lab, len(E), h[1], h[0], e[1], e[0]))
        out["local_" + lab] = dict(n=len(E), l0_hyp=h[1], rms_hyp=h[0], l0_exp=e[1], rms_exp=e[0])
    z, E, aw, H, names = band_points(R)
    dil = {n: dilation(n) for n in sorted(set(names))}
    dS = np.array([dil[n][0] for n in names]); eps = np.array([dil[n][0] / dil[n][1] for n in names])
    rivals = {"z·Aω": z * aw, "z": z, "z/H": z / H, "z·Aω²": z * aw ** 2, "z·(flight dilation strain)": z * eps,
              "z·(flight dilation)": z * dS}
    out["rivals"] = {}
    for k, x in rivals.items():
        r, l = best_l(E, x); out["rivals"][k] = r
        print("   E = 1/(1 + x/ℓ), x = %-28s rms %.3f" % (k, r))
    for k, f, ps in (("·(H/30)^a", lambda l, a: 1 / (1 + z * aw * (H / 30) ** a / l), np.arange(-0.5, 1.01, 0.1)),
                     ("(Aω)^b instead of Aω", lambda l, b: 1 / (1 + z * aw ** b / l), np.arange(0.5, 1.51, 0.05))):
        b = min((float(np.sqrt(np.mean((E - f(l, p)) ** 2))), float(l), float(p)) for p in ps for l in GRID[::3])
        print("   with %-22s rms %.3f (ℓ0 %.1f, power %.2f)" % (k, *b))
        out["variant " + k] = b
    # 2. law v8's E(Q) as the band mean
    P = [p for p in json.load(open(os.path.join(ROOT, "results/grain_pool.json"))) if p["sharp"]]
    Em = np.array([p["E_L"] for p in P]); Q = np.array([p["H"] * p["A"] * p["om"] for p in P])
    l0 = out["local_all"]["l0_hyp"]
    v8 = 1 / (1 + (Q / 29) ** 1.25); lm = e_mid(Q, l0)
    print("\n2. Mid-band give-back of the %d sharp grain budgets: law v8 rms %.3f; band mean of the local law (ℓ0 = %.1f, no refit) rms %.3f"
          % (len(P), np.sqrt(np.mean((Em - v8) ** 2)), l0, np.sqrt(np.mean((Em - lm) ** 2))))
    print("   Q = H·Aω:   " + "  ".join("%d: %.2f / %.2f" % (q, 1 / (1 + (q / 29) ** 1.25), e_mid(q, l0)) for q in (10, 20, 30, 45, 60, 90)) + "   (v8 / band mean)")
    out["mid"] = dict(rms_v8=float(np.sqrt(np.mean((Em - v8) ** 2))), rms_local=float(np.sqrt(np.mean((Em - lm) ** 2))))
    # 3. drift scores
    rows = [r for r in json.load(open(os.path.join(ROOT, "results/law_v7_check.json"))) if r["drift"] < 0]
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))
    El = lambda G, om, H: e_mid(H * G / om, l0)
    print("\n3. Drift, law v8 vs law v8 with the one-constant give-back (median, rms):")
    out["scores"] = {}
    for lab, s in (("all", rows), ("2D", [r for r in rows if r["dim"] == 2]), ("3D", [r for r in rows if r["dim"] == 3]),
                   ("|drift| ≥ 0.15", [r for r in rows if r["drift"] < -0.15])):
        a = score([law(r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"], FL.giveback_v8) for r in s], [r["drift"] for r in s])
        c = score([law(r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"], El) for r in s], [r["drift"] for r in s])
        print("   %-15s n %3d   v8 ×%.2f ×%.2f   local ×%.2f ×%.2f" % (lab, a[2], a[0], a[1], c[0], c[1])); out["scores"][lab] = (a, c)
    a = score([law(r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"], r["dim"], FL.giveback_v8) for r in b6], [r["drift"] for r in b6])
    c = score([law(r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"], r["dim"], El) for r in b6], [r["drift"] for r in b6])
    print("   %-15s n %3d   v8 ×%.2f ×%.2f   local ×%.2f ×%.2f" % ("blind6", a[2], a[0], a[1], c[0], c[1])); out["scores"]["blind6"] = (a, c)
    # 4. lag by band
    gr = {}; lz = []
    for r in R:
        if r["name"].split("/")[-1] in OUTLIERS:
            continue
        gr.setdefault(r["G"], FL.gap_ratio(r["G"]))
        base = FL.kappa(r["muw"]) * gr[r["G"]] * r["A"]
        lz += [(q["band"], q["z"], r["H"], -q["lag"] / base) for q in r["bands"] if q["band"] < 5 and q["lag"] < 0]
    lz = np.array(lz)
    X = np.column_stack([np.ones(len(lz)), np.log(lz[:, 1]), np.log(lz[:, 2])]); bb, *_ = np.linalg.lstsq(X, np.log(lz[:, 3]), rcond=None)
    print("\n4. Flight lag by band / (κ g(Γ) A): " + ", ".join("%.2f" % np.median(lz[lz[:, 0] == b, 3]) for b in range(5)) +
          "  (bands 0–4); fit ∝ z^%.2f H^%.2f" % (bb[1], bb[2]))
    out["lag_band"] = dict(median=[float(np.median(lz[lz[:, 0] == b, 3])) for b in range(5)], z_pow=float(bb[1]), H_pow=float(bb[2]))
    # 5. Coulomb block
    print("\n5. Coulomb wall-layer block in flight: lag / gap_max for friction acceleration a (in g):")
    out["block"] = {}
    for G in (2.0, 3.0, 3.5):
        ks = {a: block_kappa(G, a) for a in (0.05, 0.1, 0.2, 0.5, 1, 2, 4)}
        out["block"][G] = ks
        print("   Γ %.1f  " % G + "  ".join("a %g: %+.2f" % kv for kv in ks.items()))
    # 6. height profile of the wall speed
    pr, me = [], []
    for r in R:
        b = r["bands"]
        if r["name"].split("/")[-1] in OUTLIERS or len(b) < 5 or any(q["lag"] >= 0 for q in b[:5]):
            continue
        dm = [-q["drift"] for q in b[1:5]]; me.append(dm[3] / np.mean(dm))
        p = [q["z"] ** 0.14 * (1 - e_local(q["z"], r["Aom"], l0)) for q in b[1:5]]; pr.append(p[3] / np.mean(p))
    s = score(pr, me)
    print("\n6. Wall drift in band 4 (z = 0.67–0.83 H) / mean of bands 1–4: measured median %.2f, local law %.2f; ratio ×%.2f, rms ×%.2f (n %d)"
          % (np.median(me), np.median(pr), *s))
    out["profile"] = dict(measured=float(np.median(me)), predicted=float(np.median(pr)), score=s)
    # 7. Yamada & Katsuragi (note 32) with the predicted peak over height instead of a flat ×1.5–2
    from experiments_v8 import law_v, yamada

    def peak(Hd, Aw):
        zz = np.linspace(0.005, 1, 400) * Hd; dr = zz ** 0.14 * (1 - e_local(zz, Aw, l0))
        return dr[zz > 0.9 * Hd].mean() / dr[(zz > 0.2 * Hd) & (zz < 0.8 * Hd)].mean()
    ys = []
    for G in (2.0, 2.5, 3.0, 3.5):
        for f in (50, 70, 100, 150, 200):
            for Hmm in (20, 50, 80, 110):
                for Rmm in (16.5, 37.5, 75):
                    v, om, A = law_v(G, f, Hmm, 0.8, 0.5, "sharp")
                    if A < 0.05:
                        continue
                    pk = peak(Hmm / 0.8, A * om); vy, _ = yamada(G, f, Hmm, Rmm, 0.8)
                    ys.append(dict(G=G, f=f, H=Hmm, R=Rmm, pk=pk, r0=v / vy, r1=v * pk / vy))
    print("\n7. Yamada & Katsuragi, d = 0.8 mm, μw 0.5, sharp, A ≥ 0.05 d (n %d): predicted peak / mid-band %.2f–%.2f"
          % (len(ys), min(q["pk"] for q in ys), max(q["pk"] for q in ys)))
    print("   law v8 mid-band / fit → law v8 × predicted peak / fit, median by setting:")
    for k in ("G", "f", "H", "R"):
        vals = sorted({q[k] for q in ys})
        print("   %-2s " % k + "  ".join("%g: ×%.2f → ×%.2f" % (v, np.median([q["r0"] for q in ys if q[k] == v]),
                                                          np.median([q["r1"] for q in ys if q[k] == v])) for v in vals))
    print("   all: ×%.2f → ×%.2f" % (np.median([q["r0"] for q in ys]), np.median([q["r1"] for q in ys])))
    out["yamada"] = ys
    json.dump(out, open(os.path.join(ROOT, "results/theory_giveback.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
