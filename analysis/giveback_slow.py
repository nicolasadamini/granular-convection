#!/usr/bin/env python3
"""Note 60: what slow, run-level variable sets the give-back E (and so f) beyond flight-sampling noise?

Per run, flights booked as note 59 (window from the on-plate midpoint before a takeoff to the one before the
next takeoff). In each window, from the frame at its start:
- band grains: 20-80% of the bed height (h = 2 x mean height); wall grains: band and within 1 d of a side wall;
- the wall-minus-band displacement D is kept separately for the left wall (x < 1), the right wall
  (W - x < 1) and both, giving lag and drift per side;
- wall-layer packing per side: phi = solid volume (2D: area) of band grains with centre within 1 d of that
  wall, per unit band height (and per unit depth Ly in 3D);
- wall contacts per side: band grains whose surface is within 0.05 d of that wall, per unit band height
  (and depth); the bed height h.
Per run: E = 1 - sum drift / sum lag over all flights, also per side (E_L, E_R) and per half of the flights in
time (E_h1, E_h2), each with a bootstrap SD of the log ratio over flights; the side and run means of phi,
contacts and h.
Scores (results/note60_predictions.json) use seed pairs: runs equal in name except _s11/_s12.

usage: giveback_slow.py [RUN ...]   (no argument: the registered sets; writes results/giveback_slow.json)
"""
import glob, json, math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian
import return_map as rm
from gamma_threshold import rise as gt_rise
from giveback_flight import segments
from skips import cycle_ids
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NPH = 48
SETS = ("xstar51", "xstar51_3d", "spread52", "spread52_3d", "n58", "n58_3d", "n55", "n55b", "n56")
NB = 1000


def largest_drop(D):
    run_max, best = D[0], 0.0
    for v in D:
        run_max = max(run_max, v); best = min(best, v - run_max)
    return float(best)


def flights(r):
    m = load_meta(r); F = lagrangian.frames(r, m); ids = cycle_ids(r, m); W = m["W"]
    dim = int(m.get("dim", 2)); Ly = float(m.get("Ly", 1.0)) if dim == 3 else 1.0
    rad = np.asarray(m["radii"], float)[:F.shape[2]]
    vol = (4 / 3) * math.pi * rad ** 3 if dim == 3 else math.pi * rad ** 2
    bot = np.percentile(F[..., 1], 5, axis=2); rest = float(np.median(bot.min(1)))
    out = []
    for s in segments(ids):
        P = np.concatenate([F[c, :NPH] for c in s] + [F[s[-1], NPH:]])
        b = np.percentile(P[..., 1], 5, axis=1) - rest
        st = rm.stretches(b)
        for (_, ep), (a, e), (a2, _) in zip(st[:-2], st[1:-1], st[2:]):
            i0, i1 = int(round(0.5 * (ep + a))), int(round(0.5 * (e + a2)))
            if i1 <= i0 + 2: continue
            x0, y0 = P[i0, :, 0], P[i0, :, 1]
            h = 2 * y0.mean(); hs = (y0 > 0.2 * h) & (y0 < 0.8 * h); bh = 0.6 * h * Ly
            dy = P[i0:i1 + 1, :, 1] - y0; band = dy[:, hs].mean(1)
            rec = dict(n_cyc=float((a2 - a) / NPH), h=float(h))
            for side, wl, ct in (("L", x0 < 1.0, x0 - rad < 0.05), ("R", W - x0 < 1.0, W - x0 - rad < 0.05)):
                w = hs & wl
                D = dy[:, w].mean(1) - band
                rec["lag" + side] = largest_drop(D); rec["drift" + side] = float(D[-1])
                rec["phi" + side] = float(vol[w].sum() / bh); rec["nc" + side] = float((hs & ct).sum() / bh)
            w = hs & ((x0 < 1.0) | (W - x0 < 1.0))
            D = dy[:, w].mean(1) - band
            rec["lag"] = largest_drop(D); rec["drift"] = float(D[-1])
            out.append(rec)
    return m, out


def E_of(fl, k=""):
    L = sum(f["lag" + k] for f in fl)
    return 1 - sum(f["drift" + k] for f in fl) / L if L < 0 else float("nan")


def boot_sd(fa, ka, fb, kb, rng):
    """Bootstrap SD over flights of log(E_a / E_b); fa, fb resampled independently unless they are the same list."""
    v = []
    for _ in range(NB):
        ia = rng.integers(0, len(fa), len(fa))
        ib = ia if fa is fb else rng.integers(0, len(fb), len(fb))
        ea, eb = E_of([fa[i] for i in ia], ka), E_of([fb[i] for i in ib], kb)
        if ea > 0 and eb > 0: v.append(math.log(ea / eb))
    return float(np.std(v)) if len(v) > NB / 2 else None


def one(r, rng):
    m, fl = flights(r)
    rs = gt_rise(r)[0]; n = len(fl); h1, h2 = fl[: n // 2], fl[n // 2:]
    d = dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=int(m.get("dim", 2)), G=m["Gamma"], kn=m["kn"],
             omega=m["omega"], rise=int(rs), landing=rm.landing_class(rs), n_flights=n,
             E=E_of(fl), E_L=E_of(fl, "L"), E_R=E_of(fl, "R"), E_h1=E_of(h1), E_h2=E_of(h2),
             sd_LR=boot_sd(fl, "L", fl, "R", rng), sd_h=boot_sd(h1, "", h2, "", rng),
             phi_L=float(np.mean([f["phiL"] for f in fl])), phi_R=float(np.mean([f["phiR"] for f in fl])),
             nc_L=float(np.mean([f["ncL"] for f in fl])), nc_R=float(np.mean([f["ncR"] for f in fl])),
             h=float(np.mean([f["h"] for f in fl])))
    d["phi"] = 0.5 * (d["phi_L"] + d["phi_R"]); d["nc"] = 0.5 * (d["nc_L"] + d["nc_R"])
    d["_fl"] = fl
    return d


def lr(a, b):
    return math.log(a / b) if a and b and a > 0 and b > 0 else None


def score(R, rng):
    S = {}
    by = {d["name"]: d for d in R}
    P = []
    for k, a in by.items():
        if k.endswith("_s11") and k[:-4] + "_s12" in by:
            b = by[k[:-4] + "_s12"]
            if a["landing"] == b["landing"] or {a["landing"], b["landing"]} <= {"sharp", "between"} or {a["landing"], b["landing"]} <= {"spread", "between"}:
                P.append((a, b))
    S["n_seed_pairs"] = len(P)
    rows = []
    for a, b in P:
        x = lr(a["E"], b["E"])
        if x is None: continue
        rows.append(dict(pair=a["name"][:-4], dlogE=x, sd=boot_sd(a["_fl"], "", b["_fl"], "", rng),
                         dphi=a["phi"] - b["phi"], dnc=a["nc"] - b["nc"], dh=a["h"] / b["h"] - 1, landing=a["landing"] + "/" + b["landing"]))
    S["seed_pairs"] = rows
    sd_seed = float(np.std([q["dlogE"] for q in rows])); noise_seed = float(np.median([q["sd"] for q in rows if q["sd"]]))
    S["S1b"] = dict(sd_seed=sd_seed, median_boot=noise_seed, ratio=sd_seed / noise_seed, pass_=bool(sd_seed >= 2 * noise_seed))
    hh = [lr(d["E_h1"], d["E_h2"]) for d in R]; hh = [v for v in hh if v is not None]
    sd_h = float(np.std(hh))
    S["S1"] = dict(sd_halves=sd_h, sd_seed=sd_seed, ratio=sd_h / sd_seed, median_boot_halves=float(np.median([d["sd_h"] for d in R if d["sd_h"]])),
                   pass_=bool(sd_h <= 0.6 * sd_seed))
    lrs = [(lr(d["E_L"], d["E_R"]), d) for d in R]; lrs = [(v, d) for v, d in lrs if v is not None]
    sd_lr = float(np.std([v for v, _ in lrs])); nb_lr = float(np.median([d["sd_LR"] for _, d in lrs if d["sd_LR"]]))
    S["S2"] = dict(sd_LR=sd_lr, median_boot=nb_lr, ratio=sd_lr / nb_lr, pass_=bool(sd_lr >= 1.5 * nb_lr))
    rho = rm.spearman([d["phi_L"] - d["phi_R"] for _, d in lrs], [v for v, _ in lrs])
    S["S3"] = dict(n=len(lrs), rho=rho, pass_=bool(rho <= -0.3), wall_local_any_sign=bool(abs(rho) >= 0.3))
    S["S3_contacts_descr"] = rm.spearman([d["nc_L"] - d["nc_R"] for _, d in lrs], [v for v, _ in lrs])
    rho = rm.spearman([q["dphi"] for q in rows], [q["dlogE"] for q in rows])
    S["S4"] = dict(n=len(rows), rho=rho, pass_=bool(rho <= -0.3), any_sign=bool(abs(rho) >= 0.3))
    S["S4_contacts_descr"] = rm.spearman([q["dnc"] for q in rows], [q["dlogE"] for q in rows])
    S["S4_height_descr"] = rm.spearman([q["dh"] for q in rows], [q["dlogE"] for q in rows])
    return S


def main():
    rng = np.random.default_rng(60)
    runs = sys.argv[1:] or sorted(p[:-8] for d in SETS for p in glob.glob(os.path.join(ROOT, "runs", d, "*.pstrobe")))
    R = []
    for r in runs:
        d = one(r, rng); R.append(d)
        print("%-34s %dD G%.1f %-7s nfl %3d E %.3f L %.3f R %.3f h1 %.3f h2 %.3f | sdLR %s sdh %s | phi %.3f/%.3f nc %.3f/%.3f h %.1f" % (
            d["name"], d["dim"], d["G"], d["landing"], d["n_flights"], d["E"], d["E_L"], d["E_R"], d["E_h1"], d["E_h2"],
            "%.2f" % d["sd_LR"] if d["sd_LR"] else "-", "%.2f" % d["sd_h"] if d["sd_h"] else "-",
            d["phi_L"], d["phi_R"], d["nc_L"], d["nc_R"], d["h"]), flush=True)
    if sys.argv[1:]: return
    S = score(R, rng)
    print(json.dumps({k: v for k, v in S.items() if k != "seed_pairs"}, indent=1, default=float))
    for d in R: d.pop("_fl")
    json.dump(dict(scores=S, runs=R), open(os.path.join(ROOT, "results", "giveback_slow.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
