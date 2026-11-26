#!/usr/bin/env python3
"""Note 46: zero-parameter rolling-wedge derivation of kappa(muw, mu).

Derives the wall-layer slip share of the flight excursion from rigid-body force and torque balance
on a wall grain rolling between a flat wall (velocity vw) and a stationary bulk (0) under isotropic
in-flight stress (sigma_xx = sigma_yy, note 06):

    kappa_E(muw, mu) = min(1/2, (2/pi) * arctan(min(muw, 3*mu))).

Checks:
  1. Scores the pre-registered blind test (results/kappa_rw_predictions.json) on runs/rw46 (2D)
     and runs/rw46_3d (3D), including cycle-by-cycle flight consistency (rise_sd, skips).
  2. Compares against all existing 2D muw-sweep runs (mw, sweep), 2D mu-sweep runs (q36, quick),
     and 3D runs (d3).
  3. Replaces law v8's 3-parameter fitted kappa(muw) across all 139 runs (results/law_v7_check.json)
     and the 9 blind6 runs (results/blind6_check.json).

usage: kappa_rolling_wedge.py   (writes results/kappa_rolling_wedge.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta
import wall_layer as WL
import flight_lag as FL
from drift_budget import budget
from lagrangian import frames, one as lagr_one

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.exists(os.path.join(RUNS, "rw46")):
    # Fallback when executed inside a git worktree whose runs/ stays in the main clone
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.exists(alt):
        RUNS = alt


def kappa_rw(muw, mu=0.5):
    """Zero-parameter rolling-wedge prediction for Eulerian kappa_E = -lag / excursion."""
    if muw <= 0 or mu <= 0:
        return 0.0
    return float(min(0.5, (2.0 / np.pi) * np.arctan(min(muw, 3.0 * mu))))


def kappa_rival_1c(muw, mu=0.5):
    """Single-bulk-contact rival without the 3*mu co-rotating vertical-neighbour torque cap."""
    if muw <= 0:
        return 0.0
    return float(min(0.5, (np.arctan(muw) + np.arctan(min(muw, mu))) / np.pi))


def measure_run(path, with_lagr=False):
    m = load_meta(path)
    x = WL.measured_inputs(path)
    b = budget(path)
    dt = (2 * np.pi / m["omega"]) / 48.0
    yc = np.cumsum(x["VC"] - np.mean(x["VC"])) * dt
    ex_E = float(yc.max() - yc.min())
    ph = WL.load_phase(path, m)
    H = x["H"]
    hs = slice(int(0.2 * H), int(0.8 * H))
    fn = ph["FnW"][:, hs].sum(1)
    ft = ph["FtL"][:, hs].sum(1) + ph["FtR"][:, hs].sum(1)
    mask = x["VC"] > 0.15 * x["VC"].max()
    mu_r = float(-np.sum(ft[mask]) / np.sum(fn[mask])) if np.sum(fn[mask]) > 0 else float("nan")
    nf_r = float(np.mean(x["Fn"][mask])) if np.any(mask) else float("nan")
    out = dict(
        name=os.path.basename(path), muw=float(m["muw"]), mu=float(m.get("mu", 0.5)),
        H=float(H), G=float(m["Gamma"]), om=float(m["omega"]),
        ex_E=ex_E, lag_E=float(-b["lag"]), kap_E=float(-b["lag"] / ex_E),
        E_E=float(b["E"]), mu_r=mu_r, nf_r=nf_r,
    )
    if with_lagr and os.path.exists(path + ".pstrobe"):
        o = lagr_one(path)
        fs = frames(path, m)
        W = m["W"]
        rises, yc_a = [], []
        for fr in fs:
            c = (fr[0, :, 1] >= 0.2 * H) & (fr[0, :, 1] < 0.8 * H) & (np.abs(fr[0, :, 0] - 0.5 * W) < 0.25 * W)
            y = fr[:, c, 1].mean(1)
            yc_a.append(y)
            rises.append(float(y.max() - y.min()))
        rises = np.array(rises)
        ym = np.mean(yc_a, 0)
        ex_L = float(ym.max() - ym.min())
        out.update(
            ex_L=ex_L, lag_L=float(-o["lag_L"]), kap_L=float(-o["lag_L"] / ex_L),
            E_L=float(o["E_L"]), drift=float(o["drift_tracked"]),
            rise_sd=float(np.std(rises)), skips=float(np.mean(rises < 0.5)),
        )
    return out


def gm(x):
    l = np.log(np.abs(np.asarray(x, float)))
    return float(np.exp(np.median(l))), float(np.exp(np.sqrt(np.mean(l ** 2))))


def main():
    preds = json.load(open(os.path.join(ROOT, "results", "kappa_rw_predictions.json")))
    print("=" * 84)
    print("1. PRE-REGISTERED BLIND TEST (runs/rw46 in 2D, runs/rw46_3d in 3D)")
    print("=" * 84)
    blind_2d = []
    for entry in preds["runs_2d"]:
        seeds_res = []
        for sd in entry["seeds"]:
            p = os.path.join(RUNS, "rw46", f"{entry['name']}_s{sd}")
            if os.path.exists(p + ".phase"):
                seeds_res.append(measure_run(p, with_lagr=True))
        if not seeds_res:
            continue
        ke = float(np.mean([r["kap_E"] for r in seeds_res]))
        kl = float(np.mean([r["kap_L"] for r in seeds_res]))
        rsd = float(np.mean([r["rise_sd"] for r in seeds_res]))
        sk = float(np.mean([r["skips"] for r in seeds_res]))
        mur = float(np.mean([r["mu_r"] for r in seeds_res]))
        row = dict(
            name=entry["name"], muw=entry["muw"], mu=entry["mu"], n=len(seeds_res),
            kap_E=ke, kap_L=kl, pred_rw=entry["pred_rw"], pred_rival_1c=entry["pred_rival_1c"],
            pred_v8=entry["pred_v8"], err_rw=ke - entry["pred_rw"],
            rise_sd=rsd, skips=sk, mu_r=mur, seeds=seeds_res,
        )
        blind_2d.append(row)
        print(f"  2D {entry['name']:16s} mw={entry['muw']:.2f} mu={entry['mu']:.2f} (n={len(seeds_res)}) | "
              f"kap_E={ke:.3f} (kap_L={kl:.3f}) | rw={entry['pred_rw']:.3f} (err {ke-entry['pred_rw']:+.3f}) | "
              f"1c={entry['pred_rival_1c']:.3f} | v8={entry['pred_v8']:.3f} | rsd={rsd:.2f} skip={sk:.2f}")

    blind_3d = []
    for entry in preds["runs_3d"]:
        seeds_res = []
        for sd in entry["seeds"]:
            p = os.path.join(RUNS, "rw46_3d", f"{entry['name']}_s{sd}")
            if os.path.exists(p + ".phase"):
                seeds_res.append(measure_run(p, with_lagr=True))
        if not seeds_res:
            continue
        ke = float(np.mean([r["kap_E"] for r in seeds_res]))
        kl = float(np.mean([r["kap_L"] for r in seeds_res]))
        rsd = float(np.mean([r["rise_sd"] for r in seeds_res]))
        sk = float(np.mean([r["skips"] for r in seeds_res]))
        row = dict(
            name=entry["name"], muw=entry["muw"], mu=entry["mu"], n=len(seeds_res),
            kap_E=ke, kap_L=kl, pred_rw=entry["pred_rw"], pred_v8=entry["pred_v8"],
            err_rw=ke - entry["pred_rw"], rise_sd=rsd, skips=sk, seeds=seeds_res,
        )
        blind_3d.append(row)
        print(f"  3D {entry['name']:16s} mw={entry['muw']:.2f} mu={entry['mu']:.2f} (n={len(seeds_res)}) | "
              f"kap_E={ke:.3f} (kap_L={kl:.3f}) | rw={entry['pred_rw']:.3f} (err {ke-entry['pred_rw']:+.3f}) | "
              f"v8={entry['pred_v8']:.3f} | rsd={rsd:.2f} skip={sk:.2f}")

    by = {r["name"]: r for r in blind_2d}
    rmse_rw = float(np.sqrt(np.mean([(r["kap_E"] - r["pred_rw"]) ** 2 for r in blind_2d])))
    rmse_1c = float(np.sqrt(np.mean([(r["kap_E"] - r["pred_rival_1c"]) ** 2 for r in blind_2d])))
    rmse_v8 = float(np.sqrt(np.mean([(r["kap_E"] - r["pred_v8"]) ** 2 for r in blind_2d])))
    P1 = bool(rmse_rw <= 0.045 and rmse_rw <= 0.5 * rmse_v8)
    P2 = bool("rw_mw090_mu030" in by and by["rw_mw090_mu030"]["kap_E"] >= 0.40)
    P3 = bool(
        "rw_mw040_mu015" in by and "rw_mw040_mu050" in by
        and abs(by["rw_mw040_mu015"]["kap_E"] - by["rw_mw040_mu050"]["kap_E"]) <= 0.05
        and abs(by["rw_mw040_mu015"]["kap_E"] - 0.242) <= 0.05
        and abs(by["rw_mw040_mu050"]["kap_E"] - 0.242) <= 0.05
    )
    P4 = bool(
        "rw_mw075_mu008" in by and "rw_mw075_mu015" in by
        and by["rw_mw075_mu008"]["kap_E"] < by["rw_mw075_mu015"]["kap_E"] < 0.35
        and abs(by["rw_mw075_mu008"]["kap_E"] - 0.150) <= 0.05
        and abs(by["rw_mw075_mu015"]["kap_E"] - 0.269) <= 0.05
    )
    print(f"\n  2D blind RMSE: rw (0-param) = {rmse_rw:.3f} | rival_1c = {rmse_1c:.3f} | law v8 (3-param) = {rmse_v8:.3f}")
    print(f"  Criteria: P1={P1}, P2={P2}, P3={P3}, P4={P4}")

    # 2. Existing corpus checks
    print("\n" + "=" * 84)
    print("2. EXISTING 2D/3D (muw, mu) SERIES + LAW v8 REPLACEMENT ON 139 RUNS & blind6")
    print("=" * 84)
    existing = []
    for pref in ["sweep/s_mw0.1", "mw/m_0.15", "mw/m_0.2", "sweep/s_mw0.25", "mw/m_0.35",
                 "sweep/s_ref", "mw/m_0.75", "sweep/s_mw1.0", "mw/m_1.5",
                 "d3/d_mw0.15", "d3/d_ref", "d3/d_mw1.0"]:
        p = os.path.join(RUNS, pref)
        if not os.path.exists(p + ".phase"):
            continue
        d = measure_run(p)
        d["set"] = "3d" if pref.startswith("d3/") else "2d_mw"
        d["pred_rw"] = kappa_rw(d["muw"], d["mu"])
        d["pred_v8"] = FL.kappa(d["muw"]) / 0.81
        existing.append(d)
    q36_g = {}
    for f in sorted(glob.glob(os.path.join(RUNS, "quick/q_ref*.meta")) + glob.glob(os.path.join(RUNS, "q36/mu*.meta"))):
        d = measure_run(f[:-5])
        q36_g.setdefault(round(d["mu"], 2), []).append(d)
    for mu, rs in sorted(q36_g.items()):
        existing.append(dict(
            name=f"q36_mu{mu:.2f}", set="2d_q36", muw=0.5, mu=mu,
            kap_E=float(np.mean([r["kap_E"] for r in rs])),
            pred_rw=kappa_rw(0.5, mu), pred_v8=FL.kappa(0.5) / 0.81,
        ))
    for s in ("2d_mw", "2d_q36", "3d"):
        sub = [r for r in existing if r["set"] == s]
        erw = float(np.sqrt(np.mean([(r["kap_E"] - r["pred_rw"]) ** 2 for r in sub])))
        ev8 = float(np.sqrt(np.mean([(r["kap_E"] - r["pred_v8"]) ** 2 for r in sub])))
        print(f"  Existing {s:7s} (n={len(sub):2d}): 0-param rw RMSE = {erw:.3f} | law v8 RMSE = {ev8:.3f}")

    # Replace kappa_v8 inside law v8 on 139 runs + blind6
    rows = [r for r in json.load(open(os.path.join(ROOT, "results/law_v7_check.json"))) if r["drift"] < 0]
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))
    scores = {}
    for fac_name, fac in [("ex_ratio_0.85_only", 0.85), ("single_prefactor_0.76", 0.76)]:
        scores[fac_name] = {}
        print(f"\n  Law v8 with {fac_name} * kappa_rw (replacing 3-param kappa_v8):")
        for lab, sel in [("all", lambda r: True), ("2D", lambda r: r["dim"] == 2),
                         ("3D", lambda r: r["dim"] == 3), ("|drift|>=0.15", lambda r: r["drift"] < -0.15)]:
            sub = [r for r in rows if sel(r)]
            pv8, prw = [], []
            for r in sub:
                g = FL.gap_ratio(r["G"])
                v8 = FL.law_v8(r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"], g, 0.75)
                rk = (fac * kappa_rw(r["mw"], 0.5)) / (0.89 * FL.kappa(r["mw"]))
                pv8.append(v8 / r["drift"]); prw.append((v8 * rk) / r["drift"])
            m8, s8 = gm(pv8); mr, sr = gm(prw)
            scores[fac_name][lab] = dict(n=len(sub), v8=[m8, s8], rw=[mr, sr])
            print(f"    {lab:13s} (n={len(sub):3d}): v8 med x{m8:.2f} rms x{s8:.2f} | rw med x{mr:.2f} rms x{sr:.2f}")
        pv8, prw = [], []
        for r in b6:
            g = FL.gap_ratio(r["Gamma"])
            v8 = FL.law_v8(r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"], r["dim"], g, 0.75)
            rk = (fac * kappa_rw(r["muw"], 0.5)) / (0.89 * FL.kappa(r["muw"]))
            pv8.append(v8 / r["drift"]); prw.append((v8 * rk) / r["drift"])
        m8, s8 = gm(pv8); mr, sr = gm(prw)
        scores[fac_name]["blind6"] = dict(n=len(b6), v8=[m8, s8], rw=[mr, sr])
        print(f"    {'blind6':13s} (n={len(b6):3d}): v8 med x{m8:.2f} rms x{s8:.2f} | rw med x{mr:.2f} rms x{sr:.2f}")

    out = dict(
        blind_2d=blind_2d, blind_3d=blind_3d,
        blind_2d_rmse=dict(rw=rmse_rw, rival_1c=rmse_1c, v8=rmse_v8),
        criteria=dict(P1=P1, P2=P2, P3=P3, P4=P4),
        existing=existing, law_v8_scores=scores,
    )
    json.dump(out, open(os.path.join(ROOT, "results", "kappa_rolling_wedge.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
