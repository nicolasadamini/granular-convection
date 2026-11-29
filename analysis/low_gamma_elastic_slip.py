#!/usr/bin/env python3
"""Note 53: zero-parameter on-plate elastic decompression slip at low Gamma.

Model (coherent Notes 46-50 + Note 53 elastic decompression slip, zero new fitted parameters):
    L_tot = L_fl(K_n06) + dL_el
    dL_el = f_clamp(H, muw, mu) * j_qs(Gamma) * (v_imp(Gamma) / omega) * phi_eff
where:
    phi_w   = 2 * H * omega / c_D,  c_2D = 0.629 * sqrt(kn), c_3D = c_2D / sqrt(69/40) (Note 47 EMT)
    phi_eff = phi_w / (1 + phi_w / (2 * pi * j_qs(Gamma)))
    j_qs    = Note 06 / Note 49 quiet on-plate dwell fraction 1 - u_land / (2 * pi)
    f_clamp = R_hold / (1 + R_hold), R_hold = H^2 / (6 * z_J^2) (Note 50 overburden clamping)
    drift   = L_tot * (1 - ((1 - w) + 0.75 * w) * E_n50(H/2, H, L_tot, muw, mu))

Scores:
  1. Pre-registered blind 2D/3D DEM test (runs/lowg53 + runs/lowg53_3d vs results/note53_predictions.json, P1-P4),
     including per-setting seed scatter and secondary Eulerian metrics.
  2. Full 139-run corpus (results/law_v7_check.json) + blind6 (results/blind6_check.json).
  3. Regression check on Note 49 depth49 (9 depth runs), Note 50 gb50 & 158/232 height bands,
     and frozen extended low-Gamma pool (depth49, gx40, ex43, xstar51).

usage: python3 analysis/low_gamma_elastic_slip.py   (writes results/low_gamma_elastic_slip.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta, load_phase
from lagrangian import one as lagr_one
from gamma_threshold import rise as gt_rise
import depth_and_xstar as dx
import depth_gamma_and_3dkappa as d49
import giveback_overburden as g50
import giveback_l0 as gb
import flight_lag as fl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def runs_root():
    r = os.path.join(ROOT, "runs")
    if os.path.isdir(os.path.join(r, "lowg53")):
        return r
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    return alt if os.path.isdir(alt) else r


RUNS = runs_root()

# Frozen extended low-Gamma directories (from pre-Note-53 repo state) so future runs never shift counts
EXT_LOWG_DIRS = [
    ("depth49", 2),
    ("depth49_3d", 3),
    ("gx40", 2),
    ("ex43", 2),
    ("xstar51", 2),
    ("xstar51_3d", 3),
]


def v_imp_norm(G):
    """Dimensionless inelastic-ball impact speed |v_ball(land) - v_plate(land)| / (A * omega)."""
    phi0 = math.asin(1.0 / G)
    tl, _ = fl._flight(G, phi0)
    return abs(math.cos(phi0 + tl) - (math.cos(phi0) - tl / G))


def phi_w_fn(dim, H, om, kn):
    """Round-trip elastic compression/decompression wave phase 2 * H * omega / c_D."""
    c_rat = 0.629 if dim == 2 else 0.629 / dx.EMT_RATIO
    return 2.0 * (H * om / math.sqrt(kn)) / c_rat


def f_clamp_n50(H, mw, mu):
    """Note 50 mid-bed Janssen overburden clamping probability R_hold / (1 + R_hold)."""
    zJ = g50.zJ_n50(mw, mu)
    rh = (H * H) / (6.0 * zJ * zJ)
    return rh / (1.0 + rh)


def predict_n53(dim, G, om, mw, mu, H, kn):
    """Coherent Notes 46-50 + Note 53 zero-parameter elastic decompression slip."""
    L_fl = g50.lag_ode_49(dim, G, om, mw, mu, H, True)
    j0 = d49.jqs(G)
    pw = phi_w_fn(dim, H, om, kn)
    if j0 <= 0.0:
        peff = 0.0
        dL_el = 0.0
    else:
        peff = pw / (1.0 + pw / (2.0 * math.pi * j0))
        dL_el = f_clamp_n50(H, mw, mu) * j0 * v_imp_norm(G) * (G / (om * om)) * peff
    L = L_fl + dL_el
    E50 = g50.E_n50(0.5 * H, H, L_fl, mw, mu)
    E53 = g50.E_n50(0.5 * H, H, L, mw, mu)
    X = H * om / math.sqrt(kn)
    Xs = dx.xstar_law(G, dim)
    w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
    fe = (1.0 - w) + 0.75 * w
    d50 = L_fl * (1.0 - fe * E50)
    d53 = L * (1.0 - fe * E53)
    lv8 = abs(fl.lag_v8(G, om, mw, H))
    dv8 = lv8 * (1.0 - fe * gb.E_note34(0.5 * H, G, om))
    return dict(
        L_fl=L_fl, dL_el=dL_el, L53=L, lv8=lv8,
        E50=E50, E53=E53, d50=d50, d53=d53, dv8=dv8,
        phi_w=pw, phi_eff=peff, j_qs=j0, f_clamp=f_clamp_n50(H, mw, mu),
    )


def measure_eulerian(pre):
    m = load_meta(pre)
    ph = load_phase(pre, m)
    cnt = ph["cnt"][:, 0]
    nb = len(cnt)
    dt = 2.0 * math.pi / m["omega"] / nb
    flr = ph["floor"][:, 0] / cnt / m["mass"]
    com = ph["com"][:, 0] / cnt
    H = float(2.0 * np.min(com))
    ys = (np.arange(ph["VW"].shape[1]) + 0.5) * m["Hbin"]
    mid = (ys >= 0.2 * H) & (ys <= 0.8 * H)
    vc = np.sum(ph["VC"][:, mid], axis=1) / np.maximum(np.sum(ph["NC"][:, mid], axis=1), 1e-9)
    vw = np.sum(ph["VW"][:, mid], axis=1) / np.maximum(np.sum(ph["NW"][:, mid], axis=1), 1e-9)
    in_air = flr < 0.05
    air_idx = np.where(in_air)[0]
    i_to = int(air_idx[0]) if len(air_idx) else 0
    is_pre = (~in_air) & (np.arange(nb) < i_to)
    dslip = (vc - vw) * dt
    return dict(
        H=H,
        lag_E_tot=float(np.sum(np.maximum(0.0, dslip))),
        drift_E=float(np.sum(dslip)),
        aPos=float(np.sum(np.maximum(0.0, dslip[in_air & (vc > 0)]))),
        aNeg=float(np.sum(np.maximum(0.0, dslip[in_air & (vc <= 0)]))),
        pUp=float(np.sum(np.maximum(0.0, dslip[(~in_air) & (vc > 0) & (~is_pre)]))),
        pre=float(np.sum(np.maximum(0.0, dslip[is_pre]))),
    )


def gm_stats(x):
    a = np.maximum(np.abs(np.asarray(x, float)), 1e-6)
    l = np.log(a)
    return dict(
        median=float(np.exp(np.median(l))),
        rms=float(np.exp(np.sqrt(np.mean(l ** 2)))),
        n=int(len(l)),
    )


def score_blind():
    preds = json.load(open(os.path.join(ROOT, "results/note53_predictions.json")))
    out_runs = []
    by = {}
    for entry in preds["runs"]:
        nm = entry["name"]
        sub = "lowg53" if entry["dim"] == 2 else "lowg53_3d"
        seeds = []
        for sd in entry["seeds"]:
            pre = os.path.join(RUNS, sub, f"{nm}_s{sd}")
            if not (os.path.exists(pre + ".phase") and os.path.exists(pre + ".pstrobe")):
                continue
            o = lagr_one(pre)
            eu = measure_eulerian(pre)
            rb, on, pk, fpk = gt_rise(pre)
            seeds.append(dict(
                seed=sd,
                H=float(o["H"]),
                lag_L=float(-o["lag_L"]),
                drift_L=float(-o["drift_L"]),
                E_L=float(o["E_L"]),
                lag_E_tot=eu["lag_E_tot"],
                drift_E=eu["drift_E"],
                aPos=eu["aPos"], aNeg=eu["aNeg"], pUp=eu["pUp"], pre=eu["pre"],
                rise=int(rb), flr_peak=float(fpk),
            ))
        if not seeds:
            continue
        H_m = float(np.mean([s["H"] for s in seeds]))
        lag_m = float(np.mean([s["lag_L"] for s in seeds]))
        drift_m = float(np.mean([s["drift_L"] for s in seeds]))
        E_m = float(np.mean([s["E_L"] for s in seeds]))
        lagE_m = float(np.mean([s["lag_E_tot"] for s in seeds]))
        drfE_m = float(np.mean([s["drift_E"] for s in seeds]))
        rise_m = float(np.mean([s["rise"] for s in seeds]))
        # Seed scatter ratios (max/min across seeds)
        ls = [max(1e-6, s["lag_L"]) for s in seeds]
        ds = [max(1e-6, s["drift_L"]) for s in seeds]
        lag_scat = float(max(ls) / min(ls)) if len(ls) > 1 else 1.0
        drf_scat = float(max(ds) / min(ds)) if len(ds) > 1 and min(ds) > 1e-4 else float("nan")
        at_H = predict_n53(entry["dim"], entry["Gamma"], entry["omega"], entry["muw"], entry["mu"], H_m, entry["kn"])
        row = dict(
            name=nm, group=entry["group"], dim=entry["dim"], n_seeds=len(seeds),
            Gamma=entry["Gamma"], omega=entry["omega"], muw=entry["muw"], mu=entry["mu"], kn=entry["kn"],
            H_est=entry["H_est"], H_meas=H_m, rise=rise_m,
            include_in_drift_rms=bool(entry["include_in_drift_rms"]),
            lag_L=lag_m, drift_L=drift_m, E_L=E_m,
            lag_E_tot=lagE_m, drift_E=drfE_m,
            lag_seed_ratio=lag_scat, drift_seed_ratio=drf_scat,
            # Pre-registered predictions at H_est
            lag_n53_pred=entry["lag_n53"], lag_n50_pred=entry["lag_n50"], lag_v8_pred=entry["lag_v8"],
            drift_n53_pred=entry["drift_n53"], drift_n50_pred=entry["drift_n50"], drift_v8_pred=entry["drift_v8"],
            # Evaluated at measured H_meas
            lag_n53_at_H=at_H["L53"], lag_n50_at_H=at_H["L_fl"], lag_v8_at_H=at_H["lv8"],
            drift_n53_at_H=at_H["d53"], drift_n50_at_H=at_H["d50"], drift_v8_at_H=at_H["dv8"],
            seeds=seeds,
        )
        out_runs.append(row)
        by[nm] = row

    # Evaluate pre-registered criteria P1-P4 strictly on primary metrics (lag_L, drift_L)
    r_2d_lag = by["lg_kn1e5"]["lag_L"] / by["lg_kn25e5"]["lag_L"]
    r_2d_drf = by["lg_kn1e5"]["drift_L"] / by["lg_kn25e5"]["drift_L"]
    mono_2d = bool(by["lg_kn25e5"]["lag_L"] < by["lg_kn5e5"]["lag_L"] < by["lg_kn1e5"]["lag_L"])
    P1 = bool(mono_2d and (r_2d_lag >= 1.45) and (r_2d_drf >= 1.45))

    r_3d_lag = by["lg3d_kn12e4"]["lag_L"] / by["lg3d_kn15e5"]["lag_L"]
    r_3d_drf = by["lg3d_kn12e4"]["drift_L"] / by["lg3d_kn15e5"]["drift_L"]
    p3d = [by["lg3d_kn15e5"], by["lg3d_kn12e4"]]
    st3_l_53 = gm_stats([r["lag_n53_pred"] / r["lag_L"] for r in p3d])
    st3_l_50 = gm_stats([r["lag_n50_pred"] / r["lag_L"] for r in p3d])
    st3_l_v8 = gm_stats([r["lag_v8_pred"] / r["lag_L"] for r in p3d])
    st3_d_53 = gm_stats([r["drift_n53_pred"] / r["drift_L"] for r in p3d])
    st3_d_50 = gm_stats([r["drift_n50_pred"] / r["drift_L"] for r in p3d])
    st3_d_v8 = gm_stats([r["drift_v8_pred"] / r["drift_L"] for r in p3d])
    P2 = bool(
        (r_3d_lag >= 1.40) and (r_3d_drf >= 1.40)
        and (st3_l_53["rms"] < st3_l_50["rms"]) and (st3_l_53["rms"] < st3_l_v8["rms"])
        and (st3_d_53["rms"] < st3_d_50["rms"]) and (st3_d_53["rms"] < st3_d_v8["rms"])
    )

    r_depth_soft = by["lg_H46_soft"]["lag_L"] / by["lg_H12_soft"]["lag_L"]
    r_mu_clamp = by["lg_mu15_soft"]["lag_L"] / by["lg_kn1e5"]["lag_L"]
    r_mu_drf = by["lg_mu15_soft"]["drift_L"] / by["lg_kn1e5"]["drift_L"]
    P3 = bool((r_depth_soft >= 3.5) and (r_mu_clamp <= 0.78))

    # P4: overall blind accuracy (10 settings for lag_L, 9 pre-registered settings for drift_L)
    st_l_53 = gm_stats([r["lag_n53_pred"] / r["lag_L"] for r in out_runs])
    st_l_50 = gm_stats([r["lag_n50_pred"] / r["lag_L"] for r in out_runs])
    st_l_v8 = gm_stats([r["lag_v8_pred"] / r["lag_L"] for r in out_runs])
    st_l_53_H = gm_stats([r["lag_n53_at_H"] / r["lag_L"] for r in out_runs])
    st_lE_53 = gm_stats([r["lag_n53_pred"] / r["lag_E_tot"] for r in out_runs])

    dr_runs = [r for r in out_runs if r["include_in_drift_rms"]]
    st_d_53 = gm_stats([r["drift_n53_pred"] / r["drift_L"] for r in dr_runs])
    st_d_50 = gm_stats([r["drift_n50_pred"] / r["drift_L"] for r in dr_runs])
    st_d_v8 = gm_stats([r["drift_v8_pred"] / r["drift_L"] for r in dr_runs])
    st_d_53_H = gm_stats([r["drift_n53_at_H"] / r["drift_L"] for r in dr_runs])
    st_dE_53 = gm_stats([r["drift_n53_pred"] / max(1e-4, r["drift_E"]) for r in dr_runs])

    P4 = bool(
        (st_l_53["rms"] <= 1.35) and (st_l_53["rms"] < st_l_50["rms"]) and (st_l_53["rms"] < st_l_v8["rms"])
        and (st_d_53["rms"] <= 1.40) and (st_d_53["rms"] < st_d_50["rms"]) and (st_d_53["rms"] < st_d_v8["rms"])
    )

    return dict(
        runs=out_runs,
        contrasts=dict(
            r_2d_kn_lag=r_2d_lag, r_2d_kn_drift=r_2d_drf, mono_2d_kn=mono_2d,
            r_3d_kn_lag=r_3d_lag, r_3d_kn_drift=r_3d_drf,
            r_depth_H46_H12_lag=r_depth_soft,
            r_mu15_mu50_lag=r_mu_clamp, r_mu15_mu50_drift=r_mu_drf,
            max_2d_lag_seed_ratio=float(max(r["lag_seed_ratio"] for r in out_runs if r["dim"] == 2)),
            max_3d_lag_seed_ratio=float(max(r["lag_seed_ratio"] for r in out_runs if r["dim"] == 3)),
            max_2d_drift_seed_ratio=float(max(r["drift_seed_ratio"] for r in dr_runs if r["dim"] == 2 and math.isfinite(r["drift_seed_ratio"]))),
            max_3d_drift_seed_ratio=float(max(r["drift_seed_ratio"] for r in dr_runs if r["dim"] == 3 and math.isfinite(r["drift_seed_ratio"]))),
        ),
        accuracy=dict(
            lag_all10_n53=st_l_53, lag_all10_n53_at_H=st_l_53_H, lag_all10_n50=st_l_50, lag_all10_v8=st_l_v8,
            lagE_all10_n53=st_lE_53,
            drift_9_n53=st_d_53, drift_9_n53_at_H=st_d_53_H, drift_9_n50=st_d_50, drift_9_v8=st_d_v8,
            driftE_9_n53=st_dE_53,
            d3_pair_lag_n53=st3_l_53, d3_pair_lag_n50=st3_l_50, d3_pair_lag_v8=st3_l_v8,
            d3_pair_drift_n53=st3_d_53, d3_pair_drift_n50=st3_d_50, d3_pair_drift_v8=st3_d_v8,
        ),
        criteria=dict(
            P1_2d_kn_knockout=P1,
            P2_3d_kn_knockout=P2,
            P3_overburden_clamping=P3,
            P4_overall_blind_accuracy=P4,
            passed=int(P1) + int(P2) + int(P3) + int(P4),
            total=4,
        ),
    )


def score_corpus():
    lv = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))
    out = {}
    for mode in ["law_v8", "note50_Kn06", "note53"]:
        ea, e2, e3, elo, elo3, ehi, eb05, eb15 = [], [], [], [], [], [], [], []
        la, llo = [], []
        eb6 = []
        for r in lv:
            G, om, mw, H, kn, dim = r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"]
            pr = predict_n53(dim, G, om, mw, 0.5, H, kn)
            if mode == "law_v8":
                pred = abs(r["v8"])
                lpred = abs(r["lag_v7"])
            elif mode == "note50_Kn06":
                pred = pr["d50"]
                lpred = pr["L_fl"]
            else:
                pred = pr["d53"]
                lpred = pr["L53"]
            rat = pred / abs(r["drift"])
            lrat = lpred / abs(r["lag"])
            ea.append(rat); (e2 if dim == 2 else e3).append(rat)
            la.append(lrat)
            if G <= 2.35:
                elo.append(rat); llo.append(lrat)
                if dim == 3:
                    elo3.append(rat)
            else:
                ehi.append(rat)
            if abs(r["drift"]) >= 0.05: eb05.append(rat)
            if abs(r["drift"]) >= 0.15: eb15.append(rat)
        for r in b6:
            G, om, mw, H, kn, dim = r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"], r["dim"]
            pr = predict_n53(dim, G, om, mw, 0.5, H, kn)
            pred = abs(r["v8_at_H"]) if mode == "law_v8" else (pr["d50"] if mode == "note50_Kn06" else pr["d53"])
            eb6.append(pred / abs(r["drift"]))
        out[mode] = dict(
            all139=gm_stats(ea), d2=gm_stats(e2), d3=gm_stats(e3),
            lowG7=gm_stats(elo), lowG7_3d=gm_stats(elo3), hiG132=gm_stats(ehi),
            big05=gm_stats(eb05), big15=gm_stats(eb15),
            lag_all139=gm_stats(la), lag_lowG7=gm_stats(llo),
            blind6=gm_stats(eb6),
        )
    return out


def score_regressions_and_ext():
    # 1. Note 49 depth49 (9 depth runs)
    j49 = json.load(open(os.path.join(ROOT, "results/depth_gamma_and_3dkappa.json")))
    r49_50, r49_53, r49_v8 = [], [], []
    for r in j49["blind"]["runs"]:
        if r["group"] == "kappa3d":
            continue
        kn = 5e5 if r["Gamma"] <= 2.4 else 1e6
        pr = predict_n53(r["dim"], r["Gamma"], r["omega"], r["muw"], r["mu"], r["H_meas"], kn)
        r49_50.append(pr["L_fl"] / r["lag_L_meas"])
        r49_53.append(pr["L53"] / r["lag_L_meas"])
        r49_v8.append(r["lag_v8_at_H"] / r["lag_L_meas"])

    # 2. Note 50 gb50 (9 runs) + height bands (158 interior, 232 all)
    j50 = json.load(open(os.path.join(ROOT, "results/giveback_overburden.json")))
    e50_old, e50_new = [], []
    for r in j50["blind"]["runs"]:
        pr = predict_n53(r["dim"], r["Gamma"], r["omega"], r["muw"], r["mu"], r["H_meas"], 5e5)
        e50_old.append(r["E_mid_n50_at_H"] - r["E_L"])
        e50_new.append(pr["E53"] - r["E_L"])

    gbp = json.load(open(os.path.join(ROOT, "results/giveback_profile.json")))
    bands = {}
    for key, lo, hi in [("interior_158", 0.10, 0.85), ("all_232", 0.0, 1.0)]:
        b50, b53 = [], []
        for r in gbp:
            pr = predict_n53(r["dim"], r["G"], r["om"], r["muw"], 0.5, r["H"], r.get("kn", 5e5))
            for b in r["bands"]:
                if lo * r["H"] <= b["z"] <= hi * r["H"] and b["lag"] < -0.05 and 0 <= b["E"] <= 1.2:
                    b50.append(g50.E_n50(b["z"], r["H"], pr["L_fl"], r["muw"], 0.5) - b["E"])
                    b53.append(g50.E_n50(b["z"], r["H"], pr["L53"], r["muw"], 0.5) - b["E"])
        bands[key] = dict(
            n=len(b50),
            n50=float(np.sqrt(np.mean(np.square(b50)))),
            n53=float(np.sqrt(np.mean(np.square(b53)))),
        )

    # 3. Frozen extended low-Gamma pool (G <= 2.30, muw >= 0.3, mu >= 0.3)
    ext_l50, ext_l53, ext_lv8 = [], [], []
    ext_d50, ext_d53, ext_dv8 = [], [], []
    for sub, d_def in EXT_LOWG_DIRS:
        for p in sorted(glob.glob(os.path.join(RUNS, sub, "*.meta"))):
            pre = p[:-5]
            if not os.path.exists(pre + ".phase"):
                continue
            m = load_meta(pre)
            if m["Gamma"] > 2.30 or m["muw"] < 0.3 or m.get("mu", 0.5) < 0.3:
                continue
            eu = measure_eulerian(pre)
            o = lagr_one(pre) if os.path.exists(pre + ".pstrobe") else {}
            lag_u = -o.get("lag_L", float("nan"))
            drf_u = -o.get("drift_L", float("nan"))
            if not math.isfinite(lag_u):
                lag_u = eu["lag_E_tot"]
            if not math.isfinite(drf_u):
                drf_u = eu["drift_E"]
            pr = predict_n53(d_def, m["Gamma"], m["omega"], m["muw"], m.get("mu", 0.5), eu["H"], m["kn"])
            ext_l50.append(pr["L_fl"] / lag_u)
            ext_l53.append(pr["L53"] / lag_u)
            ext_lv8.append(pr["lv8"] / lag_u)
            if drf_u > 0.002:
                ext_d50.append(pr["d50"] / drf_u)
                ext_d53.append(pr["d53"] / drf_u)
                ext_dv8.append(pr["dv8"] / drf_u)

    return dict(
        depth49_9=dict(n50=gm_stats(r49_50), n53=gm_stats(r49_53), v8=gm_stats(r49_v8)),
        gb50_E_rmse=dict(
            n50=float(np.sqrt(np.mean(np.square(e50_old)))),
            n53=float(np.sqrt(np.mean(np.square(e50_new)))),
        ),
        height_bands=bands,
        ext_lowG=dict(
            lag_n50=gm_stats(ext_l50), lag_n53=gm_stats(ext_l53), lag_v8=gm_stats(ext_lv8),
            drift_n50=gm_stats(ext_d50), drift_n53=gm_stats(ext_d53), drift_v8=gm_stats(ext_dv8),
        ),
    )


def main():
    blind = score_blind()
    corp = score_corpus()
    reg = score_regressions_and_ext()

    print("=" * 114)
    print("1. PRE-REGISTERED BLIND DEM TEST (runs/lowg53 + runs/lowg53_3d vs results/note53_predictions.json)")
    print("=" * 114)
    for r in blind["runs"]:
        sc_d = f"x{r['drift_seed_ratio']:.2f}" if math.isfinite(r["drift_seed_ratio"]) else "  -  "
        print(f"  {r['name']:13s} {r['dim']}D (n={r['n_seeds']}) H={r['H_meas']:4.1f} r={r['rise']:4.1f} | "
              f"lagL={r['lag_L']:.3f} (x{r['lag_seed_ratio']:.2f}) [n53:{r['lag_n53_pred']:.3f} n50:{r['lag_n50_pred']:.3f} v8:{r['lag_v8_pred']:.3f}] | "
              f"drfL={r['drift_L']:.3f} ({sc_d}) [n53:{r['drift_n53_pred']:.3f} n50:{r['drift_n50_pred']:.3f} v8:{r['drift_v8_pred']:.3f}] | "
              f"lagE={r['lag_E_tot']:.3f}")

    c, ac, cr = blind["contrasts"], blind["accuracy"], blind["criteria"]
    print(f"\n  Seed scatter (max/min across 2 seeds): 2D lag<=x{c['max_2d_lag_seed_ratio']:.2f}, 3D lag<=x{c['max_3d_lag_seed_ratio']:.2f} | "
          f"2D drift<=x{c['max_2d_drift_seed_ratio']:.2f}, 3D drift<=x{c['max_3d_drift_seed_ratio']:.2f}")
    print(f"  P1 (2D kn knockout): mono={c['mono_2d_kn']} lag_ratio=x{c['r_2d_kn_lag']:.2f} drift_ratio=x{c['r_2d_kn_drift']:.2f} (>=1.45) -> {'PASS' if cr['P1_2d_kn_knockout'] else 'FAIL'}")
    print(f"  P2 (3D kn knockout): lag_ratio=x{c['r_3d_kn_lag']:.2f} drift_ratio=x{c['r_3d_kn_drift']:.2f} (>=1.40) | "
          f"3D pair RMS lag n53=x{ac['d3_pair_lag_n53']['rms']:.2f} vs n50=x{ac['d3_pair_lag_n50']['rms']:.2f} v8=x{ac['d3_pair_lag_v8']['rms']:.2f}; "
          f"drift n53=x{ac['d3_pair_drift_n53']['rms']:.2f} vs n50=x{ac['d3_pair_drift_n50']['rms']:.2f} v8=x{ac['d3_pair_drift_v8']['rms']:.2f} -> {'PASS' if cr['P2_3d_kn_knockout'] else 'FAIL'}")
    print(f"  P3 (overburden clamping): H46/H12 lag=x{c['r_depth_H46_H12_lag']:.2f} (>=3.5) | mu15/mu50 lag={c['r_mu15_mu50_lag']:.2f} (<=0.78), drift={c['r_mu15_mu50_drift']:.2f} -> {'PASS' if cr['P3_overburden_clamping'] else 'FAIL'}")
    print(f"  P4 (overall blind accuracy): lag10 n53=x{ac['lag_all10_n53']['rms']:.3f} (at H: x{ac['lag_all10_n53_at_H']['rms']:.3f}, lagE: x{ac['lagE_all10_n53']['rms']:.3f}) "
          f"vs n50=x{ac['lag_all10_n50']['rms']:.3f} v8=x{ac['lag_all10_v8']['rms']:.3f} | "
          f"drift9 n53=x{ac['drift_9_n53']['rms']:.3f} (at H: x{ac['drift_9_n53_at_H']['rms']:.3f}) "
          f"vs n50=x{ac['drift_9_n50']['rms']:.3f} v8=x{ac['drift_9_v8']['rms']:.3f} -> {'PASS' if cr['P4_overall_blind_accuracy'] else 'FAIL'}")
    print(f"  CRITERIA PASSED: {cr['passed']} / {cr['total']}")

    print("\n" + "=" * 114)
    print("2. FULL 139-RUN CORPUS + BLIND6")
    print("=" * 114)
    for m, s in corp.items():
        print(f"  {m:12s} | all139: x{s['all139']['median']:.2f}/x{s['all139']['rms']:.3f} (2D x{s['d2']['rms']:.3f}, 3D x{s['d3']['rms']:.3f}) | "
              f"G<=2.3(7): x{s['lowG7']['rms']:.3f} (3D x{s['lowG7_3d']['rms']:.3f}) | "
              f"lag139: x{s['lag_all139']['rms']:.3f} (lo7 x{s['lag_lowG7']['rms']:.3f}) | blind6: x{s['blind6']['rms']:.3f}")

    print("\n" + "=" * 114)
    print("3. REGRESSIONS & FROZEN EXTENDED LOW-GAMMA POOL")
    print("=" * 114)
    d49r = reg["depth49_9"]
    print(f"  depth49 (9 runs, lag):    n53=x{d49r['n53']['rms']:.3f} | n50=x{d49r['n50']['rms']:.3f} | v8=x{d49r['v8']['rms']:.3f}")
    print(f"  gb50 (9 runs, E RMSE):    n53={reg['gb50_E_rmse']['n53']:.4f} | n50={reg['gb50_E_rmse']['n50']:.4f}")
    for k in ("interior_158", "all_232"):
        b = reg["height_bands"][k]
        print(f"  bands {k:12s} (n={b['n']}): n53={b['n53']:.4f} | n50={b['n50']:.4f}")
    ex = reg["ext_lowG"]
    print(f"  ext low-G lag   (n={ex['lag_n53']['n']:2d}):   n53=x{ex['lag_n53']['rms']:.3f} | n50=x{ex['lag_n50']['rms']:.3f} | v8=x{ex['lag_v8']['rms']:.3f}")
    print(f"  ext low-G drift (n={ex['drift_n53']['n']:2d}):   n53=x{ex['drift_n53']['rms']:.3f} | n50=x{ex['drift_n50']['rms']:.3f} | v8=x{ex['drift_v8']['rms']:.3f}")

    out = dict(blind=blind, corpus=corp, regressions=reg)
    outp = os.path.join(ROOT, "results/low_gamma_elastic_slip.json")
    with open(outp, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {outp}")


if __name__ == "__main__":
    main()
