#!/usr/bin/env python3
"""Note 72: Pre-registered blind 2D/3D test of:
  Part A (Hertz-Mindlin nonlinear contact, hertz=1):
    Do Law v9's five physical pieces (sharp drift/lag, kappa(muw), X* sharp/spread
    crossover via drop-test Hertz wave speed c_Hertz, and spread f(dil) + muw clamping)
    survive nonlinear Hertz-Mindlin contact with zero refitting?
  Part B (Linear soft-bed lag closure, hertz=0):
    Does Note 71's 1-parameter candidate closure
        dL_sp = 67.0 * w_spread * f_clamp * dH_el * dil_J4 * sqrt(j_qs)
    generalize out-of-sample to 12 fresh 2D/3D linear soft-bed runs?

Usage:
  python3 analysis/hertz_v9_blind.py --preregister   (writes results/note72_predictions.json)
  python3 analysis/hertz_v9_blind.py                 (scores runs/n72_* -> results/hertz_v9_blind.json)
"""
import argparse, glob, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import giveback_slow as gs
import return_map as rm
import low_gamma_elastic_slip as lg53
import law_v9 as v9
import soft_lag_diag as s71
from drift_budget import budget as db_budget
from drop_test import one as drop_one
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "drop72_hertz")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

# Frozen Hertz drop-test wave-speed fit parameters (measured from runs/drop72_hertz, zero convection runs)
# Verified dynamically in fit_hertz_drops()
C_SP_N71 = 67.0


def rise_clean(r):
    m = load_meta(r)
    ph = load_phase(r, m)
    cnt = np.maximum(ph["cnt"][:, 0], 1e-9)
    f = ph["floor"][:, 0] / cnt
    f = f / max(float(f.mean()), 1e-9)
    nb = len(f)
    kp = int(np.argmax(f))
    rb = nb
    for k in range(1, nb):
        if f[(kp - k) % nb] <= 0.5:
            rb = k
            break
    k0 = (kp - rb + 1) % nb
    return int(rb), int(k0), int(kp), float(f[kp])


def spearman(x, y):
    if len(x) < 3:
        return None
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    def rank(a):
        order = np.argsort(a)
        ranks = np.empty_like(a)
        i = 0
        while i < len(a):
            j = i
            while j + 1 < len(a) and a[order[j + 1]] == a[order[i]]:
                j += 1
            rv = 0.5 * (i + j)
            for k in range(i, j + 1):
                ranks[order[k]] = rv
            i = j + 1
        return ranks
    rx, ry = rank(x), rank(y)
    if np.std(rx) < 1e-12 or np.std(ry) < 1e-12:
        return None
    return float(np.corrcoef(rx, ry)[0, 1])


def log_stats(ratios):
    arr = np.asarray(ratios, float)
    arr = arr[np.isfinite(arr) & (arr > 0)]
    if len(arr) == 0:
        return None
    l = np.log(arr)
    return dict(n=int(len(arr)), median=float(np.exp(np.median(l))), rms=float(np.exp(np.sqrt(np.mean(l * l)))))


def fit_hertz_drops():
    """Fit Hertzian shock wave speed c_Hertz(dim, kn_H, v_imp) from drop tests ONLY (runs/drop72_hertz)."""
    ddir = os.path.join(RUNS, "drop72_hertz")
    drops = [drop_one(f[:-8]) for f in sorted(glob.glob(os.path.join(ddir, "*.pstrobe")))]
    r2 = [r for r in drops if r["dim"] == 2]
    r3 = [r for r in drops if r["dim"] == 3]
    y2 = np.log([r["H"] / r["t_decel"] for r in r2])
    X2 = np.column_stack([
        np.ones(len(r2)),
        np.log([r["kn"] for r in r2]),
        np.log([abs(r["vin"]) for r in r2]),
    ])
    b, *_ = np.linalg.lstsq(X2, y2, rcond=None)
    a2 = float(math.exp(b[0]))
    p_kn = float(b[1])
    p_v = float(b[2])
    rms2 = float(math.exp(np.sqrt(np.mean((y2 - X2 @ b) ** 2))))
    rats3 = [
        (r["H"] / r["t_decel"]) / (a2 * (r["kn"] ** p_kn) * (abs(r["vin"]) ** p_v))
        for r in r3
    ]
    r32 = float(np.mean(rats3))
    return dict(
        a2=a2, p_kn=p_kn, p_v=p_v, r32=r32, rms2=rms2,
        drops=[dict(
            name=r["name"], dim=r["dim"], H=float(r["H"]), kn=float(r["kn"]),
            vin=float(abs(r["vin"])), t_decel=float(r["t_decel"]),
            c_meas=float(r["H"] / r["t_decel"]), e_eff=float(r["e_eff"]),
        ) for r in drops],
    )


def hertz_kn_eq(dim, kn_h, v_imp, fit):
    c2 = fit["a2"] * (kn_h ** fit["p_kn"]) * (max(v_imp, 0.1) ** fit["p_v"])
    cH = c2 if int(dim) == 2 else fit["r32"] * c2
    c_rat = 0.629 if int(dim) == 2 else 0.629 / math.sqrt(69.0 / 40.0)
    return float((cH / c_rat) ** 2), float(cH)


# Pre-registered Part A (Hertz-Mindlin, hertz=1) settings: 10 settings x 2 seeds = 20 runs
PART_A_SPECS = [
    # 2D Hertz sharp (4 settings: muw sweep 0.30/0.55/0.80 at W=24 G=2.6 + higher-G control G=3.1)
    dict(name="h2d_sh_mw30_G26", dim=2, W=24, Ly=1, N=520, H_est=20.5, G=2.6, om=1.6, mw=0.30, kn=3e8, role="sharp", pair="h2d_mw30"),
    dict(name="h2d_sh_mw55_G26", dim=2, W=24, Ly=1, N=520, H_est=20.5, G=2.6, om=1.6, mw=0.55, kn=3e8, role="sharp", pair=None),
    dict(name="h2d_sh_mw80_G26", dim=2, W=24, Ly=1, N=520, H_est=20.5, G=2.6, om=1.6, mw=0.80, kn=3e8, role="sharp", pair="h2d_mw80"),
    dict(name="h2d_sh_mw50_G31", dim=2, W=20, Ly=1, N=320, H_est=15.2, G=3.1, om=1.8, mw=0.50, kn=5e8, role="sharp", pair=None),
    # 2D Hertz spread (2 settings paired with h2d_sh_mw30 & h2d_sh_mw80)
    dict(name="h2d_sp_mw30_G26", dim=2, W=24, Ly=1, N=520, H_est=20.5, G=2.6, om=1.6, mw=0.30, kn=4e6, role="spread", pair="h2d_mw30"),
    dict(name="h2d_sp_mw80_G26", dim=2, W=24, Ly=1, N=520, H_est=20.5, G=2.6, om=1.6, mw=0.80, kn=4e6, role="spread", pair="h2d_mw80"),
    # 3D Hertz sharp & spread pairs (muw = 0.30 vs 0.80 at W=15, Ly=5, G=2.5, om=1.4)
    dict(name="h3d_sh_mw30_G25", dim=3, W=15, Ly=5, N=1120, H_est=14.2, G=2.5, om=1.4, mw=0.30, kn=1.5e8, role="sharp", pair="h3d_mw30"),
    dict(name="h3d_sh_mw80_G25", dim=3, W=15, Ly=5, N=1120, H_est=14.2, G=2.5, om=1.4, mw=0.80, kn=1.5e8, role="sharp", pair="h3d_mw80"),
    dict(name="h3d_sp_mw30_G25", dim=3, W=15, Ly=5, N=1120, H_est=14.2, G=2.5, om=1.4, mw=0.30, kn=1.5e6, role="spread", pair="h3d_mw30"),
    dict(name="h3d_sp_mw80_G25", dim=3, W=15, Ly=5, N=1120, H_est=14.2, G=2.5, om=1.4, mw=0.80, kn=1.5e6, role="spread", pair="h3d_mw80"),
]

# Pre-registered Part B (Linear DEM, hertz=0) soft-bed lag closure blind settings: 6 settings x 2 seeds = 12 runs
PART_B_SPECS = [
    dict(name="l2d_W26_mw40_G22", dim=2, W=26, Ly=1, N=660, H_est=24.0, G=2.2, om=1.7, mw=0.40, kn=18000, clamped=False),
    dict(name="l2d_W22_mw60_G24", dim=2, W=22, Ly=1, N=630, H_est=27.0, G=2.4, om=1.7, mw=0.60, kn=30000, clamped=False),
    dict(name="l2d_W12_mw85_G24", dim=2, W=12, Ly=1, N=310, H_est=24.0, G=2.4, om=1.8, mw=0.85, kn=26000, clamped=True),
    dict(name="l3d_W20_mw40_G24", dim=3, W=20, Ly=5, N=1950, H_est=18.5, G=2.4, om=1.8, mw=0.40, kn=30000, clamped=False),
    dict(name="l3d_W16_mw55_G23", dim=3, W=16, Ly=5, N=1780, H_est=21.0, G=2.3, om=1.7, mw=0.55, kn=30000, clamped=False),
    dict(name="l3d_W12_mw80_G25", dim=3, W=12, Ly=5, N=1150, H_est=18.0, G=2.5, om=1.9, mw=0.80, kn=38000, clamped=True),
]

SEEDS = (111, 112)


def preregister():
    fit = fit_hertz_drops()
    part_a = []
    for sp in PART_A_SPECS:
        A = sp["G"] / (sp["om"] ** 2)
        v_imp = float(lg53.v_imp_norm(sp["G"]) * A * sp["om"])
        keq, cH = hertz_kn_eq(sp["dim"], sp["kn"], v_imp, fit)
        pv = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["mw"], 0.5, sp["H_est"], sp["W"], keq)
        pc = s71.predict_v9_plus_sp(sp["dim"], sp["G"], sp["om"], sp["mw"], 0.5, sp["H_est"], sp["W"], keq, C_SP_N71)
        part_a.append(dict(
            **sp, seeds=list(SEEDS), v_imp=v_imp, c_hertz=cH, kn_eq=keq,
            phi_w_deg=float(math.degrees(pv["phi_w"])),
            pw_star_deg=float(math.degrees(pv["pw_star_fp"])),
            xr_fp=float(pv["xr_fp"]),
            pred_class="spread" if pv["xr_fp"] >= 1.0 else "sharp",
            dil_v9=float(pv["dil"]), f_v9=float(pv["f_eff"]),
            L_v9=float(pv["lag"]), D_v9=float(pv["drift"]),
            L_cand=float(pc["lag"]), D_cand=float(pc["drift"]),
        ))
    part_b = []
    for sp in PART_B_SPECS:
        pv = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["mw"], 0.5, sp["H_est"], sp["W"], sp["kn"])
        pc = s71.predict_v9_plus_sp(sp["dim"], sp["G"], sp["om"], sp["mw"], 0.5, sp["H_est"], sp["W"], sp["kn"], C_SP_N71)
        part_b.append(dict(
            **sp, seeds=list(SEEDS),
            phi_w_deg=float(math.degrees(pv["phi_w"])),
            pw_star_deg=float(math.degrees(pv["pw_star_fp"])),
            xr_fp=float(pv["xr_fp"]),
            dil_v9=float(pv["dil"]), f_v9=float(pv["f_eff"]),
            L_v9=float(pv["lag"]), D_v9=float(pv["drift"]),
            dL_sp=float(pc["dL_sp"]), L_cand=float(pc["lag"]), D_cand=float(pc["drift"]),
            D_v8=float(pv["v8_drift"]),
        ))
    pred = dict(
        note=72,
        description="Pre-registered blind 2D/3D test of Law v9 under Hertz-Mindlin nonlinear contact (Part A) and Note 71's 1-parameter soft-bed lag closure dL_sp (Part B).",
        hertz_drop_fit=fit,
        c_sp_frozen=C_SP_N71,
        criteria=dict(
            H1="Hertz sharp (12 runs): frozen Law v9 drift RMS <= 1.45, lag RMS <= 1.35, and muw-scaling D(0.80)/D(0.30) >= 1.6 in both 2D and 3D.",
            H2="Hertz X* classification (20 runs): >= 90% accuracy on clear landings (rise <= 6 sharp or >= 10 spread) using drop-test c_Hertz in Law v9 Piece 5A.",
            H3="Hertz spread muw-clamping (2D W=24 and 3D W=15): raising muw 0.30 -> 0.80 cuts measured dil by >= 1.8x AND raises f_obs in both 2D and 3D, with dil_J4 RMS <= 0.025.",
            H4="Hertz spread f(dil) (8 spread/sharp pairs): Spearman(dil, f_obs) <= -0.70 and Law v9 f_spread beats constant f=0.75 on f RMS.",
            L1="Linear soft-bed lag closure (12 unseen 2D/3D runs): frozen Law v9 + dL_sp (C=67.0) beats base Law v9 on db_L RMS with RMS <= 1.30 and median in [0.85, 1.18], and L_obs/L_v9 is smaller on clamped W=12 controls than unclamped settings.",
            L2="Linear soft-bed drift closure (12 unseen 2D/3D runs): frozen Law v9 + dL_sp beats both base Law v9 and Law v8 on tracked gs_D RMS with RMS <= 1.35 and median in [0.80, 1.25].",
        ),
        part_a_hertz=part_a,
        part_b_lag=part_b,
    )
    out_path = os.path.join(ROOT, "results/note72_predictions.json")
    with open(out_path, "w") as f:
        json.dump(pred, f, indent=1)
    print(f"Wrote pre-registration {out_path}")
    print(f"Hertz drop-test fit: c_2D = {fit['a2']:.4f} * kn^{fit['p_kn']:.3f} * v^{fit['p_v']:.3f} (RMS x{fit['rms2']:.3f}), c_3D/c_2D = {fit['r32']:.3f}")
    print("\nPart A (Hertz, 10 settings x 2 seeds = 20 runs):")
    for r in part_a:
        print(f"  {r['name']:<18} {r['dim']}D kn={r['kn']:.1e} cH={r['c_hertz']:5.1f} pw={r['phi_w_deg']:4.1f}/{r['pw_star_deg']:4.1f} ({r['pred_class']:<6}) dil={r['dil_v9']:.3f} f={r['f_v9']:.2f} L={r['L_v9']:.3f} D={r['D_v9']:.3f}")
    print("\nPart B (Linear soft-bed lag, 6 settings x 2 seeds = 12 runs):")
    for r in part_b:
        print(f"  {r['name']:<18} {r['dim']}D kn={r['kn']:5.0f} pw={r['phi_w_deg']:4.1f} dil={r['dil_v9']:.3f} L_v9={r['L_v9']:.3f} L_c={r['L_cand']:.3f} D_v9={r['D_v9']:.3f} D_c={r['D_cand']:.3f}")


def measure_run(pre):
    m, fl = gs.flights(pre)
    db = db_budget(pre)
    dim = int(m.get("dim", 2))
    G = float(m["Gamma"])
    om = float(m["omega"])
    W = float(m["W"])
    mw = float(m.get("muw", 0.5))
    mu = float(m.get("mu", 0.5))
    kn = float(m["kn"])
    h = float(np.mean([f["h"] for f in fl])) if fl else float(db["H"])
    nc_tot = sum(f["n_cyc"] for f in fl) if fl else 1.0
    L_tot = -sum(f["lag"] for f in fl) if fl else float("nan")
    D_tot = -sum(f["drift"] for f in fl) if fl else float("nan")
    E = float((L_tot - D_tot) / L_tot) if (fl and L_tot > 0) else float("nan")
    rb, k0, kp, fpk = rise_clean(pre)
    return dict(
        path=os.path.relpath(pre, RUNS), dim=dim, G=G, om=om, W=W, mw=mw, mu=mu, kn=kn,
        hertz=int(m.get("hertz", 0)),
        H_db=float(db["H"]), h_fl=h, n_flights=len(fl),
        rise=rb, fpk=fpk, landing=rm.landing_class(rb),
        db_L=float(abs(db["lag"])), db_D=float(abs(db["drift"])),
        gs_L=float(L_tot / nc_tot), gs_D=float(D_tot / nc_tot), E_fl=E,
    )


def score():
    with open(os.path.join(ROOT, "results/note72_predictions.json")) as f:
        pred = json.load(f)
    fit = pred["hertz_drop_fit"]
    c_sp = float(pred["c_sp_frozen"])

    # Score Part A (Hertz-Mindlin)
    a_runs = []
    by_pair_seed = {}
    for sp in pred["part_a_hertz"]:
        sub = "n72_hertz" if sp["dim"] == 2 else "n72_hertz_3d"
        for sd in sp["seeds"]:
            pre = os.path.join(RUNS, sub, f"{sp['name']}_s{sd}")
            r = measure_run(pre)
            A = r["G"] / (r["om"] ** 2)
            v_imp = float(lg53.v_imp_norm(r["G"]) * A * r["om"])
            keq, cH = hertz_kn_eq(r["dim"], r["kn"], v_imp, fit)
            pv = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], keq)
            pc = s71.predict_v9_plus_sp(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], keq, c_sp)
            rec = dict(
                **r, setting=sp["name"], seed=sd, role=sp["role"], pair=sp["pair"],
                v_imp=v_imp, c_hertz=cH, kn_eq=keq,
                phi_w_deg=float(math.degrees(pv["phi_w"])),
                pw_star_deg=float(math.degrees(pv["pw_star_fp"])),
                xr_fp=float(pv["xr_fp"]),
                pred_class="spread" if pv["xr_fp"] >= 1.0 else "sharp",
                dil_v9=float(pv["dil"]), f_v9=float(pv["f_eff"]),
                L_v9=float(pv["lag"]), D_v9=float(pv["drift"]),
                L_cand=float(pc["lag"]), D_cand=float(pc["drift"]),
                D_v8=float(pv["v8_drift"]),
            )
            a_runs.append(rec)
            if sp["pair"]:
                by_pair_seed.setdefault((sp["pair"], sd), {})[sp["role"]] = rec

    # H1: Hertz sharp drift & lag + muw scaling
    sh_runs = [r for r in a_runs if r["role"] == "sharp"]
    h1_D = log_stats([r["D_v9"] / r["gs_D"] for r in sh_runs])
    h1_D_db = log_stats([r["D_v9"] / r["db_D"] for r in sh_runs])
    h1_L = log_stats([r["L_v9"] / r["db_L"] for r in sh_runs])
    h1_D_v8 = log_stats([r["D_v8"] / r["gs_D"] for r in sh_runs])
    d2_30 = float(np.mean([r["gs_D"] for r in sh_runs if r["setting"] == "h2d_sh_mw30_G26"]))
    d2_80 = float(np.mean([r["gs_D"] for r in sh_runs if r["setting"] == "h2d_sh_mw80_G26"]))
    d3_30 = float(np.mean([r["gs_D"] for r in sh_runs if r["setting"] == "h3d_sh_mw30_G25"]))
    d3_80 = float(np.mean([r["gs_D"] for r in sh_runs if r["setting"] == "h3d_sh_mw80_G25"]))
    h1_pass = bool(h1_D["rms"] <= 1.45 and h1_L["rms"] <= 1.35 and (d2_80 / d2_30) >= 1.6 and (d3_80 / d3_30) >= 1.6)

    # H2: Hertz X* classification on clear landings
    clear_a = [r for r in a_runs if r["landing"] in ("sharp", "spread")]
    h2_ok = sum(1 for r in clear_a if r["pred_class"] == r["landing"])
    h2_acc = float(h2_ok / len(clear_a)) if clear_a else 0.0
    h2_pass = bool(len(clear_a) >= 16 and h2_acc >= 0.90)

    # H3 & H4: Hertz spread/sharp pairs
    h_pairs = []
    for (pk, sd), d in sorted(by_pair_seed.items()):
        if "sharp" not in d or "spread" not in d:
            continue
        sh, sp = d["sharp"], d["spread"]
        dil_obs = float((sp["h_fl"] - sh["h_fl"]) / sh["h_fl"])
        f_obs = float(sp["E_fl"] / sh["E_fl"]) if sh["E_fl"] > 0 else float("nan")
        h_pairs.append(dict(
            pair=pk, seed=sd, dim=sp["dim"], W=sp["W"], mw=sp["mw"], G=sp["G"],
            dil_obs=dil_obs, dil_v9=sp["dil_v9"],
            f_obs=f_obs, f_v9=sp["f_v9"], f_dil=float(math.exp(-v9.B_DIL * dil_obs)),
            sp_dbL=sp["db_L"], sp_gsD=sp["gs_D"],
            L_v9=sp["L_v9"], D_v9=sp["D_v9"], L_cand=sp["L_cand"], D_cand=sp["D_cand"],
        ))
    dil2_30 = float(np.mean([p["dil_obs"] for p in h_pairs if p["pair"] == "h2d_mw30"]))
    dil2_80 = float(np.mean([p["dil_obs"] for p in h_pairs if p["pair"] == "h2d_mw80"]))
    dil3_30 = float(np.mean([p["dil_obs"] for p in h_pairs if p["pair"] == "h3d_mw30"]))
    dil3_80 = float(np.mean([p["dil_obs"] for p in h_pairs if p["pair"] == "h3d_mw80"]))
    f2_30 = float(np.mean([p["f_obs"] for p in h_pairs if p["pair"] == "h2d_mw30"]))
    f2_80 = float(np.mean([p["f_obs"] for p in h_pairs if p["pair"] == "h2d_mw80"]))
    f3_30 = float(np.mean([p["f_obs"] for p in h_pairs if p["pair"] == "h3d_mw30"]))
    f3_80 = float(np.mean([p["f_obs"] for p in h_pairs if p["pair"] == "h3d_mw80"]))
    dil_rms = float(np.sqrt(np.mean([(p["dil_v9"] - p["dil_obs"]) ** 2 for p in h_pairs])))
    h3_pass = bool(
        dil2_80 > 0 and dil3_80 > 0
        and (dil2_30 / dil2_80) >= 1.8 and (dil3_30 / dil3_80) >= 1.8
        and f2_80 > f2_30 and f3_80 > f3_30
        and dil_rms <= 0.025
    )

    rho_dil_f = spearman([p["dil_obs"] for p in h_pairs], [p["f_obs"] for p in h_pairs])
    f_v9_stats = log_stats([p["f_v9"] / p["f_obs"] for p in h_pairs])
    f_075_stats = log_stats([0.75 / p["f_obs"] for p in h_pairs])
    f_dil_stats = log_stats([p["f_dil"] / p["f_obs"] for p in h_pairs])
    h4_pass = bool(rho_dil_f is not None and rho_dil_f <= -0.70 and f_v9_stats["rms"] < f_075_stats["rms"])

    # Score Part B (Linear soft-bed lag closure)
    b_runs = []
    for sp in pred["part_b_lag"]:
        sub = "n72_lag" if sp["dim"] == 2 else "n72_lag_3d"
        for sd in sp["seeds"]:
            pre = os.path.join(RUNS, sub, f"{sp['name']}_s{sd}")
            r = measure_run(pre)
            pv = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], r["kn"])
            pc = s71.predict_v9_plus_sp(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], r["kn"], c_sp)
            b_runs.append(dict(
                **r, setting=sp["name"], seed=sd, clamped=sp["clamped"],
                dil_v9=float(pv["dil"]), f_v9=float(pv["f_eff"]),
                L_v9=float(pv["lag"]), D_v9=float(pv["drift"]),
                dL_sp=float(pc["dL_sp"]), L_cand=float(pc["lag"]), D_cand=float(pc["drift"]),
                D_v8=float(pv["v8_drift"]),
            ))

    l1_v9 = log_stats([r["L_v9"] / r["db_L"] for r in b_runs])
    l1_cand = log_stats([r["L_cand"] / r["db_L"] for r in b_runs])
    boost_clamped = float(np.mean([r["db_L"] / r["L_v9"] for r in b_runs if r["clamped"]]))
    boost_unclamped = float(np.mean([r["db_L"] / r["L_v9"] for r in b_runs if not r["clamped"]]))
    l1_pass = bool(
        l1_cand["rms"] < l1_v9["rms"]
        and l1_cand["rms"] <= 1.30
        and 0.85 <= l1_cand["median"] <= 1.18
        and boost_clamped < boost_unclamped
    )

    l2_v9 = log_stats([r["D_v9"] / r["gs_D"] for r in b_runs])
    l2_v8 = log_stats([r["D_v8"] / r["gs_D"] for r in b_runs])
    l2_cand = log_stats([r["D_cand"] / r["gs_D"] for r in b_runs])
    l2_cand_db = log_stats([r["D_cand"] / r["db_D"] for r in b_runs])
    l2_pass = bool(
        l2_cand["rms"] < l2_v9["rms"]
        and l2_cand["rms"] < l2_v8["rms"]
        and l2_cand["rms"] <= 1.35
        and 0.80 <= l2_cand["median"] <= 1.25
    )

    # Also check Hertz spread runs with vs without dL_sp (diagnostic secondary check)
    hsp_L_v9 = log_stats([p["L_v9"] / p["sp_dbL"] for p in h_pairs])
    hsp_L_cand = log_stats([p["L_cand"] / p["sp_dbL"] for p in h_pairs])
    hsp_D_v9 = log_stats([p["D_v9"] / p["sp_gsD"] for p in h_pairs])
    hsp_D_cand = log_stats([p["D_cand"] / p["sp_gsD"] for p in h_pairs])

    scores = dict(
        H1=dict(pass_=h1_pass, D_v9_gs=h1_D, D_v9_db=h1_D_db, L_v9_db=h1_L, D_v8_gs=h1_D_v8,
                ratio_2d_mw80_mw30=float(d2_80 / d2_30), ratio_3d_mw80_mw30=float(d3_80 / d3_30)),
        H2=dict(pass_=h2_pass, n_clear=len(clear_a), n_ok=h2_ok, acc=h2_acc),
        H3=dict(pass_=h3_pass, dil2_30=dil2_30, dil2_80=dil2_80, ratio_dil2=float(dil2_30 / max(dil2_80, 1e-6)),
                dil3_30=dil3_30, dil3_80=dil3_80, ratio_dil3=float(dil3_30 / max(dil3_80, 1e-6)),
                f2_30=f2_30, f2_80=f2_80, f3_30=f3_30, f3_80=f3_80, dil_rms=dil_rms),
        H4=dict(pass_=h4_pass, spearman_dil_f=rho_dil_f, f_v9=f_v9_stats, f_075=f_075_stats, f_from_meas_dil=f_dil_stats),
        L1=dict(pass_=l1_pass, dbL_v9=l1_v9, dbL_cand=l1_cand, boost_clamped=boost_clamped, boost_unclamped=boost_unclamped),
        L2=dict(pass_=l2_pass, gsD_v9=l2_v9, gsD_v8=l2_v8, gsD_cand=l2_cand, dbD_cand=l2_cand_db),
        hertz_spread_lag_diag=dict(L_v9=hsp_L_v9, L_cand=hsp_L_cand, D_v9=hsp_D_v9, D_cand=hsp_D_cand),
        n_pass=int(sum([h1_pass, h2_pass, h3_pass, h4_pass, l1_pass, l2_pass])),
        n_total=6,
    )
    out = dict(scores=scores, part_a_runs=a_runs, part_a_pairs=h_pairs, part_b_runs=b_runs)
    out_path = os.path.join(ROOT, "results/hertz_v9_blind.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)

    print(f"=== Note 72 Strict Pre-Registered Score: {scores['n_pass']}/{scores['n_total']} PASS ===")
    print(f"  H1 ({'PASS' if h1_pass else 'FAIL'}): Hertz sharp D_v9 rms=x{h1_D['rms']:.3f} (med x{h1_D['median']:.2f}; v8 x{h1_D_v8['rms']:.3f}), L_v9 rms=x{h1_L['rms']:.3f} (med x{h1_L['median']:.2f}), D(0.80)/D(0.30) 2D={d2_80/d2_30:.2f} 3D={d3_80/d3_30:.2f}")
    print(f"  H2 ({'PASS' if h2_pass else 'FAIL'}): Hertz X* clear landings {h2_ok}/{len(clear_a)} ({100*h2_acc:.1f}%)")
    print(f"  H3 ({'PASS' if h3_pass else 'FAIL'}): Hertz dil clamping 2D {dil2_30:.4f}->{dil2_80:.4f} (x{dil2_30/max(dil2_80,1e-6):.2f}), 3D {dil3_30:.4f}->{dil3_80:.4f} (x{dil3_30/max(dil3_80,1e-6):.2f}), f 2D {f2_30:.2f}->{f2_80:.2f} 3D {f3_30:.2f}->{f3_80:.2f}, dil_rms={dil_rms:.4f}")
    print(f"  H4 ({'PASS' if h4_pass else 'FAIL'}): Hertz f(dil) Spearman={rho_dil_f:.3f}, f_v9 rms=x{f_v9_stats['rms']:.3f} vs f_075 x{f_075_stats['rms']:.3f} (from meas dil x{f_dil_stats['rms']:.3f})")
    print(f"  L1 ({'PASS' if l1_pass else 'FAIL'}): Linear soft-bed db_L rms v9=x{l1_v9['rms']:.3f} (med x{l1_v9['median']:.2f}) -> cand=x{l1_cand['rms']:.3f} (med x{l1_cand['median']:.2f}); L_obs/L_v9 clamped={boost_clamped:.2f} vs unclamped={boost_unclamped:.2f}")
    print(f"  L2 ({'PASS' if l2_pass else 'FAIL'}): Linear soft-bed gs_D rms v9=x{l2_v9['rms']:.3f}, v8=x{l2_v8['rms']:.3f} -> cand=x{l2_cand['rms']:.3f} (med x{l2_cand['median']:.2f})")
    print(f"  Diag Hertz spread lag/drift: L v9=x{hsp_L_v9['rms']:.3f}->cand=x{hsp_L_cand['rms']:.3f}, D v9=x{hsp_D_v9['rms']:.3f}->cand=x{hsp_D_cand['rms']:.3f}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--preregister", action="store_true")
    args = ap.parse_args()
    if args.preregister:
        preregister()
    else:
        score()
