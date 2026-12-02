#!/usr/bin/env python3
"""Note 73: Pre-registered blind 2D/3D test of:
  Part A (Hertz-Mindlin nonlinear contact, hertz=1, overburden stiffness k_ov):
    Tests frozen Law v9 using the analytical mid-bed overburden tangent stiffness
        k_ov = 0.75 * kn^(2/3) * H^(1/3)
    with zero refitting on 16 fresh convective 2D/3D runs (8 sharp + 8 spread,
    2 seeds each, zero overlap with Note 72 settings).
  Part B (Restitution coefficient sweep, hertz=0, e = ew in {0.50, 0.80, 0.95}):
    Tests whether frozen Law v9's e-invariance holds in 2D and 3D across realistic
    grain materials from plastic (e = 0.50) to glass/steel (e = 0.95) on 12 fresh runs.

Usage:
  python3 analysis/hertz_kov_and_restitution.py --preregister  (writes results/note73_predictions.json)
  python3 analysis/hertz_kov_and_restitution.py                (scores runs/n73_* -> results/hertz_kov_and_restitution.json)
"""
import argparse, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import giveback_slow as gs
import return_map as rm
import law_v9 as v9
import soft_lag_diag as s71
from drift_budget import budget as db_budget
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n70")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

C_SP_N71 = 67.0
SEEDS = (121, 122)


def k_overburden(kn_h, H):
    """Analytical mid-bed Hertzian tangent stiffness at overburden F_0 = H/2 (Reff = 1/4)."""
    return float(0.75 * (kn_h ** (2.0 / 3.0)) * (H ** (1.0 / 3.0)))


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


# Part A: 8 fresh Hertz-Mindlin settings (4 in 2D, 4 in 3D; 2 seeds each = 16 runs)
PART_A_SPECS = [
    dict(name="k2d_sh_mw35", dim=2, W=22, Ly=1, N=500, H_est=21.8, G=2.7, om=1.7, mw=0.35, kn=1.5e8, role="sharp", pair="k2d_mw35"),
    dict(name="k2d_sh_mw75", dim=2, W=22, Ly=1, N=500, H_est=21.8, G=2.7, om=1.7, mw=0.75, kn=1.5e8, role="sharp", pair="k2d_mw75"),
    dict(name="k2d_sp_mw35", dim=2, W=22, Ly=1, N=500, H_est=21.8, G=2.7, om=1.7, mw=0.35, kn=4.0e5, role="spread", pair="k2d_mw35"),
    dict(name="k2d_sp_mw75", dim=2, W=22, Ly=1, N=500, H_est=21.8, G=2.7, om=1.7, mw=0.75, kn=4.0e5, role="spread", pair="k2d_mw75"),
    dict(name="k3d_sh_mw40", dim=3, W=16, Ly=5, N=1500, H_est=18.2, G=2.6, om=1.7, mw=0.40, kn=8.0e7, role="sharp", pair="k3d_mw40"),
    dict(name="k3d_sh_mw80", dim=3, W=16, Ly=5, N=1500, H_est=18.2, G=2.6, om=1.7, mw=0.80, kn=8.0e7, role="sharp", pair="k3d_mw80"),
    dict(name="k3d_sp_mw40", dim=3, W=16, Ly=5, N=1500, H_est=18.2, G=2.6, om=1.7, mw=0.40, kn=3.5e5, role="spread", pair="k3d_mw40"),
    dict(name="k3d_sp_mw80", dim=3, W=16, Ly=5, N=1500, H_est=18.2, G=2.6, om=1.7, mw=0.80, kn=3.5e5, role="spread", pair="k3d_mw80"),
]

# Part B: 6 fresh restitution settings (e = ew in {0.50, 0.80, 0.95} in 2D and 3D; 2 seeds each = 12 runs)
PART_B_SPECS = [
    dict(name="e2d_e50", dim=2, W=20, Ly=1, N=500, H_est=23.8, G=2.6, om=2.0, mw=0.50, kn=5e5, e=0.50),
    dict(name="e2d_e80", dim=2, W=20, Ly=1, N=500, H_est=23.8, G=2.6, om=2.0, mw=0.50, kn=5e5, e=0.80),
    dict(name="e2d_e95", dim=2, W=20, Ly=1, N=500, H_est=23.8, G=2.6, om=2.0, mw=0.50, kn=5e5, e=0.95),
    dict(name="e3d_e50", dim=3, W=16, Ly=5, N=1500, H_est=18.2, G=2.6, om=2.0, mw=0.50, kn=5e5, e=0.50),
    dict(name="e3d_e80", dim=3, W=16, Ly=5, N=1500, H_est=18.2, G=2.6, om=2.0, mw=0.50, kn=5e5, e=0.80),
    dict(name="e3d_e95", dim=3, W=16, Ly=5, N=1500, H_est=18.2, G=2.6, om=2.0, mw=0.50, kn=5e5, e=0.95),
]


def preregister():
    part_a = []
    for sp in PART_A_SPECS:
        kov = k_overburden(sp["kn"], sp["H_est"])
        pv = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["mw"], 0.5, sp["H_est"], sp["W"], kov)
        pc = s71.predict_v9_plus_sp(sp["dim"], sp["G"], sp["om"], sp["mw"], 0.5, sp["H_est"], sp["W"], kov, C_SP_N71)
        part_a.append(dict(
            **sp, seeds=list(SEEDS), k_ov=kov,
            phi_w_deg=float(math.degrees(pv["phi_w"])),
            pw_star_deg=float(math.degrees(pv["pw_star_fp"])),
            xr_fp=float(pv["xr_fp"]),
            pred_class="spread" if pv["xr_fp"] >= 1.0 else "sharp",
            dil_v9=float(pv["dil"]), f_v9=float(pv["f_eff"]),
            L_v9=float(pv["lag"]), D_v9=float(pv["drift"]),
            L_cand=float(pc["lag"]), D_cand=float(pc["drift"]),
            D_v8=float(pv["v8_drift"]),
        ))
    part_b = []
    for sp in PART_B_SPECS:
        pv = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["mw"], 0.5, sp["H_est"], sp["W"], sp["kn"])
        part_b.append(dict(
            **sp, seeds=list(SEEDS),
            phi_w_deg=float(math.degrees(pv["phi_w"])),
            pw_star_deg=float(math.degrees(pv["pw_star_fp"])),
            L_v9=float(pv["lag"]), D_v9=float(pv["drift"]), D_v8=float(pv["v8_drift"]),
        ))
    pred = dict(
        note=73,
        description="Pre-registered blind 2D/3D test of Hertz-Mindlin contact via overburden tangent stiffness k_ov (Part A) and restitution coefficient sweep e = 0.50, 0.80, 0.95 (Part B).",
        c_sp_frozen=C_SP_N71,
        criteria=dict(
            K1="Hertz sharp (8 runs, 2D+3D): frozen Law v9 (with k_ov) achieves gs_D RMS <= 1.45, db_L RMS <= 1.30, and D(high muw)/D(low muw) >= 1.6 in both 2D and 3D.",
            K2="Hertz spread transition via k_ov: 100% of clear 2D landings (rise <= 6 sharp or >= 10 spread, at least 6/8 clear) classified correctly, AND all 8 spread Hertz runs (2D+3D) show dil_obs >= 0.015 and f_obs <= 0.85.",
            K3="Hertz spread muw-clamping (2D W=22 and 3D W=16): raising muw cuts measured dil by >= 1.4x AND raises f_obs in both 2D and 3D, with dil_J4 RMS <= 0.035.",
            K4="Hertz f(dil) & spread drift (8 pairs): Spearman(dil_obs, f_obs) <= -0.70, f_from_meas_dil beats constant f=0.75 on f RMS (and <= 1.45), AND frozen Law v9 (at k_ov) beats Law v8 on spread gs_D RMS.",
            R1="Restitution invariance e=0.50 vs 0.80 (8 runs, 2D+3D): frozen Law v9 achieves gs_D RMS <= 1.35, db_L RMS <= 1.25, and |ln(D(0.50)/D(0.80))| <= 0.25 in both 2D and 3D.",
            R2="Full restitution range e=0.50, 0.80, 0.95 (12 runs, 2D+3D): frozen Law v9 stays within gs_D RMS <= 1.45 and db_L RMS <= 1.30, with max/min mean drift across e <= 1.60 in both 2D and 3D.",
        ),
        part_a_hertz=part_a,
        part_b_restitution=part_b,
    )
    out_path = os.path.join(ROOT, "results/note73_predictions.json")
    with open(out_path, "w") as f:
        json.dump(pred, f, indent=1)
    print(f"Wrote pre-registration {out_path}")
    print("\nPart A (Hertz with k_ov, 8 settings x 2 seeds = 16 runs):")
    for r in part_a:
        print(f"  {r['name']:<14} {r['dim']}D kn={r['kn']:.1e} k_ov={r['k_ov']:7.0f} pw={r['phi_w_deg']:4.1f}/{r['pw_star_deg']:4.1f} ({r['pred_class']:<6}) dil={r['dil_v9']:.3f} f={r['f_v9']:.2f} L={r['L_v9']:.3f} Lc={r['L_cand']:.3f} D={r['D_v9']:.3f} Dc={r['D_cand']:.3f}")
    print("\nPart B (Restitution e=0.50/0.80/0.95, 6 settings x 2 seeds = 12 runs):")
    for r in part_b:
        print(f"  {r['name']:<10} {r['dim']}D e={r['e']:.2f} pw={r['phi_w_deg']:4.1f}/{r['pw_star_deg']:4.1f} L_v9={r['L_v9']:.3f} D_v9={r['D_v9']:.3f} D_v8={r['D_v8']:.3f}")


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
    e = float(m.get("e", 0.8))
    h = float(np.mean([f["h"] for f in fl])) if fl else float(db["H"])
    nc_tot = sum(f["n_cyc"] for f in fl) if fl else 1.0
    L_tot = -sum(f["lag"] for f in fl) if fl else float("nan")
    D_tot = -sum(f["drift"] for f in fl) if fl else float("nan")
    E = float((L_tot - D_tot) / L_tot) if (fl and L_tot > 0) else float("nan")
    rb, k0, kp, fpk = rise_clean(pre)
    return dict(
        path=os.path.relpath(pre, RUNS), dim=dim, G=G, om=om, W=W, mw=mw, mu=mu, kn=kn, e=e,
        hertz=int(m.get("hertz", 0)),
        H_db=float(db["H"]), h_fl=h, n_flights=len(fl),
        rise=rb, fpk=fpk, landing=rm.landing_class(rb),
        db_L=float(abs(db["lag"])), db_D=float(abs(db["drift"])),
        gs_L=float(L_tot / nc_tot), gs_D=float(D_tot / nc_tot), E_fl=E,
    )


def score():
    with open(os.path.join(ROOT, "results/note73_predictions.json")) as f:
        pred = json.load(f)
    c_sp = float(pred["c_sp_frozen"])

    # Score Part A (Hertz with k_ov)
    a_runs = []
    by_pair_seed = {}
    for sp in pred["part_a_hertz"]:
        sub = "n73_hertz" if sp["dim"] == 2 else "n73_hertz_3d"
        for sd in sp["seeds"]:
            pre = os.path.join(RUNS, sub, f"{sp['name']}_s{sd}")
            r = measure_run(pre)
            kov = k_overburden(r["kn"], r["H_db"])
            pv = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], kov)
            pc = s71.predict_v9_plus_sp(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], kov, c_sp)
            rec = dict(
                **r, setting=sp["name"], seed=sd, role=sp["role"], pair=sp["pair"], k_ov=kov,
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
            by_pair_seed.setdefault((sp["pair"], sd), {})[sp["role"]] = rec

    # K1: Hertz sharp
    sh_runs = [r for r in a_runs if r["role"] == "sharp"]
    k1_D = log_stats([r["D_v9"] / r["gs_D"] for r in sh_runs])
    k1_L = log_stats([r["L_v9"] / r["db_L"] for r in sh_runs])
    k1_D_v8 = log_stats([r["D_v8"] / r["gs_D"] for r in sh_runs])
    d2_lo = float(np.mean([r["gs_D"] for r in sh_runs if r["setting"] == "k2d_sh_mw35"]))
    d2_hi = float(np.mean([r["gs_D"] for r in sh_runs if r["setting"] == "k2d_sh_mw75"]))
    d3_lo = float(np.mean([r["gs_D"] for r in sh_runs if r["setting"] == "k3d_sh_mw40"]))
    d3_hi = float(np.mean([r["gs_D"] for r in sh_runs if r["setting"] == "k3d_sh_mw80"]))
    k1_pass = bool(k1_D["rms"] <= 1.45 and k1_L["rms"] <= 1.30 and (d2_hi / d2_lo) >= 1.6 and (d3_hi / d3_lo) >= 1.6)

    # Pairs for K2, K3, K4
    h_pairs = []
    for (pk, sd), d in sorted(by_pair_seed.items()):
        sh, sp = d["sharp"], d["spread"]
        dil_obs = float((sp["h_fl"] - sh["h_fl"]) / sh["h_fl"])
        f_obs = float(sp["E_fl"] / sh["E_fl"]) if sh["E_fl"] > 0 else float("nan")
        h_pairs.append(dict(
            pair=pk, seed=sd, dim=sp["dim"], W=sp["W"], mw=sp["mw"], G=sp["G"],
            sp_rise=sp["rise"], sp_landing=sp["landing"],
            dil_obs=dil_obs, dil_v9=sp["dil_v9"],
            f_obs=f_obs, f_v9=sp["f_v9"], f_dil=float(math.exp(-v9.B_DIL * dil_obs)),
            sp_dbL=sp["db_L"], sp_gsD=sp["gs_D"],
            L_v9=sp["L_v9"], D_v9=sp["D_v9"], L_cand=sp["L_cand"], D_cand=sp["D_cand"], D_v8=sp["D_v8"],
        ))

    # K2: 2D clear landing class + all 8 spread runs dil >= 0.015 & f <= 0.85
    a2d = [r for r in a_runs if r["dim"] == 2]
    clear_2d = [r for r in a2d if r["landing"] in ("sharp", "spread")]
    k2_ok2d = sum(1 for r in clear_2d if r["pred_class"] == r["landing"])
    k2_spread_ok = sum(1 for p in h_pairs if p["dil_obs"] >= 0.015 and p["f_obs"] <= 0.85)
    k2_pass = bool(len(clear_2d) >= 6 and k2_ok2d == len(clear_2d) and k2_spread_ok == len(h_pairs))

    # K3: Hertz muw-clamping 2D & 3D
    dil2_lo = float(np.mean([p["dil_obs"] for p in h_pairs if p["pair"] == "k2d_mw35"]))
    dil2_hi = float(np.mean([p["dil_obs"] for p in h_pairs if p["pair"] == "k2d_mw75"]))
    dil3_lo = float(np.mean([p["dil_obs"] for p in h_pairs if p["pair"] == "k3d_mw40"]))
    dil3_hi = float(np.mean([p["dil_obs"] for p in h_pairs if p["pair"] == "k3d_mw80"]))
    f2_lo = float(np.mean([p["f_obs"] for p in h_pairs if p["pair"] == "k2d_mw35"]))
    f2_hi = float(np.mean([p["f_obs"] for p in h_pairs if p["pair"] == "k2d_mw75"]))
    f3_lo = float(np.mean([p["f_obs"] for p in h_pairs if p["pair"] == "k3d_mw40"]))
    f3_hi = float(np.mean([p["f_obs"] for p in h_pairs if p["pair"] == "k3d_mw80"]))
    dil_rms = float(np.sqrt(np.mean([(p["dil_v9"] - p["dil_obs"]) ** 2 for p in h_pairs])))
    k3_pass = bool(
        dil2_hi > 0 and dil3_hi > 0
        and (dil2_lo / dil2_hi) >= 1.4 and (dil3_lo / dil3_hi) >= 1.4
        and f2_hi > f2_lo and f3_hi > f3_lo
        and dil_rms <= 0.035
    )

    # K4: Hertz f(dil) & spread drift
    rho_dil_f = spearman([p["dil_obs"] for p in h_pairs], [p["f_obs"] for p in h_pairs])
    f_md_stats = log_stats([p["f_dil"] / p["f_obs"] for p in h_pairs])
    f_v9_stats = log_stats([p["f_v9"] / p["f_obs"] for p in h_pairs])
    f_075_stats = log_stats([0.75 / p["f_obs"] for p in h_pairs])
    sp_D_v9 = log_stats([p["D_v9"] / p["sp_gsD"] for p in h_pairs])
    sp_D_cand = log_stats([p["D_cand"] / p["sp_gsD"] for p in h_pairs])
    sp_D_v8 = log_stats([p["D_v8"] / p["sp_gsD"] for p in h_pairs])
    sp_L_v9 = log_stats([p["L_v9"] / p["sp_dbL"] for p in h_pairs])
    sp_L_cand = log_stats([p["L_cand"] / p["sp_dbL"] for p in h_pairs])
    k4_pass = bool(
        rho_dil_f is not None and rho_dil_f <= -0.70
        and f_md_stats["rms"] < f_075_stats["rms"] and f_md_stats["rms"] <= 1.45
        and sp_D_v9["rms"] < sp_D_v8["rms"]
    )

    # Score Part B (Restitution sweep)
    b_runs = []
    for sp in pred["part_b_restitution"]:
        sub = "n73_rest" if sp["dim"] == 2 else "n73_rest_3d"
        for sd in sp["seeds"]:
            pre = os.path.join(RUNS, sub, f"{sp['name']}_s{sd}")
            r = measure_run(pre)
            pv = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], r["kn"])
            b_runs.append(dict(
                **r, setting=sp["name"], seed=sd,
                L_v9=float(pv["lag"]), D_v9=float(pv["drift"]), D_v8=float(pv["v8_drift"]),
            ))

    by_de = {}
    for r in b_runs:
        by_de.setdefault((r["dim"], round(r["e"], 2)), []).append(r)
    means_de = {f"{d}D_e{int(round(e*100))}": dict(
        gs_D=float(np.mean([x["gs_D"] for x in rs])),
        db_L=float(np.mean([x["db_L"] for x in rs])),
        E_fl=float(np.mean([x["E_fl"] for x in rs])),
        D_v9=float(np.mean([x["D_v9"] for x in rs])),
        L_v9=float(np.mean([x["L_v9"] for x in rs])),
    ) for (d, e), rs in sorted(by_de.items())}

    b_50_80 = [r for r in b_runs if round(r["e"], 2) in (0.50, 0.80)]
    r1_D = log_stats([r["D_v9"] / r["gs_D"] for r in b_50_80])
    r1_L = log_stats([r["L_v9"] / r["db_L"] for r in b_50_80])
    ln2 = abs(math.log(means_de["2D_e50"]["gs_D"] / means_de["2D_e80"]["gs_D"]))
    ln3 = abs(math.log(means_de["3D_e50"]["gs_D"] / means_de["3D_e80"]["gs_D"]))
    r1_pass = bool(r1_D["rms"] <= 1.35 and r1_L["rms"] <= 1.25 and ln2 <= 0.25 and ln3 <= 0.25)

    r2_D = log_stats([r["D_v9"] / r["gs_D"] for r in b_runs])
    r2_L = log_stats([r["L_v9"] / r["db_L"] for r in b_runs])
    d2_vals = [means_de[f"2D_e{k}"]["gs_D"] for k in (50, 80, 95)]
    d3_vals = [means_de[f"3D_e{k}"]["gs_D"] for k in (50, 80, 95)]
    mm2 = float(max(d2_vals) / min(d2_vals))
    mm3 = float(max(d3_vals) / min(d3_vals))
    r2_pass = bool(r2_D["rms"] <= 1.45 and r2_L["rms"] <= 1.30 and mm2 <= 1.60 and mm3 <= 1.60)

    scores = dict(
        K1=dict(pass_=k1_pass, D_v9=k1_D, L_v9=k1_L, D_v8=k1_D_v8,
                ratio_2d=float(d2_hi / d2_lo), ratio_3d=float(d3_hi / d3_lo)),
        K2=dict(pass_=k2_pass, clear_2d=len(clear_2d), ok_2d=k2_ok2d, spread_dil_f_ok=k2_spread_ok, n_spread=len(h_pairs)),
        K3=dict(pass_=k3_pass, dil2_lo=dil2_lo, dil2_hi=dil2_hi, ratio_dil2=float(dil2_lo / max(dil2_hi, 1e-6)),
                dil3_lo=dil3_lo, dil3_hi=dil3_hi, ratio_dil3=float(dil3_lo / max(dil3_hi, 1e-6)),
                f2_lo=f2_lo, f2_hi=f2_hi, f3_lo=f3_lo, f3_hi=f3_hi, dil_rms=dil_rms),
        K4=dict(pass_=k4_pass, spearman_dil_f=rho_dil_f, f_from_meas_dil=f_md_stats, f_v9=f_v9_stats, f_075=f_075_stats,
                sp_D_v9=sp_D_v9, sp_D_cand=sp_D_cand, sp_D_v8=sp_D_v8, sp_L_v9=sp_L_v9, sp_L_cand=sp_L_cand),
        R1=dict(pass_=r1_pass, D_v9=r1_D, L_v9=r1_L, abs_ln_2d=ln2, abs_ln_3d=ln3),
        R2=dict(pass_=r2_pass, D_v9=r2_D, L_v9=r2_L, max_min_2d=mm2, max_min_3d=mm3, by_dim_e=means_de),
        n_pass=int(sum([k1_pass, k2_pass, k3_pass, k4_pass, r1_pass, r2_pass])),
        n_total=6,
    )
    out = dict(scores=scores, part_a_runs=a_runs, part_a_pairs=h_pairs, part_b_runs=b_runs)
    out_path = os.path.join(ROOT, "results/hertz_kov_and_restitution.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)

    print(f"=== Note 73 Strict Pre-Registered Score: {scores['n_pass']}/{scores['n_total']} PASS ===")
    print(f"  K1 ({'PASS' if k1_pass else 'FAIL'}): Hertz sharp D_v9 rms=x{k1_D['rms']:.3f} (med x{k1_D['median']:.2f}; v8 x{k1_D_v8['rms']:.3f}), L_v9 rms=x{k1_L['rms']:.3f} (med x{k1_L['median']:.2f}), D(hi)/D(lo) 2D={d2_hi/d2_lo:.2f} 3D={d3_hi/d3_lo:.2f}")
    print(f"  K2 ({'PASS' if k2_pass else 'FAIL'}): Hertz 2D clear X* {k2_ok2d}/{len(clear_2d)}, spread dil>=0.015 & f<=0.85: {k2_spread_ok}/{len(h_pairs)}")
    print(f"  K3 ({'PASS' if k3_pass else 'FAIL'}): Hertz clamping 2D {dil2_lo:.4f}->{dil2_hi:.4f} (x{dil2_lo/max(dil2_hi,1e-6):.2f}), 3D {dil3_lo:.4f}->{dil3_hi:.4f} (x{dil3_lo/max(dil3_hi,1e-6):.2f}), f 2D {f2_lo:.2f}->{f2_hi:.2f} 3D {f3_lo:.2f}->{f3_hi:.2f}, dil_rms={dil_rms:.4f}")
    print(f"  K4 ({'PASS' if k4_pass else 'FAIL'}): Hertz f(dil) Spearman={rho_dil_f:.3f}, f_md rms=x{f_md_stats['rms']:.3f} vs f_075 x{f_075_stats['rms']:.3f}, sp_D cand=x{sp_D_cand['rms']:.3f} vs v9=x{sp_D_v9['rms']:.3f} vs v8=x{sp_D_v8['rms']:.3f}")
    print(f"  R1 ({'PASS' if r1_pass else 'FAIL'}): Restitution e=0.50/0.80 D_v9 rms=x{r1_D['rms']:.3f}, L_v9 rms=x{r1_L['rms']:.3f}, |ln(D50/D80)| 2D={ln2:.3f} 3D={ln3:.3f}")
    print(f"  R2 ({'PASS' if r2_pass else 'FAIL'}): Restitution e=0.50/0.80/0.95 D_v9 rms=x{r2_D['rms']:.3f}, L_v9 rms=x{r2_L['rms']:.3f}, max/min 2D={mm2:.2f} 3D={mm3:.2f}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--preregister", action="store_true")
    args = ap.parse_args()
    if args.preregister:
        preregister()
    else:
        score()
