#!/usr/bin/env python3
"""Note 71: Phase-resolved diagnosis of the soft-bed lag boost in spread landings
and derivation of a 1-parameter physical candidate closure to be pre-registered
and tested blind in Note 72.

Background:
  In Note 70, frozen Law v9 beat Law v8 and Note 53 on every relative out-of-sample
  metric, but underpredicted spread-bed drift by median x0.57 (spread lag by x0.67).
  Meanwhile, on the 39 spread runs in the 139-run historical corpus (results/law_v7_check.json),
  Law v9 predicted spread lag with median x1.037 and RMS x1.195.

This script reproduces:
  1. Consistent measurement check on Note 70 Part 1 (giveback_slow.flights vs
     lagrangian.one vs drift_budget.budget), separating single-flight peak-min bias
     from real physical lag excess.
  2. Phase-resolved Eulerian decomposition (pre-takeoff decompression, plate-up,
     in-flight rise/fall, landing give-back) across Note 70 sharp/spread pairs, showing
     the excess lag lives in the on-plate pre-takeoff decompression window ('pre').
  3. Direct contrast between the 39 stiff-kn (500k-1M) spread runs in law_v7_check.json
     and the 61 convective soft-kn (8k-106k) spread runs in Notes 64, 65, 67, 70.
  4. Calibration of the 1-parameter physical candidate closure strictly on Notes 64+65
     (34 convective runs) and retrospective cross-check on Note 67 (15 runs),
     Note 70 (12 runs), the 139-run corpus, and blind6 (9 runs):
         dL_sp = C_SP * w_spread * f_clamp(H, muw, mu) * dH_el * dil_J4 * sqrt(j_qs(Gamma))
     where dH_el = H * v_imp / c_D is the 1D Saint-Venant elastic impact compression stroke.

Usage:
  python3 analysis/soft_lag_diag.py   (writes results/soft_lag_diag.json)
"""
import glob, json, math, os, re, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import law_v9 as v9
import giveback_overburden as g50
import depth_gamma_and_3dkappa as d49
import low_gamma_elastic_slip as lg53
import giveback_slow as gs
import lagrangian as lg
from drift_budget import budget as db_budget
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n70")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

# Candidate frozen coefficient from calibration on n64 + n65 only (34 convective runs)
C_SP_CANDIDATE = 67.0


def log_stats(ratios):
    arr = np.asarray(ratios, float)
    arr = arr[np.isfinite(arr) & (arr > 0)]
    l = np.log(arr)
    return dict(
        n=int(len(arr)),
        median=float(np.exp(np.median(l))),
        rms=float(np.exp(np.sqrt(np.mean(l * l)))),
    )


def gs_summary(path):
    _, fls = gs.flights(path)
    if not fls:
        return float("nan"), float("nan")
    nc = sum(f["n_cyc"] for f in fls)
    return float(-sum(f["lag"] for f in fls) / nc), float(-sum(f["drift"] for f in fls) / nc)


def delta_L_sp_basis(dim, G, om, mw, mu, H, W, kn, pv=None):
    """Dimensionless-coefficient physical basis for spread-bed decompression lag:
        basis = w_spread * f_clamp(H, muw, mu) * dH_el * dil_J4 * sqrt(j_qs(Gamma))
    with dH_el = H * v_imp / c_D = 0.5 * (v_imp / omega) * phi_w.
    Satisfies all three physical boundary conditions:
      - vanishes for sharp landings (w_spread -> 0, dH_el -> 0),
      - vanishes at frictionless walls (muw -> 0 => f_clamp -> 0),
      - vanishes in narrow high-friction clamped boxes (L_D*muw/W >> 1 => dil_J4 -> 0),
      - vanishes at high Gamma with no quiet on-plate dwell (j_qs -> 0).
    """
    if pv is None:
        pv = v9.predict_v9(dim, G, om, mw, mu, H, W, kn)
    c_rat = 0.629 if int(dim) == 2 else 0.629 / math.sqrt(69.0 / 40.0)
    c_w = c_rat * math.sqrt(kn)
    dH_el = H * pv["v_imp"] / c_w
    f_cl = lg53.f_clamp_n50(H, mw, mu)
    j0 = max(0.0, d49.jqs(G))
    return float(pv["w_spread"] * f_cl * dH_el * pv["dil"] * math.sqrt(j0))


def predict_v9_plus_sp(dim, G, om, mw, mu, H, W, kn, c_sp=C_SP_CANDIDATE):
    pv = v9.predict_v9(dim, G, om, mw, mu, H, W, kn)
    dL_sp = c_sp * delta_L_sp_basis(dim, G, om, mw, mu, H, W, kn, pv)
    L_new = pv["lag"] + dL_sp
    E_sh_new = g50.E_n50(0.5 * H, H, L_new, mw, mu)
    D_new = L_new * (1.0 - pv["f_eff"] * E_sh_new)
    return dict(pv=pv, dL_sp=float(dL_sp), lag=float(L_new), E_sharp=float(E_sh_new), drift=float(D_new))


def _b6_W(g):
    m = re.search(r"W=(\d+)", g)
    if m:
        return float(m.group(1))
    m = re.search(r"R=(\d+)", g)
    return 2.0 * float(m.group(1)) if m else 20.0


def main():
    # 1. Measurement & phase-resolved decomposition on Note 70 Part 1
    with open(os.path.join(ROOT, "results/law_v9_blind.json")) as f:
        n70_j = json.load(f)

    n70_diag = []
    phase_totals = {k: [] for k in ("pre", "pUp", "aPos", "aNeg", "lag_E_tot")}
    print("=== 1. Note 70 Part 1: Measurement comparison & Eulerian phase split ===")
    for p in n70_j["part1_pairs"]:
        sp_pre = os.path.join(RUNS, p["spread"])
        sh_pre = os.path.join(RUNS, p["sharp"])
        msp = load_meta(sp_pre)
        gs_Lsp, gs_Dsp = gs_summary(sp_pre)
        gs_Lsh, gs_Dsh = gs_summary(sh_pre)
        lg_Lsp = abs(lg.one(sp_pre)["lag_L"])
        lg_Lsh = abs(lg.one(sh_pre)["lag_L"])
        db_Lsp = abs(db_budget(sp_pre)["lag"])
        db_Lsh = abs(db_budget(sh_pre)["lag"])
        eu_sp = lg53.measure_eulerian(sp_pre)
        eu_sh = lg53.measure_eulerian(sh_pre)
        diff_eu = {}
        for k in phase_totals:
            dval = eu_sp[k] - eu_sh[k]
            diff_eu[k] = float(dval)
            phase_totals[k].append(dval)
        pv = v9.predict_v9(p["dim"], p["G"], msp["omega"], p["muw"], 0.5, p["H"], p["W"], msp["kn"])
        n70_diag.append(dict(
            spread=p["spread"], dim=p["dim"], G=p["G"], W=p["W"], muw=p["muw"],
            H=p["H"], kn=msp["kn"],
            gs_Lsh=gs_Lsh, lg_Lsh=lg_Lsh, db_Lsh=db_Lsh,
            gs_Lsp=gs_Lsp, lg_Lsp=lg_Lsp, db_Lsp=db_Lsp,
            gs_Dsp=gs_Dsp, L_v9=pv["lag"], D_v9=pv["drift"],
            eulerian_dL_split=diff_eu,
        ))

    mean_split = {k: float(np.mean(v)) for k, v in phase_totals.items()}
    print("  Mean Eulerian lag change (spread - sharp, positive = larger downward wall lag):")
    for k, v in mean_split.items():
        print(f"    {k:<5}: {v:+.4f} d")
    print("  Note 70 spread lag ratios (L_v9 / L_obs):")
    print(f"    vs gs.flights   : med=x{log_stats([x['L_v9']/x['gs_Lsp'] for x in n70_diag])['median']:.3f}")
    print(f"    vs lagrangian   : med=x{log_stats([x['L_v9']/x['lg_Lsp'] for x in n70_diag])['median']:.3f}")
    print(f"    vs drift_budget : med=x{log_stats([x['L_v9']/x['db_Lsp'] for x in n70_diag])['median']:.3f}")

    # 2. Collect convective spread runs from n64, n65, n67, n70 (consistent db_budget lag)
    suites = {"n64": [], "n65": [], "n67": [], "n70": []}
    for d in ("n64", "n64_3d", "n65", "n65_3d", "n67", "n67_3d", "n70", "n70_3d"):
        src = d.split("_")[0]
        for sp in sorted(glob.glob(os.path.join(RUNS, d, "*_spread_s*.meta"))):
            sp_pre = sp[:-5]
            sh_pre = sp_pre.replace("_spread_", "_sharp_")
            if not (os.path.exists(sh_pre + ".meta") and os.path.exists(sp_pre + ".phase")):
                continue
            msp = load_meta(sp_pre)
            db_sp = db_budget(sp_pre)
            db_sh = db_budget(sh_pre)
            if abs(db_sp["lag"]) < 0.08 or abs(db_sh["lag"]) < 0.08:
                continue
            dim = int(msp.get("dim", 2))
            H = float(db_sh["H"])
            pv = v9.predict_v9(dim, msp["Gamma"], msp["omega"], msp["muw"], msp.get("mu", 0.5), H, msp["W"], msp["kn"])
            basis = delta_L_sp_basis(dim, msp["Gamma"], msp["omega"], msp["muw"], msp.get("mu", 0.5), H, msp["W"], msp["kn"], pv)
            suites[src].append(dict(
                tag=os.path.basename(sp_pre), dim=dim, G=msp["Gamma"], om=msp["omega"],
                mw=msp["muw"], mu=msp.get("mu", 0.5), H=H, W=msp["W"], kn=msp["kn"],
                L_sh=abs(db_sh["lag"]), L_obs=abs(db_sp["lag"]), D_obs=abs(db_sp["drift"]),
                L_v9=pv["lag"], D_v9=pv["drift"], basis=basis,
            ))

    # 3. Load 139-run corpus and blind6
    with open(os.path.join(ROOT, "results/law_v7_check.json")) as f:
        v7_raw = json.load(f)
    with open(os.path.join(ROOT, "results/blind6_check.json")) as f:
        b6_raw = json.load(f)

    v7_rows = []
    for r in v7_raw:
        pv = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], 0.5, r["H"], r["W"], r["kn"])
        basis = delta_L_sp_basis(r["dim"], r["G"], r["om"], r["mw"], 0.5, r["H"], r["W"], r["kn"], pv)
        v7_rows.append(dict(
            tag=r["name"], dim=r["dim"], G=r["G"], om=r["om"], mw=r["mw"], mu=0.5,
            H=r["H"], W=r["W"], kn=r["kn"], L_obs=abs(r["lag"]), D_obs=abs(r["drift"]),
            L_v9=pv["lag"], D_v9=pv["drift"], w_sp=pv["w_spread"], basis=basis,
        ))
    b6_rows = []
    for r in b6_raw:
        W = _b6_W(r["geometry"])
        pv = v9.predict_v9(r["dim"], r["Gamma"], r["omega"], r["muw"], 0.5, r["H"], W, r["kn"])
        basis = delta_L_sp_basis(r["dim"], r["Gamma"], r["omega"], r["muw"], 0.5, r["H"], W, r["kn"], pv)
        b6_rows.append(dict(
            tag=r["name"], dim=r["dim"], G=r["Gamma"], om=r["omega"], mw=r["muw"], mu=0.5,
            H=r["H"], W=W, kn=r["kn"], L_obs=abs(r.get("lag", r["drift"])), D_obs=abs(r["drift"]),
            L_v9=pv["lag"], D_v9=pv["drift"], w_sp=pv["w_spread"], basis=basis,
        ))

    # Calibrate 1-parameter C_SP strictly on n64 + n65 (34 convective runs)
    train = suites["n64"] + suites["n65"]
    best = (1e9, 0.0)
    for c in np.linspace(0.0, 150.0, 1501):
        rats = [(r["L_v9"] + c * r["basis"]) / r["L_obs"] for r in train]
        rms = log_stats(rats)["rms"]
        if rms < best[0]:
            best = (rms, float(c))
    c_opt = best[1]

    def score_dataset(rows, c_val, mode="L"):
        rats = []
        for r in rows:
            pred = predict_v9_plus_sp(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H"], r["W"], r["kn"], c_val)
            if mode == "L":
                rats.append(pred["lag"] / r["L_obs"])
            else:
                rats.append(pred["drift"] / r["D_obs"])
        return log_stats(rats)

    # Also score Note 70 Part 1 gs_D_obs directly
    n70_gs_rows = [dict(
        tag=x["spread"], dim=x["dim"], G=x["G"], om=load_meta(os.path.join(RUNS, x["spread"]))["omega"],
        mw=x["muw"], mu=0.5, H=x["H"], W=x["W"], kn=x["kn"],
        L_obs=x["db_Lsp"], D_obs=x["gs_Dsp"],
    ) for x in n70_diag]

    v7_sp = [r for r in v7_rows if r["w_sp"] >= 0.5]
    summary = dict(
        c_opt_n64_n65=round(c_opt, 2),
        c_frozen_candidate=C_SP_CANDIDATE,
        datasets=dict(
            train_n64_n65_L=dict(v9=score_dataset(train, 0.0, "L"), cand=score_dataset(train, C_SP_CANDIDATE, "L")),
            n67_L=dict(v9=score_dataset(suites["n67"], 0.0, "L"), cand=score_dataset(suites["n67"], C_SP_CANDIDATE, "L")),
            n70_dbL=dict(v9=score_dataset(suites["n70"], 0.0, "L"), cand=score_dataset(suites["n70"], C_SP_CANDIDATE, "L")),
            n70_gsD=dict(v9=score_dataset(n70_gs_rows, 0.0, "D"), cand=score_dataset(n70_gs_rows, C_SP_CANDIDATE, "D")),
            v7_spread39_L=dict(v9=score_dataset(v7_sp, 0.0, "L"), cand=score_dataset(v7_sp, C_SP_CANDIDATE, "L")),
            v7_all139_D=dict(v9=score_dataset(v7_rows, 0.0, "D"), cand=score_dataset(v7_rows, C_SP_CANDIDATE, "D")),
            blind6_D=dict(v9=score_dataset(b6_rows, 0.0, "D"), cand=score_dataset(b6_rows, C_SP_CANDIDATE, "D")),
        ),
    )

    print(f"\n=== 2. Candidate 1-parameter closure (fitted on n64+n65: C_opt={c_opt:.1f}, frozen C={C_SP_CANDIDATE:.1f}) ===")
    print(f"{'Dataset':<18} {'n':>3} | {'Law v9 rms (med)':>18} | {'v9 + dL_sp rms (med)':>22}")
    for k, v in summary["datasets"].items():
        b, p = v["v9"], v["cand"]
        print(f"{k:<18} {b['n']:>3} | x{b['rms']:.3f} (x{b['median']:.2f})      | x{p['rms']:.3f} (x{p['median']:.2f})")

    # 3D H-scan non-monotonic check (n64_3d H=14, 22, 32 at fixed G=2.6, phi_w=45 deg)
    h_scan = []
    for r in suites["n64"]:
        if r["tag"].startswith(("n64_3d_H14_", "n64_3d_H22_", "n64_3d_H32_")):
            pred = predict_v9_plus_sp(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H"], r["W"], r["kn"], C_SP_CANDIDATE)
            h_scan.append(dict(
                tag=r["tag"], H=r["H"], kn=r["kn"],
                L_sh=r["L_sh"], L_obs=r["L_obs"], L_v9=r["L_v9"], L_cand=pred["lag"],
            ))

    out = dict(
        note70_measurement_and_eulerian=dict(
            mean_eulerian_dL_split=mean_split,
            pairs=n70_diag,
        ),
        corpus_vs_soft_contrast=dict(
            v7_spread39_kn_range=[min(r["kn"] for r in v7_sp), max(r["kn"] for r in v7_sp)],
            v7_spread39_L=summary["datasets"]["v7_spread39_L"]["v9"],
            soft_suites_kn_range=[
                min(r["kn"] for s in suites.values() for r in s),
                max(r["kn"] for s in suites.values() for r in s),
            ],
            soft_suites_L=log_stats([r["L_v9"] / r["L_obs"] for s in suites.values() for r in s]),
        ),
        candidate_closure=summary,
        h_scan_3d=h_scan,
    )
    out_path = os.path.join(ROOT, "results/soft_lag_diag.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
