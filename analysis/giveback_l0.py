#!/usr/bin/env python3
"""Note 48: derive the local landing give-back law (replacing Note 34's fitted l0 = 13.5)
from two causally separable, zero-parameter mechanisms:

    E(z) = E_cage(z) * E_hold(z)

  1. In-flight steric cage survival (zero fitted parameters):
         E_cage(z) = 1 / (1 + (z / H) * lag_ode / (d / 2))
     Obtained by marginalizing Poisson equator-saddle survival exp(-s / (d/2)) over the
     exponential grain-slip distribution (CV ~ 1) with mean s_bar(z) = (z/H) * lag_ode.

  2. At-landing Rankine-Janssen frictional wall-layer hold (zero fitted parameters):
         E_hold(z) = (1 - exp(-z / z_J)) / (z / z_J),
         z_J = lam / (K_a(phi) * min(muw, mu_s)),
     where lam = 2 d (wall shear-layer width), K_a = (1 - sin phi)/(1 + sin phi),
     tan phi = mu_s = min(mu, mu_s_max), and mu_s_max = 0.35 (textbook quasi-static
     internal friction plateau of dry frictional disks/spheres, MiDi 2004 / da Cruz 2005).
     Because K_a(phi) * tan(phi) is stationary near its global maximum 1/(3*sqrt(3)) = 0.192
     across phi in [17 deg, 35 deg], z_J = 11.35 d for all mu, muw >= 0.35 in both 2D and 3D.

Scores:
  1. Pre-registered blind DEM test (runs/gb48 in 2D, runs/gb48_3d in 3D) against
     results/note48_predictions.json (P1-P4).
  2. All 158 interior (and 232 valid) height bands in results/giveback_profile.json (2D & 3D).
  3. Full zero-parameter Law v8 (Notes 46 + 47 + 48 replacing ALL FIVE fitted constants)
     on all 139 corpus runs (results/law_v7_check.json) and blind6 (results/blind6_check.json).
  4. Varying-mu and varying-muw runs (runs/rw46, runs/q36), documenting the low-mu boundary.

usage: python3 analysis/giveback_l0.py   (writes results/giveback_l0.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta
from drift_budget import budget
from lagrangian import one as lagr_one
import depth_and_xstar as dx

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def runs_root():
    r = os.path.join(ROOT, "runs")
    if os.path.isdir(os.path.join(r, "gb48")):
        return r
    alt = os.path.join(os.path.dirname(ROOT), "granular-convection", "runs")
    return alt if os.path.isdir(alt) else r


RUNS = runs_root()


def javg(z, zJ):
    """Column-averaged Janssen survival (1/z) * int_0^z exp(-(z-z')/zJ) dz'."""
    u = z / max(zJ, 1e-6)
    return 1.0 if u < 1e-6 else (1.0 - math.exp(-u)) / u


def zJ_rankine(muw, mu=0.5, mu_s_max=0.35, lam=2.0):
    """Zero-parameter Rankine-Janssen screening length z_J [d] of the wall shear layer."""
    mu_s = min(float(mu), float(mu_s_max))
    me = min(float(muw), mu_s)
    if me <= 1e-6:
        return 1e9
    sinp = mu_s / math.sqrt(1.0 + mu_s * mu_s)
    Ka = (1.0 - sinp) / (1.0 + sinp)
    return lam / (Ka * me)


def E_note48(z, H, G, om, muw, mu=0.5, mu_s_max=0.35):
    """Zero-parameter two-mechanism local give-back share E(z)."""
    lo = dx.lag_ode(G, om, muw, H, mu)
    ec = 1.0 / (1.0 + (z / H) * lo / 0.5)
    eh = javg(z, zJ_rankine(muw, mu, mu_s_max))
    return float(ec * eh), float(ec), float(eh), float(lo)


def E_note34(z, G, om):
    """Note 34 fitted 1-parameter local give-back law: 1 / (1 + z * A*omega / 13.5)."""
    return float(1.0 / (1.0 + z * (G / om) / 13.5))


def gm_stats(x):
    a = np.maximum(np.abs(np.asarray(x, float)), 1e-6)
    l = np.log(a)
    return dict(median=float(np.exp(np.median(l))), rms=float(np.exp(np.sqrt(np.mean(l ** 2)))), n=int(len(l)))


def score_blind():
    preds = json.load(open(os.path.join(ROOT, "results/note48_predictions.json")))
    out_runs = []
    by_name = {}
    for entry in preds["runs"]:
        nm = entry["name"]
        sub = "gb48" if entry["dim"] == 2 else "gb48_3d"
        seed_rows = []
        for sd in entry["seeds"]:
            pre = os.path.join(RUNS, sub, f"{nm}_s{sd}")
            if not os.path.exists(pre + ".phase"):
                continue
            b = budget(pre)
            o = lagr_one(pre) if os.path.exists(pre + ".pstrobe") else {}
            H = float(b["H"])
            EL = float(o.get("E_L", b["E"]))
            EE = float(b["E"])
            lagL = float(-o.get("lag_L", b["lag"]))
            dr = float(o.get("drift_tracked", b["drift"]))
            seed_rows.append(dict(seed=sd, H=H, lag_L=lagL, E_L=EL, E_E=EE, drift=dr))
        if not seed_rows:
            continue
        H_m = float(np.mean([s["H"] for s in seed_rows]))
        EL_m = float(np.mean([s["E_L"] for s in seed_rows]))
        EE_m = float(np.mean([s["E_E"] for s in seed_rows]))
        lag_m = float(np.mean([s["lag_L"] for s in seed_rows]))
        dr_m = float(np.mean([s["drift"] for s in seed_rows]))
        # Evaluate Note 48 & Note 34 at measured H_m as well as pre-registered H_est
        e48_H, ec_H, eh_H, lo_H = E_note48(0.5 * H_m, H_m, entry["Gamma"], entry["omega"], entry["muw"], entry["mu"])
        e34_H = E_note34(0.5 * H_m, entry["Gamma"], entry["omega"])
        row = dict(
            name=nm, group=entry["group"], dim=entry["dim"], n_seeds=len(seed_rows),
            Gamma=entry["Gamma"], omega=entry["omega"], Aom=entry["Aom"], muw=entry["muw"],
            H_est=entry["H_est"], H_meas=H_m,
            lag_ode=entry["lag_ode"], lag_meas=lag_m,
            E_pred_n48=entry["E_note48"], E_pred_n34=entry["E_note34"],
            E_n48_at_H=e48_H, E_n34_at_H=e34_H,
            E_L=EL_m, E_E=EE_m, drift=dr_m,
            drift_pred_n48=entry["drift_note48"], drift_pred_n34=entry["drift_note34"],
            seeds=seed_rows,
        )
        out_runs.append(row)
        by_name[nm] = row

    rmse_n48 = float(np.sqrt(np.mean([(r["E_pred_n48"] - r["E_L"]) ** 2 for r in out_runs])))
    rmse_n34 = float(np.sqrt(np.mean([(r["E_pred_n34"] - r["E_L"]) ** 2 for r in out_runs])))
    rmse_n48_H = float(np.sqrt(np.mean([(r["E_n48_at_H"] - r["E_L"]) ** 2 for r in out_runs])))
    rmse_n34_H = float(np.sqrt(np.mean([(r["E_n34_at_H"] - r["E_L"]) ** 2 for r in out_runs])))

    dA = by_name["gb_mid_mw035"]["E_L"] - by_name["gb_mid_mw100"]["E_L"]
    dB = by_name["gb_sh_mw035"]["E_L"] - by_name["gb_sh_mw090"]["E_L"]
    dC = by_name["gb3_mw035"]["E_L"] - by_name["gb3_mw100"]["E_L"]
    hi_E = by_name["gb_hiom_H43"]["E_L"]

    P1 = bool(dA >= 0.08)
    P2 = bool((dB >= 0.08) and (by_name["gb_sh_mw090"]["E_L"] < 0.36))
    P3 = bool(dC >= 0.07)
    P4 = bool((hi_E < 0.459) and (rmse_n48 < rmse_n34))

    return dict(
        runs=out_runs,
        contrasts=dict(
            pairA_2d_dE=dA, pairA_pred_n48=by_name["gb_mid_mw035"]["E_pred_n48"] - by_name["gb_mid_mw100"]["E_pred_n48"],
            pairB_2d_dE=dB, pairB_pred_n48=by_name["gb_sh_mw035"]["E_pred_n48"] - by_name["gb_sh_mw090"]["E_pred_n48"],
            pairC_3d_dE=dC, pairC_pred_n48=by_name["gb3_mw035"]["E_pred_n48"] - by_name["gb3_mw100"]["E_pred_n48"],
            hiom_E_L=hi_E, hiom_pred_n48=by_name["gb_hiom_H43"]["E_pred_n48"], hiom_pred_n34=by_name["gb_hiom_H43"]["E_pred_n34"],
        ),
        rmse=dict(
            E_note48_prereg=rmse_n48, E_note34_prereg=rmse_n34,
            E_note48_at_H=rmse_n48_H, E_note34_at_H=rmse_n34_H,
            drift_note48=gm_stats([r["drift_pred_n48"] / r["drift"] for r in out_runs]),
            drift_note34=gm_stats([r["drift_pred_n34"] / r["drift"] for r in out_runs]),
        ),
        criteria=dict(
            P1_2d_mid_muw_drop=P1,
            P2_2d_shallow_muw_drop=P2,
            P3_3d_muw_drop=P3,
            P4_high_omega_and_rmse=P4,
            passed=int(P1) + int(P2) + int(P3) + int(P4),
            total=4,
        ),
    )


def score_bands():
    gbp = json.load(open(os.path.join(ROOT, "results/giveback_profile.json")))
    out = {}
    for key, z_lo, z_hi in [("interior_158", 0.10, 0.85), ("all_valid_232", 0.0, 1.0)]:
        e48_2, e48_3, e34_2, e34_3 = [], [], [], []
        for r in gbp:
            for b in r["bands"]:
                if z_lo * r["H"] <= b["z"] <= z_hi * r["H"] and b["lag"] < -0.05 and 0 <= b["E"] <= 1.2:
                    ep48, _, _, _ = E_note48(b["z"], r["H"], r["G"], r["om"], r["muw"], 0.5)
                    ep34 = E_note34(b["z"], r["G"], r["om"])
                    (e48_2 if r["dim"] == 2 else e48_3).append(ep48 - b["E"])
                    (e34_2 if r["dim"] == 2 else e34_3).append(ep34 - b["E"])
        out[key] = dict(
            n_total=len(e48_2) + len(e48_3), n_2d=len(e48_2), n_3d=len(e48_3),
            note48_rms=float(np.sqrt(np.mean(np.square(e48_2 + e48_3)))),
            note48_2d=float(np.sqrt(np.mean(np.square(e48_2)))),
            note48_3d=float(np.sqrt(np.mean(np.square(e48_3)))),
            note34_rms=float(np.sqrt(np.mean(np.square(e34_2 + e34_3)))),
            note34_2d=float(np.sqrt(np.mean(np.square(e34_2)))),
            note34_3d=float(np.sqrt(np.mean(np.square(e34_3)))),
        )
    return out


def score_corpus_full():
    lv = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))

    def eval_variant(mode):
        ea, e2, e3, eb05, eb15, eb6 = [], [], [], [], [], []
        for r in lv:
            G, om, mw, H, kn, dim = r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"]
            if mode == "law_v8":
                pred = abs(r["v8"])
            else:
                L = dx.lag_ode(G, om, mw, H, 0.5)
                if mode == "n46_47_plus_n34":
                    E = float(np.mean([E_note34(z, G, om) for z in np.linspace(0.2 * H, 0.8 * H, 40)]))
                elif mode == "full_0param_mid":
                    E, _, _, _ = E_note48(0.5 * H, H, G, om, mw, 0.5)
                elif mode == "full_0param_avg":
                    E = float(np.mean([E_note48(z, H, G, om, mw, 0.5)[0] for z in np.linspace(0.2 * H, 0.8 * H, 40)]))
                X = H * om / math.sqrt(kn)
                Xs = dx.xstar_law(G, dim)
                w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
                fsp = (1.0 - w) + 0.75 * w
                pred = L * (1.0 - fsp * E)
            rat = pred / abs(r["drift"])
            ea.append(rat)
            (e2 if dim == 2 else e3).append(rat)
            if abs(r["drift"]) >= 0.05:
                eb05.append(rat)
            if abs(r["drift"]) >= 0.15:
                eb15.append(rat)

        for r in b6:
            G, om, mw, H, kn, dim = r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"], r["dim"]
            if mode == "law_v8":
                pred = abs(r["v8_at_H"])
            else:
                L = dx.lag_ode(G, om, mw, H, 0.5)
                if mode == "n46_47_plus_n34":
                    E = float(np.mean([E_note34(z, G, om) for z in np.linspace(0.2 * H, 0.8 * H, 40)]))
                elif mode == "full_0param_mid":
                    E, _, _, _ = E_note48(0.5 * H, H, G, om, mw, 0.5)
                elif mode == "full_0param_avg":
                    E = float(np.mean([E_note48(z, H, G, om, mw, 0.5)[0] for z in np.linspace(0.2 * H, 0.8 * H, 40)]))
                X = H * om / math.sqrt(kn)
                Xs = dx.xstar_law(G, dim)
                w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
                fsp = (1.0 - w) + 0.75 * w
                pred = L * (1.0 - fsp * E)
            eb6.append(pred / abs(r["drift"]))

        return dict(
            all139=gm_stats(ea), d2=gm_stats(e2), d3=gm_stats(e3),
            big05=gm_stats(eb05), big15=gm_stats(eb15), blind6=gm_stats(eb6),
        )

    return {m: eval_variant(m) for m in ["law_v8", "n46_47_plus_n34", "full_0param_mid", "full_0param_avg"]}


def score_mu_boundary():
    rows = []
    # runs/rw46 (2D muw x mu grid)
    by_nm = {}
    for p in sorted(glob.glob(os.path.join(RUNS, "rw46/*.meta"))):
        pre = p[:-5]
        key = os.path.basename(pre).rsplit("_s", 1)[0]
        m = load_meta(pre)
        b = budget(pre)
        o = lagr_one(pre) if os.path.exists(pre + ".pstrobe") else {}
        by_nm.setdefault(key, []).append((m["Gamma"], m["omega"], m["muw"], m["mu"], b["H"], o.get("E_L", b["E"])))
    for k, vs in sorted(by_nm.items()):
        G, om, mw, mu = vs[0][:4]
        H = float(np.mean([v[4] for v in vs]))
        Em = float(np.mean([v[5] for v in vs]))
        e48, _, _, _ = E_note48(0.5 * H, H, G, om, mw, mu)
        e34 = E_note34(0.5 * H, G, om)
        rows.append(dict(src="rw46", name=k, muw=mw, mu=mu, H=H, E_meas=Em, E_note48=e48, E_note34=e34))
    # runs/q36 (mu sweep)
    for tag in ["mu01", "mu02", "mu03", "e095", "mu08"]:
        ps = sorted(glob.glob(os.path.join(RUNS, f"q36/{tag}_s*.meta")))
        if not ps:
            continue
        Es, Hs = [], []
        mu = 0.5
        for p in ps:
            pre = p[:-5]
            m = load_meta(pre)
            b = budget(pre)
            Es.append(b["E"]); Hs.append(b["H"]); mu = float(m["mu"])
        H = float(np.mean(Hs)); Em = float(np.mean(Es))
        e48, _, _, _ = E_note48(0.5 * H, H, 3.0, 2.0, 0.5, mu)
        e34 = E_note34(0.5 * H, 3.0, 2.0)
        rows.append(dict(src="q36", name=tag, muw=0.5, mu=mu, H=H, E_meas=Em, E_note48=e48, E_note34=e34))
    return rows


def main():
    blind = score_blind()
    bands = score_bands()
    corpus = score_corpus_full()
    mu_b = score_mu_boundary()

    print("=" * 94)
    print("1. PRE-REGISTERED BLIND DEM TEST (runs/gb48 + runs/gb48_3d vs results/note48_predictions.json)")
    print("=" * 94)
    for r in blind["runs"]:
        print(f"  {r['name']:14s} {r['dim']}D (n={r['n_seeds']}) H={r['H_meas']:4.1f} mw={r['muw']:.2f} Aom={r['Aom']:.2f} "
              f"| lag={r['lag_meas']:.3f} (ode={r['lag_ode']:.3f}) | E_L={r['E_L']:.3f} | N48={r['E_pred_n48']:.3f} N34={r['E_pred_n34']:.3f}")
    c = blind["contrasts"]
    rm = blind["rmse"]
    cr = blind["criteria"]
    print(f"\n  Contrasts (Note 34 predicts 0.000 on all 3 pairs):")
    print(f"    Pair A (2D mid, Aom=2.00):   dE_meas = {c['pairA_2d_dE']:+.3f}  (Note 48: {c['pairA_pred_n48']:+.3f})  -> P1: {'PASS' if cr['P1_2d_mid_muw_drop'] else 'FAIL'}")
    print(f"    Pair B (2D shal, Aom=2.73):  dE_meas = {c['pairB_2d_dE']:+.3f}  (Note 48: {c['pairB_pred_n48']:+.3f})  -> P2: {'PASS' if cr['P2_2d_shallow_muw_drop'] else 'FAIL'}")
    print(f"    Pair C (3D mid, Aom=2.00):   dE_meas = {c['pairC_3d_dE']:+.3f}  (Note 48: {c['pairC_pred_n48']:+.3f})  -> P3: {'PASS' if cr['P3_3d_muw_drop'] else 'FAIL'}")
    print(f"    High-om deep (Aom=0.63):     E_L     = {c['hiom_E_L']:.3f}  (Note 48: {c['hiom_pred_n48']:.3f}, Note 34: {c['hiom_pred_n34']:.3f})")
    print(f"    Overall RMSE (7 settings):   Note 48 = {rm['E_note48_prereg']:.4f} vs Note 34 = {rm['E_note34_prereg']:.4f}  -> P4: {'PASS' if cr['P4_high_omega_and_rmse'] else 'FAIL'}")
    print(f"    Drift score (7 settings):    Note 48 = ×{rm['drift_note48']['median']:.2f}/×{rm['drift_note48']['rms']:.2f} vs Note 34 = ×{rm['drift_note34']['median']:.2f}/×{rm['drift_note34']['rms']:.2f}")
    print(f"  CRITERIA PASSED: {cr['passed']} / {cr['total']}")

    print("\n" + "=" * 94)
    print("2. HEIGHT-RESOLVED GIVE-BACK BANDS (results/giveback_profile.json)")
    print("=" * 94)
    for k, v in bands.items():
        print(f"  {k:15s} (n={v['n_total']:3d}, 2D={v['n_2d']}, 3D={v['n_3d']}): "
              f"Note 48 rms={v['note48_rms']:.4f} ({v['note48_2d']:.3f}/{v['note48_3d']:.3f}) vs "
              f"Note 34 rms={v['note34_rms']:.4f} ({v['note34_2d']:.3f}/{v['note34_3d']:.3f})")

    print("\n" + "=" * 94)
    print("3. FULL ZERO-PARAMETER LAW v8 (ALL 5 FITTED CONSTANTS REPLACED)")
    print("=" * 94)
    for m, v in corpus.items():
        print(f"  {m:18s} | all139=×{v['all139']['median']:.2f}/×{v['all139']['rms']:.2f} "
              f"(2D:×{v['d2']['rms']:.2f} 3D:×{v['d3']['rms']:.2f}) "
              f"| >=.05:×{v['big05']['rms']:.2f} >=.15:×{v['big15']['rms']:.2f} "
              f"| blind6=×{v['blind6']['median']:.2f}/×{v['blind6']['rms']:.2f}")

    print("\n" + "=" * 94)
    print("4. VARYING mu / muw BOUNDARY (runs/rw46 & runs/q36)")
    print("=" * 94)
    for r in mu_b:
        print(f"  {r['src']:4s}/{r['name']:15s} mw={r['muw']:.2f} mu={r['mu']:.2f} | E_meas={r['E_meas']:.2f} | N48={r['E_note48']:.2f} N34={r['E_note34']:.2f}")

    out = dict(
        zJ_plateau_d=zJ_rankine(0.5, 0.5, 0.35, 2.0),
        blind=blind,
        bands=bands,
        corpus=corpus,
        mu_boundary=mu_b,
    )
    out_path = os.path.join(ROOT, "results/giveback_l0.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
