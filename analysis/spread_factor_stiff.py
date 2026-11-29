#!/usr/bin/env python3
"""Note 52: Pre-registered blind test separating spread-landing give-back factors
f = 0.00, 0.50, 0.75, 1.00 in the stiff regime (kn >= 4.5e5), where soft-kn
flight-lag amplification is absent.

Scores results/note52_predictions.json against runs/spread52 and runs/spread52_3d,
reporting BOTH pre-registered primary per-cycle E_agg and cycle-averaged E_L,
plus model drift RMS (L_ode*(1 - f*E_n50)), bias-free pair-calibrated drift RMS,
and Period-2 high-flight give-back collapse.

Writes results/spread_factor_stiff.json.
"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cycle_giveback as cg
import giveback_overburden as g50
import lagrangian
from gamma_threshold import rise as gt_rise
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = g50.runs_root()


def classify_rise(rs):
    return "sharp" if rs <= 7.5 else ("spread" if rs >= 10.5 else "between")


def eval_one(pre, kn):
    m = load_meta(pre)
    rs, k0, kp, pk = gt_rise(pre)
    o = lagrangian.one(pre)
    c = cg.one(pre)
    Ec = [x for x in c["Ec"] if x is not None]
    ri = [c["rise"][i] for i, x in enumerate(c["Ec"]) if x is not None]
    med_r = float(np.median(ri))
    E_lo = float(np.mean([e for e, h in zip(Ec, ri) if h <= med_r]))
    E_hi = float(np.mean([e for e, h in zip(Ec, ri) if h > med_r]))
    w_hi = float(sum(h for h in ri if h > med_r) / max(sum(ri), 1e-9))
    cv_r = float(np.std(ri) / max(np.mean(ri), 1e-9))
    _, lc = cg.per_cycle(pre)
    lag_c = float(np.mean(np.abs(lc[:, 0])))
    drift_tr = float(np.abs(o["drift_tracked"]))
    drift_L = float(np.abs(o["drift_L"]))
    return dict(
        H=float(o["H"]), X=float(o["H"] * m["omega"] / math.sqrt(kn)),
        rise=int(rs), pk=float(pk), regime=classify_rise(rs),
        drift=drift_tr, drift_L=drift_L, lag_L=float(abs(o["lag_L"])), lag_c=lag_c,
        E_L=float(o["E_L"]), E_agg=float(c["E_agg"]),
        E_low=E_lo, E_high=E_hi, hi_lo_ratio=E_hi / max(E_lo, 1e-6),
        r_rise=float(c["r_rise"]) if c["r_rise"] is not None else float("nan"),
        cv_rise=cv_r, w_high=w_hi, skip=float(c["skip"]),
    )


def main():
    pred = json.load(open(os.path.join(ROOT, "results/note52_predictions.json")))
    fs = [0.00, 0.50, 0.75, 1.00]
    lr_model = {f: [] for f in fs}
    lr_pair = {f: [] for f in fs}
    lr_model_2d = {f: [] for f in fs}
    lr_model_3d = {f: [] for f in fs}
    lr_pair_2d = {f: [] for f in fs}
    lr_pair_3d = {f: [] for f in fs}

    pairs_out = []
    c1_lag_ok = 0
    c1_reg_ok = 0
    p1_in_band = 0
    p4_sp_ok = 0
    p4_sh_ok = 0

    for item in pred["pairs"]:
        res = dict(pair_id=item["pair_id"], dim=item["dim"], G=item["Gamma"], om=item["omega"])
        for tag, kn in [("sharp", item["kn_sharp"]), ("spread", item["kn_spread"])]:
            s_list = []
            for seed in item["seeds"]:
                pre = os.path.join(RUNS, item["dir"], f"{item['pair_id']}_{tag}_s{seed}")
                s = eval_one(pre, kn)
                s["seed"] = seed
                s_list.append(s)
            keys = ["H", "X", "rise", "pk", "drift", "drift_L", "lag_L", "lag_c",
                    "E_L", "E_agg", "E_low", "E_high", "hi_lo_ratio", "r_rise", "cv_rise", "w_high", "skip"]
            agg = {k: float(np.mean([s[k] for s in s_list])) for k in keys}
            agg["regime"] = classify_rise(agg["rise"])
            agg["seeds"] = s_list
            res[tag] = agg

        sh, sp = res["sharp"], res["spread"]
        H_m = 0.5 * (sh["H"] + sp["H"])
        L_ode = g50.lag_ode_49(item["dim"], item["Gamma"], item["omega"], item["muw"], item["mu"], H_m, use_n06=True)
        E50 = g50.E_n50(0.5 * H_m, H_m, L_ode, item["muw"], item["mu"])

        lag_ratio = sp["lag_c"] / max(sh["lag_c"], 1e-6)
        f_agg = sp["E_agg"] / max(sh["E_agg"], 1e-6)
        f_EL = sp["E_L"] / max(sh["E_L"], 1e-6)
        d_jump = sp["drift"] / max(sh["drift"], 1e-6)
        # Implied f from drift jump at fixed sharp E_agg:
        # d_jump = (1 - f_drift * E_agg_sh) / (1 - E_agg_sh) => f_drift = (1 - d_jump * (1 - E_agg_sh)) / E_agg_sh
        f_drift = (1.0 - d_jump * (1.0 - sh["E_agg"])) / max(sh["E_agg"], 1e-6)
        # Also implied f after dividing out any residual lag_c ratio:
        d_jump_norm = d_jump / max(lag_ratio, 1e-6)
        f_drift_lagcorr = (1.0 - d_jump_norm * (1.0 - sh["E_agg"])) / max(sh["E_agg"], 1e-6)

        d_mod = {}
        d_pair = {}
        for f in fs:
            dm = L_ode * (1.0 - f * E50)
            dp = sh["drift"] * (1.0 - f * sh["E_agg"]) / max(1.0 - sh["E_agg"], 1e-6)
            d_mod[f"f{int(round(f*100)):03d}"] = dm
            d_pair[f"f{int(round(f*100)):03d}"] = dp
            lm = math.log(dm / sp["drift"])
            lp = math.log(dp / sp["drift"])
            lr_model[f].append(lm)
            lr_pair[f].append(lp)
            if item["dim"] == 2:
                lr_model_2d[f].append(lm); lr_pair_2d[f].append(lp)
            else:
                lr_model_3d[f].append(lm); lr_pair_3d[f].append(lp)

        if 0.85 <= lag_ratio <= 1.20:
            c1_lag_ok += 1
        if sh["regime"] == "sharp" and sp["regime"] == "spread":
            c1_reg_ok += 1
        if sp["E_agg"] >= 0.10 and 0.25 <= f_agg <= 0.80:
            p1_in_band += 1
        if sp["hi_lo_ratio"] <= 0.25 and sp["r_rise"] <= -0.40:
            p4_sp_ok += 1
        if sh["hi_lo_ratio"] >= 0.40:
            p4_sh_ok += 1

        res["metrics"] = dict(
            H_mean=H_m, L_ode=L_ode, E_n50=E50,
            lag_c_ratio=lag_ratio, f_agg=f_agg, f_EL=f_EL,
            drift_jump=d_jump, f_drift=f_drift, f_drift_lagcorr=f_drift_lagcorr,
            drift_model=d_mod, drift_pair=d_pair,
        )
        pairs_out.append(res)

    def rms_map(d):
        return {f"f{int(round(f*100)):03d}": math.exp(math.sqrt(np.mean(np.square(v)))) for f, v in d.items()}

    mod_rms = rms_map(lr_model)
    pair_rms = rms_map(lr_pair)
    mod_rms_2d = rms_map(lr_model_2d)
    mod_rms_3d = rms_map(lr_model_3d)
    pair_rms_2d = rms_map(lr_pair_2d)
    pair_rms_3d = rms_map(lr_pair_3d)

    f_aggs = [p["metrics"]["f_agg"] for p in pairs_out]
    f_aggs_2d = [p["metrics"]["f_agg"] for p in pairs_out if p["dim"] == 2]
    f_aggs_3d = [p["metrics"]["f_agg"] for p in pairs_out if p["dim"] == 3]
    f_drifts = [p["metrics"]["f_drift"] for p in pairs_out]
    mean_f_agg = float(np.mean(f_aggs))

    best_mod = min(mod_rms, key=mod_rms.get)
    best_pair = min(pair_rms, key=pair_rms.get)

    criteria = dict(
        C1_no_lag_confounding=bool(c1_lag_ok >= 5 and c1_reg_ok == 6),
        C1_details=dict(lag_in_band=c1_lag_ok, regime_ok=c1_reg_ok, total=6),
        P1_per_cycle_f_agg=bool(p1_in_band >= 5 and 0.35 <= mean_f_agg <= 0.65),
        P1_details=dict(pairs_in_band=p1_in_band, mean_f_agg=mean_f_agg,
                        mean_f_agg_2d=float(np.mean(f_aggs_2d)), mean_f_agg_3d=float(np.mean(f_aggs_3d))),
        P2_model_drift_rms=bool(best_mod == "f050"),
        P2_winner=best_mod,
        P3_pair_calibrated_drift_rms=bool(best_pair == "f050"),
        P3_winner=best_pair,
        P4_p2_high_flight_collapse=bool(p4_sp_ok >= 5 and p4_sh_ok >= 5),
        P4_details=dict(spread_ok=p4_sp_ok, sharp_ok=p4_sh_ok, total=6),
    )

    print("=" * 108)
    print("NOTE 52: BLIND STIFF-kn PAIRS (separating f = 0.00, 0.50, 0.75, 1.00)")
    print("=" * 108)
    for p in pairs_out:
        sh, sp, mt = p["sharp"], p["spread"], p["metrics"]
        print(f"{p['pair_id']} ({p['dim']}D, G={p['G']}, w={p['om']}, H={mt['H_mean']:.1f}, L_ode={mt['L_ode']:.3f}, E50={mt['E_n50']:.2f}):")
        print(f"  sharp  (X={sh['X']:.3f}, r={sh['rise']:4.1f} {sh['regime']:6s}): drift={sh['drift']:.3f} lag_c={sh['lag_c']:.3f} | E_L={sh['E_L']:.3f} E_agg={sh['E_agg']:.3f} | E_hi/lo={sh['hi_lo_ratio']:.2f} r={sh['r_rise']:+.2f}")
        print(f"  spread (X={sp['X']:.3f}, r={sp['rise']:4.1f} {sp['regime']:6s}): drift={sp['drift']:.3f} lag_c={sp['lag_c']:.3f} | E_L={sp['E_L']:.3f} E_agg={sp['E_agg']:.3f} | E_hi/lo={sp['hi_lo_ratio']:.2f} r={sp['r_rise']:+.2f}")
        dm, dp = mt["drift_model"], mt["drift_pair"]
        print(f"  lag_c ratio={mt['lag_c_ratio']:.2f} | f_agg={mt['f_agg']:.2f} (f_EL={mt['f_EL']:.2f}) | jump={mt['drift_jump']:.2f} (f_drift={mt['f_drift']:+.2f}, lagcorr={mt['f_drift_lagcorr']:+.2f})")
        print(f"  d_model(0/.5/.75/1)={dm['f000']:.3f}/{dm['f050']:.3f}/{dm['f075']:.3f}/{dm['f100']:.3f} | d_pair(0/.5/.75/1)={dp['f000']:.3f}/{dp['f050']:.3f}/{dp['f075']:.3f}/{dp['f100']:.3f} | meas={sp['drift']:.3f}")

    print("\n" + "=" * 108)
    print("SUMMARY SCORES")
    print("=" * 108)
    print("f_agg (E_agg spread/sharp): mean =", round(mean_f_agg, 3),
          "| 2D =", round(float(np.mean(f_aggs_2d)), 3),
          "| 3D =", round(float(np.mean(f_aggs_3d)), 3))
    print("f_drift (implied from drift jump): mean =", round(float(np.mean(f_drifts)), 3),
          "| values =", [round(x, 2) for x in f_drifts])
    print("Model drift RMS  (all 6):", {k: round(v, 3) for k, v in mod_rms.items()},
          "| 2D:", {k: round(v, 3) for k, v in mod_rms_2d.items()},
          "| 3D:", {k: round(v, 3) for k, v in mod_rms_3d.items()})
    print("Pair  drift RMS  (all 6):", {k: round(v, 3) for k, v in pair_rms.items()},
          "| 2D:", {k: round(v, 3) for k, v in pair_rms_2d.items()},
          "| 3D:", {k: round(v, 3) for k, v in pair_rms_3d.items()})
    print("Criteria:", json.dumps(criteria, indent=2))

    out = dict(
        pairs=pairs_out,
        model_drift_rms=dict(all6=mod_rms, d2=mod_rms_2d, d3=mod_rms_3d),
        pair_drift_rms=dict(all6=pair_rms, d2=pair_rms_2d, d3=pair_rms_3d),
        criteria=criteria,
    )
    json.dump(out, open(os.path.join(ROOT, "results/spread_factor_stiff.json"), "w"), indent=2)
    print("Wrote results/spread_factor_stiff.json")


if __name__ == "__main__":
    main()
