#!/usr/bin/env python3
"""Note 64: blind test of the energy-balance dilation law dil = 0.0627 v^2/(g H) -> settings-only
f = exp(-1.2816 v^2/(g H)) across 2D and 3D, side-wall width (W) clamping, and the give-back-drop mechanism.

Frozen laws (committed in results/note64_predictions.json before any run started, zero new fitting):
  f_dil = exp(-20.44 * dil)
  M_v   : dil_v = 0.0627 * v^2 / H       -> f_v = exp(-20.44 * dil_v)
  M_I   : dil_I = 49.1 * v^2 / H^3       -> f_I = exp(-20.44 * dil_I)
  M_62  : dil_62 = max(0, 0.1296 - 0.1764 ln A - 0.2408 ln Gamma + 0.1907 ln gap) -> f_62 = exp(-20.44 * dil_62)
  const : f = 0.75

usage: python3 analysis/dil_energy_blind.py   (writes results/dil_energy_blind.json)
"""
import glob, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import giveback_slow as gs
import return_map as rm
import lagrangian
import low_gamma_elastic_slip as lg53
from lib import load_meta
from skips import cycle_ids
from giveback_flight import segments
from gamma_threshold import rise as gt_rise

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n64")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

B_DIL = 20.44
C_V = 0.0627
C_I = 49.1
DIL_COEF = (0.1296, -0.1764, -0.2408, 0.1907)


def dil_62_fn(A, G, gap):
    c0, c1, c2, c3 = DIL_COEF
    return max(0.0, c0 + c1 * math.log(A) + c2 * math.log(G) + c3 * math.log(max(gap, 1e-6)))


def measure_run(r):
    m, fl = gs.flights(r)
    F = lagrangian.frames(r, m)
    ids = cycle_ids(r, m)
    W = float(m["W"])
    dim = int(m.get("dim", 2))
    G = float(m["Gamma"])
    om = float(m["omega"])
    A = G / (om * om)
    h = float(np.mean([f["h"] for f in fl]))
    L_tot = -sum(f["lag"] for f in fl)
    D_tot = -sum(f["drift"] for f in fl)
    G_tot = L_tot - D_tot
    nc_tot = sum(f["n_cyc"] for f in fl)
    E = G_tot / L_tot if L_tot > 0 else float("nan")
    rs = int(gt_rise(r)[0])

    # Band-resolved E for V6 (lower 0.1-0.3 H vs upper 0.7-0.9 H)
    bot = np.percentile(F[..., 1], 5, axis=2)
    rest = float(np.median(bot.min(1)))
    bL = np.zeros(2)
    bD = np.zeros(2)
    for s in segments(ids):
        P = np.concatenate([F[c, :48] for c in s] + [F[s[-1], 48:]])
        b = np.percentile(P[..., 1], 5, axis=1) - rest
        st = rm.stretches(b)
        for (_, ep), (a, e), (a2, _) in zip(st[:-2], st[1:-1], st[2:]):
            i0, i1 = int(round(0.5 * (ep + a))), int(round(0.5 * (e + a2)))
            if i1 <= i0 + 2:
                continue
            x0, y0 = P[i0, :, 0], P[i0, :, 1]
            h0 = 2.0 * y0.mean()
            dy = P[i0:i1 + 1, :, 1] - y0
            for bi, (lo, hi) in enumerate(((0.1, 0.3), (0.7, 0.9))):
                hs = (y0 > lo * h0) & (y0 < hi * h0)
                wm = hs & ((x0 < 1.0) | (W - x0 < 1.0))
                if wm.sum() < 2 or hs.sum() < 5:
                    continue
                D = dy[:, wm].mean(1) - dy[:, hs].mean(1)
                bL[bi] += -gs.largest_drop(D)
                bD[bi] += -float(D[-1])
    E_low = float((bL[0] - bD[0]) / bL[0]) if bL[0] > 0 else float("nan")
    E_up = float((bL[1] - bD[1]) / bL[1]) if bL[1] > 0 else float("nan")

    v_imp = float(lg53.v_imp_norm(G) * A * om)
    gap = float(rm.ideal_gap_max(G, A))
    xr = float(h * om / math.sqrt(m["kn"]) / rm.xstar47(G, dim))
    return dict(
        name=os.path.relpath(r, RUNS), dim=dim, G=G, om=om, A=A, W=W, kn=float(m["kn"]),
        mu=float(m.get("mu", 0.5)), muw=float(m.get("muw", 0.5)),
        h=h, v=v_imp, gap=gap, xr=xr, rise=rs, landing=rm.landing_class(rs),
        n_flights=len(fl), E=float(E), E_low=E_low, E_up=E_up,
        L_cy=float(L_tot / nc_tot), G_cy=float(G_tot / nc_tot), D_cy=float(D_tot / nc_tot),
    )


def rms(vals):
    return float(np.sqrt(np.mean(np.square(vals)))) if vals else None


def rms_log_f(pairs, key):
    return rms([math.log((p[key] if isinstance(key, str) else key) / p["f_obs"]) for p in pairs])


def geo_mean(vals):
    return float(math.exp(np.mean(np.log(vals))))


def main():
    preds = json.load(open(os.path.join(ROOT, "results/note64_predictions.json")))
    arm_by_set = {s["set"]: s["arm"] for s in preds["runs"]["settings"]}

    run_paths = sorted(p[:-8] for d in ("n64", "n64_3d") for p in glob.glob(os.path.join(RUNS, d, "*.pstrobe")))
    R = {}
    for r in run_paths:
        d = measure_run(r)
        R[d["name"]] = d
        print("%-34s %dD G%.1f W%2.0f H%4.1f X/X* %.2f rise %2d %-7s E %.3f" % (
            d["name"], d["dim"], d["G"], d["W"], d["h"], d["xr"], d["rise"], d["landing"], d["E"]), flush=True)

    P = []
    for k, sp in sorted(R.items()):
        if "_spread_" not in k:
            continue
        sh = R.get(k.replace("_spread_", "_sharp_"))
        if not sh:
            continue
        setting = k.rsplit("_spread_", 1)[0]
        arm = arm_by_set.get(setting, "?")
        valid = (
            sh["landing"] in ("sharp", "between")
            and sp["landing"] in ("spread", "between")
            and sh["E"] > 0 and sp["E"] > 0
        )
        H = sh["h"]
        dil = sp["h"] / H - 1.0
        dh = sp["h"] - H
        dil_v = C_V * (sp["v"] ** 2) / H
        dil_I = C_I * (sp["v"] ** 2) / (H ** 3)
        dil_62 = dil_62_fn(sp["A"], sp["G"], sp["gap"])
        f_obs = sp["E"] / sh["E"] if valid else None
        f_dil = math.exp(-B_DIL * dil)
        f_v = math.exp(-B_DIL * dil_v)
        f_I = math.exp(-B_DIL * dil_I)
        f_62 = math.exp(-B_DIL * dil_62)
        f_low = sp["E_low"] / sh["E_low"] if (sh["E_low"] > 0.02 and sp["E_low"] > 0.02) else None
        f_up = sp["E_up"] / sh["E_up"] if (sh["E_up"] > 0.02 and sp["E_up"] > 0.02) else None
        # Secondary drift predictions using coherent note 53 model
        psp = lg53.predict_n53(sp["dim"], sp["G"], sp["om"], sp["muw"], sp["mu"], H, sp["kn"])
        P.append(dict(
            spread=k, sharp=sh["name"], setting=setting, arm=arm, dim=sp["dim"],
            G=sp["G"], om=sp["om"], W=sp["W"], H=H, v=sp["v"], valid=bool(valid),
            dil=dil, dh=dh, dil_v=dil_v, dil_I=dil_I, dil_62=dil_62,
            f_obs=f_obs, f_dil=f_dil, f_v=f_v, f_I=f_I, f_62=f_62,
            L_cy_r=sp["L_cy"] / sh["L_cy"], G_cy_r=sp["G_cy"] / sh["G_cy"],
            D_cy_sh=sh["D_cy"], D_cy_sp=sp["D_cy"],
            f_low=f_low, f_up=f_up,
            f_up_over_low=(f_up / f_low) if (f_up is not None and f_low is not None and f_low > 0) else None,
            drift_n53_075=psp["L53"] * (1.0 - 0.75 * psp["E53"]),
            drift_n53_fv=psp["L53"] * (1.0 - f_v * psp["E53"]),
            drift_n53_fdil=psp["L53"] * (1.0 - f_dil * psp["E53"]),
        ))

    V_all = [p for p in P if p["valid"]]
    V_ab = [p for p in V_all if p["arm"] in ("A", "B")]
    V_a = [p for p in V_all if p["arm"] == "A"]
    V_b = [p for p in V_all if p["arm"] == "B"]

    S = dict(n_pairs=len(P), n_valid=len(V_all), n_valid_AB=len(V_ab), n_valid_A=len(V_a), n_valid_B=len(V_b))

    # V1: dil_v vs competitors on Arms A + B
    rms_v = rms([p["dil"] - p["dil_v"] for p in V_ab])
    rms_I = rms([p["dil"] - p["dil_I"] for p in V_ab])
    rms_62 = rms([p["dil"] - p["dil_62"] for p in V_ab])
    rho_v = float(rm.spearman([p["dil_v"] for p in V_ab], [p["dil"] for p in V_ab])) if len(V_ab) > 2 else None
    S["V1"] = dict(
        rms_v=rms_v, rms_I=rms_I, rms_62=rms_62, rho_v=rho_v,
        rms_v_2d=rms([p["dil"] - p["dil_v"] for p in V_a]),
        rms_v_3d=rms([p["dil"] - p["dil_v"] for p in V_b]),
        pass_=bool(rms_v is not None and rms_v < rms_I and rms_v < rms_62 and rms_v <= 0.010 and rho_v >= 0.70),
    )

    # V2: settings-only f_v vs 0.75, f_62, f_I on Arms A + B
    rf_v = rms_log_f(V_ab, "f_v")
    rf_075 = rms_log_f(V_ab, 0.75)
    rf_62 = rms_log_f(V_ab, "f_62")
    rf_I = rms_log_f(V_ab, "f_I")
    S["V2"] = dict(
        rms_fv=rf_v, rms_075=rf_075, rms_f62=rf_62, rms_fI=rf_I,
        rms_fv_2d=rms_log_f(V_a, "f_v"), rms_075_2d=rms_log_f(V_a, 0.75),
        rms_fv_3d=rms_log_f(V_b, "f_v"), rms_075_3d=rms_log_f(V_b, 0.75),
        pass_=bool(rf_v is not None and rf_v < rf_075 and rf_v < rf_62 and rf_v < rf_I and rf_v <= 0.22),
    )

    # V3: 3D depth ratio dil(H14) / dil(H32) on Arm B
    d14 = [p["dil"] for p in V_b if p["setting"] == "n64_3d/n64_3d_H14" and p["dil"] > 0]
    d22 = [p["dil"] for p in V_b if p["setting"] == "n64_3d/n64_3d_H22" and p["dil"] > 0]
    d32 = [p["dil"] for p in V_b if p["setting"] == "n64_3d/n64_3d_H32" and p["dil"] > 0]
    r3d = (geo_mean(d14) / geo_mean(d32)) if (d14 and d32) else None
    S["V3"] = dict(
        dil_H14_geo=geo_mean(d14) if d14 else None,
        dil_H22_geo=geo_mean(d22) if d22 else None,
        dil_H32_geo=geo_mean(d32) if d32 else None,
        ratio_H14_H32=r3d,
        pass_=bool(r3d is not None and 1.4 <= r3d <= 4.5),
    )

    # V4: Side-wall width clamping (Arm C + n64_3d_H32)
    d2_w28 = [p["dil"] for p in V_all if p["setting"] == "n64/n64_2d_W28_H28" and p["dil"] > 0]
    d2_w10 = [p["dil"] for p in V_all if p["setting"] == "n64/n64_2d_W10_H28" and p["dil"] > 0]
    d3_w18 = [p["dil"] for p in V_all if p["setting"] == "n64_3d/n64_3d_H32" and p["dil"] > 0]
    d3_w10 = [p["dil"] for p in V_all if p["setting"] == "n64_3d/n64_3d_W10_H32" and p["dil"] > 0]
    r_w2 = (geo_mean(d2_w28) / geo_mean(d2_w10)) if (d2_w28 and d2_w10) else None
    r_w3 = (geo_mean(d3_w18) / geo_mean(d3_w10)) if (d3_w18 and d3_w10) else None
    S["V4"] = dict(
        dil_2d_W28=geo_mean(d2_w28) if d2_w28 else None,
        dil_2d_W10=geo_mean(d2_w10) if d2_w10 else None,
        ratio_2d_wide_narrow=r_w2,
        dil_3d_W18=geo_mean(d3_w18) if d3_w18 else None,
        dil_3d_W10=geo_mean(d3_w10) if d3_w10 else None,
        ratio_3d_wide_narrow=r_w3,
        pass_=bool(r_w2 is not None and r_w3 is not None and r_w2 >= 1.35 and r_w3 >= 1.35),
    )

    # V5: Third blind replication of f(dil) across ALL valid pairs
    rf_dil = rms_log_f(V_all, "f_dil")
    rho_dil_f = float(rm.spearman([p["dil"] for p in V_all], [math.log(p["f_obs"]) for p in V_all])) if len(V_all) > 2 else None
    S["V5"] = dict(
        rms_fdil=rf_dil, rms_075_all=rms_log_f(V_all, 0.75), rho_dil_logf=rho_dil_f,
        pass_=bool(rf_dil is not None and rf_dil <= 0.18 and rho_dil_f is not None and rho_dil_f <= -0.70),
    )

    # V6: Blind verification of give-back-drop and upper-layer mechanism
    dils_a = np.array([p["dil"] for p in V_all])
    lG = np.log([p["G_cy_r"] for p in V_all])
    lL = np.log([p["L_cy_r"] for p in V_all])
    rho_G = float(rm.spearman(dils_a, lG))
    rho_L = float(rm.spearman(dils_a, lL))
    slope_G = float(np.polyfit(dils_a, lG, 1)[0])
    slope_L = float(np.polyfit(dils_a, lL, 1)[0])
    ul_ratios = [p["f_up_over_low"] for p in V_all if p["f_up_over_low"] is not None]
    med_ul = float(np.median(ul_ratios)) if ul_ratios else None
    S["V6"] = dict(
        rho_dil_logG=rho_G, rho_dil_logL=rho_L, slope_G=slope_G, slope_L=slope_L,
        n_ul=len(ul_ratios), median_f_upper_over_lower=med_ul,
        pass_=bool(rho_G <= -0.50 and abs(slope_G) > abs(slope_L) and med_ul is not None and med_ul <= 0.70),
    )

    S["passed"] = sum(int(S[k]["pass_"]) for k in ("V1", "V2", "V3", "V4", "V5", "V6"))
    S["total"] = 6

    # Secondary drift summary (descriptive)
    pos_dr = [p for p in V_ab if p["D_cy_sp"] > 1e-4]
    S["drift_secondary_AB"] = dict(
        n=len(pos_dr),
        n53_075=lg53.gm_stats([p["drift_n53_075"] / p["D_cy_sp"] for p in pos_dr]),
        n53_fv=lg53.gm_stats([p["drift_n53_fv"] / p["D_cy_sp"] for p in pos_dr]),
        n53_fdil=lg53.gm_stats([p["drift_n53_fdil"] / p["D_cy_sp"] for p in pos_dr]),
    )

    print("\n=== PAIR TABLE ===")
    for p in P:
        print("%-32s arm %s valid %-5s dil %+.4f (v %+.4f I %+.4f) dh %+.2f | f %s (fdil %.2f fv %.2f) | L_r %.2f G_r %.2f f_up/lo %s" % (
            p["spread"], p["arm"], p["valid"], p["dil"], p["dil_v"], p["dil_I"], p["dh"],
            "%.2f" % p["f_obs"] if p["f_obs"] else "-", p["f_dil"], p["f_v"],
            p["L_cy_r"], p["G_cy_r"], "%.2f" % p["f_up_over_low"] if p["f_up_over_low"] else "-"))
    print("\n=== SCORES ===")
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, pairs=P, runs=list(R.values())),
              open(os.path.join(ROOT, "results/dil_energy_blind.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
