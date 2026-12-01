#!/usr/bin/env python3
"""Note 65: causal muw x W test for spread dilation and blind validation of
dil_W = c_D * v^2 * max(0, W - 10) / H (c_2D = 0.0060, c_3D = 0.0145) in 2D and 3D.

Uses rise_clean (walking backward circularly from peak floor load to flr < 0.5 of cycle mean)
to avoid gamma_threshold.rise's phase-0 wrap bug on sharp 3D landings.

usage: python3 analysis/dil_width_muw_blind.py   (writes results/dil_width_muw_blind.json)
"""
import glob, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import giveback_slow as gs
import return_map as rm
import low_gamma_elastic_slip as lg53
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n65")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

B_DIL = 20.44
C_W2 = 0.0060
C_W3 = 0.0145
W0 = 10.0
C_V = 0.0627


def rise_clean(r):
    """Backward-from-peak rise bins above 0.5 of cycle-mean floor load (fixes bin-0 wrap)."""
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


def measure_run(r):
    m, fl = gs.flights(r)
    dim = int(m.get("dim", 2))
    G = float(m["Gamma"])
    om = float(m["omega"])
    A = G / (om * om)
    W = float(m["W"])
    mw = float(m.get("muw", 0.5))
    mu = float(m.get("mu", 0.5))
    h = float(np.mean([f["h"] for f in fl]))
    L_tot = -sum(f["lag"] for f in fl)
    D_tot = -sum(f["drift"] for f in fl)
    G_tot = L_tot - D_tot
    nc_tot = sum(f["n_cyc"] for f in fl)
    E = float(G_tot / L_tot) if L_tot > 0 else float("nan")
    rb, k0, kp, fpk = rise_clean(r)
    v_imp = float(lg53.v_imp_norm(G) * A * om)
    gap = float(rm.ideal_gap_max(G, A))
    xr = float(h * om / math.sqrt(m["kn"]) / rm.xstar47(G, dim))
    return dict(
        name=os.path.relpath(r, RUNS), dim=dim, G=G, om=om, A=A, W=W, muw=mw, mu=mu,
        kn=float(m["kn"]), h=h, v=v_imp, gap=gap, xr=xr, rise=rb, fpk=fpk,
        landing=rm.landing_class(rb), n_flights=len(fl), E=E,
        L_cy=float(L_tot / nc_tot), G_cy=float(G_tot / nc_tot), D_cy=float(D_tot / nc_tot),
    )


def rms(vals):
    return float(np.sqrt(np.mean(np.square(vals)))) if vals else None


def rms_log_f(pairs, key):
    return rms([math.log((p[key] if isinstance(key, str) else key) / p["f_obs"]) for p in pairs])


def mean_set(pairs, setting):
    vals = [p["dil"] for p in pairs if p["setting"] == setting]
    return float(np.mean(vals)) if vals else None


def main():
    preds = json.load(open(os.path.join(ROOT, "results/note65_predictions.json")))
    arm_by_set = {s["set"]: s["arm"] for s in preds["runs"]["settings"]}

    run_paths = sorted(p[:-8] for d in ("n65", "n65_3d") for p in glob.glob(os.path.join(RUNS, d, "*.pstrobe")))
    R = {}
    for r in run_paths:
        d = measure_run(r)
        R[d["name"]] = d
        print("%-34s %dD G%.1f W%2.0f mw%.2f H%4.1f X/X* %.2f rise %2d %-7s E %.3f" % (
            d["name"], d["dim"], d["G"], d["W"], d["muw"], d["h"], d["xr"], d["rise"], d["landing"], d["E"]), flush=True)

    P = []
    for k, sp in sorted(R.items()):
        if "_spread_" not in k:
            continue
        sh = R.get(k.replace("_spread_", "_sharp_"))
        if not sh:
            continue
        setting = k.rsplit("_spread_", 1)[0]
        arm = arm_by_set.get(setting, "?")
        valid_dil = sh["landing"] in ("sharp", "between") and sp["landing"] in ("spread", "between")
        valid_f = bool(valid_dil and sp["muw"] > 0.0 and sh["E"] > 0 and sp["E"] > 0 and math.isfinite(sh["E"]) and math.isfinite(sp["E"]))
        H = sh["h"]
        dil = sp["h"] / H - 1.0
        dh = sp["h"] - H
        c_d = C_W2 if sp["dim"] == 2 else C_W3
        dil_W = c_d * (sp["v"] ** 2) * max(0.0, sp["W"] - W0) / H
        dil_v = C_V * (sp["v"] ** 2) / H
        f_obs = float(sp["E"] / sh["E"]) if valid_f else None
        f_dil = math.exp(-B_DIL * dil)
        f_W = math.exp(-B_DIL * dil_W)
        f_v = math.exp(-B_DIL * dil_v)
        P.append(dict(
            spread=k, sharp=sh["name"], setting=setting, arm=arm, dim=sp["dim"],
            G=sp["G"], om=sp["om"], W=sp["W"], muw=sp["muw"], H=H, v=sp["v"],
            valid_dil=bool(valid_dil), valid_f=bool(valid_f),
            dil=dil, dh=dh, dil_W=dil_W, dil_v=dil_v,
            f_obs=f_obs, f_dil=f_dil, f_W=f_W, f_v=f_v,
            L_cy_r=sp["L_cy"] / sh["L_cy"] if sh["L_cy"] > 1e-6 else None,
            G_cy_r=sp["G_cy"] / sh["G_cy"] if sh["G_cy"] > 1e-6 else None,
        ))

    V_dil = [p for p in P if p["valid_dil"]]
    V_f = [p for p in P if p["valid_f"]]
    V1_dil = [p for p in V_dil if p["arm"] == "1"]
    V2_dil = [p for p in V_dil if p["arm"] == "2"]
    V2_f = [p for p in V_f if p["arm"] == "2"]

    S = dict(n_pairs=len(P), n_valid_dil=len(V_dil), n_valid_f=len(V_f),
             n_arm1_dil=len(V1_dil), n_arm2_dil=len(V2_dil), n_arm2_f=len(V2_f))

    # W1: wall friction clamping at W=10 and W=28
    d10_00 = mean_set(V1_dil, "n65/n65_2d_W10_mw00")
    d10_15 = mean_set(V1_dil, "n65/n65_2d_W10_mw15")
    d10_10 = mean_set(V1_dil, "n65/n65_2d_W10_mw10")
    d28_15 = mean_set(V1_dil, "n65/n65_2d_W28_mw15")
    d28_10 = mean_set(V1_dil, "n65/n65_2d_W28_mw10")
    r28 = (d28_15 / d28_10) if (d28_15 is not None and d28_10 is not None and d28_10 > 0) else None
    S["W1"] = dict(
        dil_W10_mw00=d10_00, dil_W10_mw15=d10_15, dil_W10_mw10=d10_10,
        dil_W28_mw15=d28_15, dil_W28_mw10=d28_10,
        diff_W10_mw00_minus_mw10=(d10_00 - d10_10) if (d10_00 is not None and d10_10 is not None) else None,
        ratio_W28_mw15_over_mw10=r28,
        pass_=bool(d10_00 is not None and d10_10 is not None and d10_00 >= 0.025
                   and (d10_00 - d10_10) >= 0.020 and r28 is not None and r28 >= 1.50),
    )

    # W2: Janssen W/muw (W=10, mw=0.15 -> 67) vs W=28, mw=1.00 -> 28
    S["W2"] = dict(
        dil_W10_mw15=d10_15, dil_W28_mw10=d28_10,
        pass_=bool(d10_15 is not None and d28_10 is not None and d10_15 > d28_10),
    )

    # W3: M_W vs M_v on Arm 2 dil
    rms_W = rms([p["dil"] - p["dil_W"] for p in V2_dil])
    rms_v = rms([p["dil"] - p["dil_v"] for p in V2_dil])
    rho_W = float(rm.spearman([p["dil_W"] for p in V2_dil], [p["dil"] for p in V2_dil])) if len(V2_dil) > 2 else None
    S["W3"] = dict(
        rms_W=rms_W, rms_v=rms_v, rho_W=rho_W,
        pass_=bool(rms_W is not None and rms_v is not None and rms_W < rms_v and rms_W <= 0.010 and rho_W >= 0.70),
    )

    # W4: f_W vs f_v and 0.75 on Arm 2 f
    rf_W = rms_log_f(V2_f, "f_W")
    rf_v = rms_log_f(V2_f, "f_v")
    rf_075 = rms_log_f(V2_f, 0.75)
    S["W4"] = dict(
        rms_fW=rf_W, rms_fv=rf_v, rms_075=rf_075,
        pass_=bool(rf_W is not None and rf_W < rf_v and rf_W < rf_075 and rf_W <= 0.25),
    )

    # W5: Fourth blind replication of f(dil) across ALL valid muw > 0 pairs
    rf_dil = rms_log_f(V_f, "f_dil")
    rho_df = float(rm.spearman([p["dil"] for p in V_f], [math.log(p["f_obs"]) for p in V_f])) if len(V_f) > 2 else None
    S["W5"] = dict(
        rms_fdil=rf_dil, rms_075_all=rms_log_f(V_f, 0.75), rho_dil_logf=rho_df,
        pass_=bool(rf_dil is not None and rf_dil <= 0.20 and rho_df is not None and rho_df <= -0.70),
    )

    S["passed"] = sum(int(S[k]["pass_"]) for k in ("W1", "W2", "W3", "W4", "W5"))
    S["total"] = 5

    print("\n=== PAIR TABLE ===")
    for p in P:
        print("%-32s arm%s vd %-5s vf %-5s W%2.0f mw%.2f dil %+.4f (W %+.4f v %+.4f) dh %+.2f | f %s (fdil %.2f fW %.2f)" % (
            p["spread"], p["arm"], p["valid_dil"], p["valid_f"], p["W"], p["muw"],
            p["dil"], p["dil_W"], p["dil_v"], p["dh"],
            "%.2f" % p["f_obs"] if p["f_obs"] is not None else "-", p["f_dil"], p["f_W"]))
    print("\n=== SCORES ===")
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, pairs=P, runs=list(R.values())),
              open(os.path.join(ROOT, "results/dil_width_muw_blind.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
