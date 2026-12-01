#!/usr/bin/env python3
"""Note 67: blind 2D/3D test of the unified Janssen spread-dilation law
dil_J4 = A_free * (v^2 / H) / (1 + (L_D * muw / W)^2)
(A_free = 0.2174, L_2D = 62.0 d, L_3D = 36.5 d) and f_J4 = exp(-20.44 * dil_J4).

usage: python3 analysis/dil_janssen_unified_blind.py   (writes results/dil_janssen_unified_blind.json)
"""
import glob, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import giveback_slow as gs
import return_map as rm
import low_gamma_elastic_slip as lg53
import depth_and_xstar as dx
import fdil_decomp_and_drift as fd
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n67")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

# Frozen constants (committed in results/note67_predictions.json before any run started)
B_DIL = 20.44
A_FREE = 0.2174
L_2D = 62.0
L_3D = 36.5

# Reference / competitor constants
A_J1, L2_J1, L3_J1 = 0.2664, 57.0, 33.0
C_W2, C_W3, W0 = 0.0060, 0.0145, 10.0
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


def spearman(x, y):
    if len(x) < 3:
        return None
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    def rank(a):
        order = np.argsort(a)
        ranks = np.empty_like(a)
        i = 0
        while i < len(a):
            j = i
            while j + 1 < len(a) and a[order[j + 1]] == a[order[i]]:
                j += 1
            r = 0.5 * (i + j)
            for k in range(i, j + 1):
                ranks[order[k]] = r
            i = j + 1
        return ranks
    rx, ry = rank(x), rank(y)
    if np.std(rx) < 1e-12 or np.std(ry) < 1e-12:
        return None
    return float(np.corrcoef(rx, ry)[0, 1])


def rms(vals):
    return float(np.sqrt(np.mean(np.square(vals)))) if vals else None


def dil_J4_fn(dim, W, muw, v, H):
    L = L_2D if dim == 2 else L_3D
    return float(A_FREE * (v * v / H) / (1.0 + (L * muw / W) ** 2))


def dil_J1_fn(dim, W, muw, v, H):
    L = L2_J1 if dim == 2 else L3_J1
    return float(A_J1 * (v * v / H) * math.exp(-L * muw / W))


def dil_65_fn(dim, W, v, H):
    c = C_W2 if dim == 2 else C_W3
    return float(c * (v * v / H) * max(0.0, W - W0))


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


def mean_field(pairs, setting, field):
    vals = [p[field] for p in pairs if p["setting"] == setting and p[field] is not None]
    return float(np.mean(vals)) if vals else None


def rms_log_f(pairs, key):
    return rms([math.log((p[key] if isinstance(key, str) else key) / p["f_obs"]) for p in pairs])


def score_corpus_139_j4():
    runs139 = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    all_e = {k: [] for k in ("n53_075", "n53_fv", "n53_f65", "n53_fJ4", "n53_fJ1", "v8_075")}
    sp_e = {k: [] for k in all_e}
    for r in runs139:
        dim, G, om, mw = int(r["dim"]), float(r["G"]), float(r["om"]), float(r["mw"])
        mu, H, kn = float(r.get("mu", 0.5)), float(r["H"]), float(r["kn"])
        W = float(r.get("W", 20.0 if dim == 2 else 12.0))
        dr_obs = abs(float(r["drift"]))
        X = H * om / math.sqrt(kn)
        Xs = dx.xstar_law(G, dim)
        w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
        A = G / (om * om)
        v_imp = lg53.v_imp_norm(G) * A * om
        f_v = math.exp(-B_DIL * C_V * v_imp * v_imp / H)
        f_65 = math.exp(-B_DIL * dil_65_fn(dim, W, v_imp, H))
        f_J4 = math.exp(-B_DIL * dil_J4_fn(dim, W, mw, v_imp, H))
        f_J1 = math.exp(-B_DIL * dil_J1_fn(dim, W, mw, v_imp, H))
        p = lg53.predict_n53(dim, G, om, mw, mu, H, kn)
        L53, E53 = p["L53"], p["E53"]
        lv8, Ev8 = p["lv8"], fd.gb.E_note34(0.5 * H, G, om)
        for tag, L, E, fv in (
            ("n53_075", L53, E53, 0.75),
            ("n53_fv", L53, E53, f_v),
            ("n53_f65", L53, E53, f_65),
            ("n53_fJ4", L53, E53, f_J4),
            ("n53_fJ1", L53, E53, f_J1),
            ("v8_075", lv8, Ev8, 0.75),
        ):
            fe = (1.0 - w) + fv * w
            ratio = L * (1.0 - fe * E) / dr_obs
            all_e[tag].append(ratio)
            if X > Xs:
                sp_e[tag].append(ratio)
    return dict(
        all139={k: lg53.gm_stats(v) for k, v in all_e.items()},
        spread39={k: lg53.gm_stats(v) for k, v in sp_e.items()},
    )


def main():
    preds = json.load(open(os.path.join(ROOT, "results/note67_predictions.json")))
    arm_by_set = {s["set"]: s["arm"] for s in preds["runs"]["settings"]}

    run_paths = sorted(p[:-8] for d in ("n67", "n67_3d") for p in glob.glob(os.path.join(RUNS, d, "*.pstrobe")))
    R = {}
    for r in run_paths:
        d = measure_run(r)
        R[d["name"]] = d
        print("%-32s %dD W%2.0f mw%.2f H%4.1f X/X* %.2f rise %2d %-7s E %.3f" % (
            d["name"], d["dim"], d["W"], d["muw"], d["h"], d["xr"], d["rise"], d["landing"], d["E"]), flush=True)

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
        valid_f = bool(valid_dil and sp["muw"] > 0.0 and sh["E"] > 0 and sp["E"] > 0
                       and math.isfinite(sh["E"]) and math.isfinite(sp["E"]))
        H = sh["h"]
        v = sp["v"]
        dil = sp["h"] / H - 1.0
        dh = sp["h"] - H
        dh_v2 = dh / (v * v)
        dil_J4 = dil_J4_fn(sp["dim"], sp["W"], sp["muw"], v, H)
        dil_J1 = dil_J1_fn(sp["dim"], sp["W"], sp["muw"], v, H)
        dil_65 = dil_65_fn(sp["dim"], sp["W"], v, H)
        dil_v = C_V * (v * v) / H
        f_obs = float(sp["E"] / sh["E"]) if valid_f else None
        L_r = float(sp["L_cy"] / sh["L_cy"]) if (valid_f and sh["L_cy"] > 0) else None
        G_r = float(sp["G_cy"] / sh["G_cy"]) if (valid_f and sh["G_cy"] > 0) else None
        P.append(dict(
            spread=k, sharp=sh["name"], setting=setting, arm=arm,
            dim=sp["dim"], G=sp["G"], om=sp["om"], W=sp["W"], muw=sp["muw"],
            H=H, v=v, valid_dil=valid_dil, valid_f=valid_f,
            dil=dil, dh=dh, dh_v2=dh_v2,
            dil_J4=dil_J4, dil_J1=dil_J1, dil_65=dil_65, dil_v=dil_v,
            f_obs=f_obs, f_dil=math.exp(-B_DIL * dil),
            f_J4=math.exp(-B_DIL * dil_J4), f_J1=math.exp(-B_DIL * dil_J1),
            f_65=math.exp(-B_DIL * dil_65), f_v=math.exp(-B_DIL * dil_v),
            L_cy_r=L_r, G_cy_r=G_r,
        ))

    vd = [p for p in P if p["valid_dil"]]
    vf = [p for p in P if p["valid_f"]]

    # U1: 3D W=16 muw clamping (0.15 -> 0.50 -> 1.00)
    d3_15 = mean_field(vd, "n67_3d/n67_3d_W16_mw15", "dil")
    d3_50 = mean_field(vd, "n67_3d/n67_3d_W16_mw50", "dil")
    d3_10 = mean_field(vd, "n67_3d/n67_3d_W16_mw10", "dil")
    f3_15 = mean_field(vf, "n67_3d/n67_3d_W16_mw15", "f_obs")
    f3_50 = mean_field(vf, "n67_3d/n67_3d_W16_mw50", "f_obs")
    f3_10 = mean_field(vf, "n67_3d/n67_3d_W16_mw10", "f_obs")
    u1_pass = bool(
        all(x is not None for x in (d3_15, d3_50, d3_10, f3_15, f3_50, f3_10))
        and d3_15 > d3_50 > d3_10
        and (d3_15 - d3_10) >= 0.030
        and f3_15 < f3_50 < f3_10
    )

    # U2: 3D W=12 narrow-box unclamping (0.50 -> 0.15)
    d12_15 = mean_field(vd, "n67_3d/n67_3d_W12_mw15", "dil")
    d12_50 = mean_field(vd, "n67_3d/n67_3d_W12_mw50", "dil")
    f12_15 = mean_field(vf, "n67_3d/n67_3d_W12_mw15", "f_obs")
    f12_50 = mean_field(vf, "n67_3d/n67_3d_W12_mw50", "f_obs")
    u2_pass = bool(
        all(x is not None for x in (d12_15, d12_50, f12_15, f12_50))
        and (d12_15 - d12_50) >= 0.025
        and (d12_15 / max(d12_50, 1e-6)) >= 1.80
        and (f12_50 / max(f12_15, 1e-6)) >= 1.40
    )

    # U3: 2D W=20 & W=36 muw clamping + iso-W/muw collapse at W=36, mw=1.00
    d20_15 = mean_field(vd, "n67/n67_2d_W20_mw15", "dil")
    d20_10 = mean_field(vd, "n67/n67_2d_W20_mw10", "dil")
    f20_15 = mean_field(vf, "n67/n67_2d_W20_mw15", "f_obs")
    f20_10 = mean_field(vf, "n67/n67_2d_W20_mw10", "f_obs")
    d36_15 = mean_field(vd, "n67/n67_2d_W36_mw15", "dil")
    d36_10 = mean_field(vd, "n67/n67_2d_W36_mw10", "dil")
    f36_15 = mean_field(vf, "n67/n67_2d_W36_mw15", "f_obs")
    f36_10 = mean_field(vf, "n67/n67_2d_W36_mw10", "f_obs")
    c36_10 = mean_field(vd, "n67/n67_2d_W36_mw10", "dh_v2")
    u3_pass = bool(
        all(x is not None for x in (d20_15, d20_10, f20_15, f20_10, d36_15, d36_10, f36_15, f36_10, c36_10))
        and (d20_15 - d20_10) >= 0.025
        and (f20_10 / max(f20_15, 1e-6)) >= 1.50
        and (d36_15 - d36_10) >= 0.025
        and (f36_10 / max(f36_15, 1e-6)) >= 1.50
        and c36_10 <= 0.10
    )

    # U4: Quantitative dil_J4 beats dil_65 and dil_v across all valid pairs
    r_J4 = rms([p["dil"] - p["dil_J4"] for p in vd])
    r_J1 = rms([p["dil"] - p["dil_J1"] for p in vd])
    r_65 = rms([p["dil"] - p["dil_65"] for p in vd])
    r_v = rms([p["dil"] - p["dil_v"] for p in vd])
    rho_J4 = spearman([p["dil_J4"] for p in vd], [p["dil"] for p in vd])
    u4_pass = bool(
        r_J4 is not None and r_65 is not None and r_v is not None and rho_J4 is not None
        and r_J4 <= 0.015 and r_J4 < r_65 and r_J4 < r_v and rho_J4 >= 0.80
    )

    # U5: Quantitative f_J4 beats f_65 and 0.75 + shared 2D/3D free-rebound ceiling
    rf_J4 = rms_log_f(vf, "f_J4")
    rf_J1 = rms_log_f(vf, "f_J1")
    rf_65 = rms_log_f(vf, "f_65")
    rf_v = rms_log_f(vf, "f_v")
    rf_75 = rms_log_f(vf, 0.75)
    rf_dil = rms_log_f(vf, "f_dil")
    rho_fdil = spearman([p["dil"] for p in vf], [math.log(p["f_obs"]) for p in vf])
    c2_ceil = mean_field(vd, "n67/n67_2d_W36_mw15", "dh_v2")
    c3_ceil = mean_field(vd, "n67_3d/n67_3d_W16_mw15", "dh_v2")
    ceil_ratio = (max(c2_ceil, c3_ceil) / min(c2_ceil, c3_ceil)) if (
        c2_ceil is not None and c3_ceil is not None and min(c2_ceil, c3_ceil) > 0
    ) else None
    u5_pass = bool(
        rf_J4 is not None and rf_65 is not None and rf_75 is not None and ceil_ratio is not None
        and rf_J4 <= math.log(1.50) and rf_J4 < rf_65 and rf_J4 < rf_75 and ceil_ratio <= 1.40
    )

    scores = dict(
        n_pairs=len(P), n_valid_dil=len(vd), n_valid_f=len(vf),
        U1=dict(pass_=u1_pass, dil_mw15=d3_15, dil_mw50=d3_50, dil_mw10=d3_10,
                f_mw15=f3_15, f_mw50=f3_50, f_mw10=f3_10),
        U2=dict(pass_=u2_pass, dil_mw15=d12_15, dil_mw50=d12_50,
                ratio_dil=(d12_15 / max(d12_50, 1e-6)) if (d12_15 is not None and d12_50 is not None) else None,
                f_mw15=f12_15, f_mw50=f12_50,
                ratio_f=(f12_50 / max(f12_15, 1e-6)) if (f12_15 is not None and f12_50 is not None) else None),
        U3=dict(pass_=u3_pass, W20_dil_15=d20_15, W20_dil_10=d20_10, W20_f_15=f20_15, W20_f_10=f20_10,
                W36_dil_15=d36_15, W36_dil_10=d36_10, W36_f_15=f36_15, W36_f_10=f36_10,
                W36_mw10_dh_v2=c36_10),
        U4=dict(pass_=u4_pass, rms_J4=r_J4, rms_J1=r_J1, rms_65=r_65, rms_v=r_v, spearman_J4=rho_J4),
        U5=dict(pass_=u5_pass, rms_log_f_J4=rf_J4, rms_log_f_J1=rf_J1, rms_log_f_65=rf_65,
                rms_log_f_v=rf_v, rms_log_f_75=rf_75, rms_log_f_dil=rf_dil,
                spearman_dil_logf=rho_fdil,
                ceil_2d_W36_mw15=c2_ceil, ceil_3d_W16_mw15=c3_ceil, ceil_ratio=ceil_ratio),
        n_pass=sum(int(x) for x in (u1_pass, u2_pass, u3_pass, u4_pass, u5_pass)),
        n_total=5,
    )

    out = dict(scores=scores, corpus_139=score_corpus_139_j4(), pairs=P, runs=list(R.values()))
    out_path = os.path.join(ROOT, "results/dil_janssen_unified_blind.json")
    json.dump(out, open(out_path, "w"), indent=1)
    print("\nSCORES:", json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
