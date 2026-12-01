#!/usr/bin/env python3
"""Note 70: end-to-end pre-registered blind test of the complete 5-piece Law v9
(analysis/law_v9.py) vs Law v8 and Note 53 on 32 fresh 2D and 3D runs.

usage: python3 analysis/law_v9_blind.py   (writes results/law_v9_blind.json)
"""
import glob, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import giveback_slow as gs
import return_map as rm
import low_gamma_elastic_slip as lg53
import law_v9 as v9
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n70")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

B_DIL = 20.44
C_W2, C_W3, W0 = 0.0060, 0.0145, 10.0
C_V = 0.0627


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


def gm_stats(ratios):
    return lg53.gm_stats(ratios) if ratios else None


def measure_part1_run(r):
    m, fl = gs.flights(r)
    dim = int(m.get("dim", 2))
    G = float(m["Gamma"])
    om = float(m["omega"])
    A = G / (om * om)
    W = float(m["W"])
    mw = float(m.get("muw", 0.5))
    mu = float(m.get("mu", 0.5))
    kn = float(m["kn"])
    h = float(np.mean([f["h"] for f in fl]))
    L_tot = -sum(f["lag"] for f in fl)
    D_tot = -sum(f["drift"] for f in fl)
    G_tot = L_tot - D_tot
    nc_tot = sum(f["n_cyc"] for f in fl)
    E = float(G_tot / L_tot) if L_tot > 0 else float("nan")
    rb, k0, kp, fpk = rise_clean(r)
    v_imp = float(lg53.v_imp_norm(G) * A * om)
    xr = float(h * om / math.sqrt(kn) / rm.xstar47(G, dim))
    return dict(
        name=os.path.relpath(r, RUNS), dim=dim, G=G, om=om, A=A, W=W, muw=mw, mu=mu,
        kn=kn, h=h, v=v_imp, xr=xr, rise=rb, fpk=fpk,
        landing=rm.landing_class(rb), n_flights=len(fl), E=E,
        L_cy=float(L_tot / nc_tot), G_cy=float(G_tot / nc_tot), D_cy=float(D_tot / nc_tot),
    )


def measure_part2_run(r):
    m = load_meta(r)
    ph = load_phase(r, m)
    dim = int(m.get("dim", 2))
    G = float(m["Gamma"])
    om = float(m["omega"])
    W = float(m["W"])
    mw = float(m.get("muw", 0.5))
    mu = float(m.get("mu", 0.5))
    kn = float(m["kn"])
    cnt = np.maximum(ph["cnt"][:, 0], 1e-9)
    H = float(2.0 * np.min(ph["com"][:, 0] / cnt))
    rb, k0, kp, fpk = rise_clean(r)
    cls = rm.landing_class(rb)
    pr = v9.predict_v9(dim, G, om, mw, mu, H, W, kn)
    pw_47 = float(math.pi / (4.0 * (G - 1.0)))
    pred_v9 = "spread" if pr["phi_w"] > pr["pw_star_fp"] else "sharp"
    pred_47 = "spread" if pr["phi_w"] > pw_47 else "sharp"
    return dict(
        name=os.path.relpath(r, RUNS), dim=dim, G=G, om=om, W=W, H=H, kn=kn,
        phi_w=pr["phi_w"], pw_v9=pr["pw_star_fp"], pw_47=pw_47,
        rise=rb, cls=cls, pred_v9=pred_v9, pred_47=pred_47,
    )


def main():
    preds = json.load(open(os.path.join(ROOT, "results/note70_predictions.json")))
    p1_sets = {s["set"] for s in preds["runs"]["part1_pairs"]}
    p2_sets = {s["set"] for s in preds["runs"]["part2_xstar"]}

    all_paths = sorted(p[:-8] for d in ("n70", "n70_3d") for p in glob.glob(os.path.join(RUNS, d, "*.pstrobe")))
    R1 = {}
    R2 = []
    for r in all_paths:
        rel = os.path.relpath(r, RUNS)
        if "_sharp_" in rel or "_spread_" in rel:
            d = measure_part1_run(r)
            R1[d["name"]] = d
            print("P1 %-34s %dD G%.1f W%2.0f mw%.2f H%4.1f rise%2d %-7s D_cy %.4f E %.3f" % (
                d["name"], d["dim"], d["G"], d["W"], d["muw"], d["h"], d["rise"], d["landing"], d["D_cy"], d["E"]), flush=True)
        else:
            d = measure_part2_run(r)
            R2.append(d)
            print("P2 %-34s %dD G%.2f pw%.3f(v9:%.3f/47:%.3f) rise%2d %-7s pred v9=%-6s 47=%-6s" % (
                d["name"], d["dim"], d["G"], d["phi_w"], d["pw_v9"], d["pw_47"],
                d["rise"], d["cls"], d["pred_v9"], d["pred_47"]), flush=True)

    # Part 1 pairs & drift evaluation
    P = []
    dr_all_v9, dr_all_n53, dr_all_v8 = [], [], []
    dr_sh_v9, dr_sh_n53, dr_sh_v8 = [], [], []
    dr_sp_v9, dr_sp_n53, dr_sp_v8 = [], [], []

    for k, sp in sorted(R1.items()):
        if "_spread_" not in k:
            continue
        sh = R1.get(k.replace("_spread_", "_sharp_"))
        if not sh:
            continue
        setting = k.rsplit("_spread_", 1)[0]
        valid_dil = sh["landing"] in ("sharp", "between") and sp["landing"] in ("spread", "between")
        valid_f = bool(valid_dil and sh["E"] > 0 and sp["E"] > 0 and math.isfinite(sh["E"]) and math.isfinite(sp["E"]))
        valid_dr = bool(valid_dil and sh["D_cy"] > 0.005 and sp["D_cy"] > 0.005)
        H = sh["h"]
        v = sp["v"]
        dil = sp["h"] / H - 1.0
        pr_sh = v9.predict_v9(sh["dim"], sh["G"], sh["om"], sh["muw"], sh["mu"], H, sh["W"], sh["kn"])
        pr_sp = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["muw"], sp["mu"], H, sp["W"], sp["kn"])
        dil_v9 = pr_sp["dil"]
        c_d = C_W2 if sp["dim"] == 2 else C_W3
        dil_65 = c_d * (v * v / H) * max(0.0, sp["W"] - W0)
        dil_v = C_V * (v * v / H)
        f_obs = float(sp["E"] / sh["E"]) if valid_f else None
        f_v9 = pr_sp["f_spread"]
        f_65 = math.exp(-B_DIL * dil_65)
        f_dil = math.exp(-B_DIL * dil)

        if valid_dr:
            for arr, pred_val, obs_val in (
                (dr_sh_v9, pr_sh["drift"], sh["D_cy"]),
                (dr_sh_n53, pr_sh["n53_drift"], sh["D_cy"]),
                (dr_sh_v8, pr_sh["v8_drift"], sh["D_cy"]),
                (dr_sp_v9, pr_sp["drift"], sp["D_cy"]),
                (dr_sp_n53, pr_sp["n53_drift"], sp["D_cy"]),
                (dr_sp_v8, pr_sp["v8_drift"], sp["D_cy"]),
            ):
                arr.append(pred_val / obs_val)
            dr_all_v9.extend([pr_sh["drift"] / sh["D_cy"], pr_sp["drift"] / sp["D_cy"]])
            dr_all_n53.extend([pr_sh["n53_drift"] / sh["D_cy"], pr_sp["n53_drift"] / sp["D_cy"]])
            dr_all_v8.extend([pr_sh["v8_drift"] / sh["D_cy"], pr_sp["v8_drift"] / sp["D_cy"]])

        P.append(dict(
            setting=setting, spread=k, sharp=sh["name"],
            dim=sp["dim"], G=sp["G"], W=sp["W"], muw=sp["muw"], H=H, v=v,
            valid_dil=valid_dil, valid_f=valid_f, valid_dr=valid_dr,
            dil=dil, dil_v9=dil_v9, dil_65=dil_65, dil_v=dil_v,
            f_obs=f_obs, f_v9=f_v9, f_65=f_65, f_dil=f_dil,
            sh_D_obs=sh["D_cy"], sh_D_v9=pr_sh["drift"], sh_D_n53=pr_sh["n53_drift"], sh_D_v8=pr_sh["v8_drift"],
            sp_D_obs=sp["D_cy"], sp_D_v9=pr_sp["drift"], sp_D_n53=pr_sp["n53_drift"], sp_D_v8=pr_sp["v8_drift"],
        ))

    vd = [p for p in P if p["valid_dil"]]
    vf = [p for p in P if p["valid_f"]]

    st_all_v9, st_all_n53, st_all_v8 = gm_stats(dr_all_v9), gm_stats(dr_all_n53), gm_stats(dr_all_v8)
    st_sh_v9, st_sh_n53, st_sh_v8 = gm_stats(dr_sh_v9), gm_stats(dr_sh_n53), gm_stats(dr_sh_v8)
    st_sp_v9, st_sp_n53, st_sp_v8 = gm_stats(dr_sp_v9), gm_stats(dr_sp_n53), gm_stats(dr_sp_v8)

    v1_pass = bool(
        st_all_v9 and st_all_n53 and st_all_v8 and st_sh_v9
        and st_all_v9["rms"] < st_all_v8["rms"]
        and st_all_v9["rms"] < st_all_n53["rms"]
        and st_all_v9["rms"] <= 1.55
        and st_sh_v9["rms"] <= 1.30
    )

    v2_pass = bool(
        st_sp_v9 and st_sp_n53 and st_sp_v8
        and st_sp_v9["rms"] < st_sp_v8["rms"]
        and st_sp_v9["rms"] < st_sp_n53["rms"]
    )

    r_d9 = rms([p["dil"] - p["dil_v9"] for p in vd])
    r_d65 = rms([p["dil"] - p["dil_65"] for p in vd])
    r_dv = rms([p["dil"] - p["dil_v"] for p in vd])
    rho_d9 = spearman([p["dil_v9"] for p in vd], [p["dil"] for p in vd])
    def m_dil(s):
        vals = [p["dil"] for p in vd if p["setting"] == s]
        return float(np.mean(vals)) if vals else None
    d2_30, d2_80 = m_dil("n70/n70_2d_W24_mw30_G25"), m_dil("n70/n70_2d_W24_mw80_G25")
    d3_30, d3_85 = m_dil("n70_3d/n70_3d_W15_mw30_G27"), m_dil("n70_3d/n70_3d_W15_mw85_G27")
    v3_pass = bool(
        all(x is not None for x in (r_d9, r_d65, r_dv, rho_d9, d2_30, d2_80, d3_30, d3_85))
        and r_d9 <= 0.012 and r_d9 < r_d65 and r_d9 < r_dv
        and rho_d9 >= 0.75 and d2_30 > d2_80 and d3_30 > d3_85
    )

    rf_v9 = rms([math.log(p["f_v9"] / p["f_obs"]) for p in vf])
    rf_65 = rms([math.log(p["f_65"] / p["f_obs"]) for p in vf])
    rf_75 = rms([math.log(0.75 / p["f_obs"]) for p in vf])
    rf_dil = rms([math.log(p["f_dil"] / p["f_obs"]) for p in vf])
    rho_fd = spearman([p["dil"] for p in vf], [math.log(p["f_obs"]) for p in vf])
    v4_pass = bool(
        all(x is not None for x in (rf_v9, rf_65, rf_75, rf_dil, rho_fd))
        and rf_v9 <= math.log(1.45) and rf_v9 < rf_65 and rf_v9 < rf_75
        and rf_dil <= math.log(1.30) and rho_fd <= -0.75
    )

    p2_clear = [d for d in R2 if d["cls"] in ("sharp", "spread")]
    n_c2 = len(p2_clear)
    ok_v9 = sum(1 for d in p2_clear if d["pred_v9"] == d["cls"])
    ok_47 = sum(1 for d in p2_clear if d["pred_47"] == d["cls"])
    v5_pass = bool(n_c2 >= 4 and ok_v9 > ok_47 and (ok_v9 / n_c2) >= 0.75)

    scores = dict(
        n_part1_pairs=len(P), n_valid_dil=len(vd), n_valid_f=len(vf), n_part2=len(R2),
        V1=dict(pass_=v1_pass, all_v9=st_all_v9, all_n53=st_all_n53, all_v8=st_all_v8,
                sharp_v9=st_sh_v9, sharp_n53=st_sh_n53, sharp_v8=st_sh_v8),
        V2=dict(pass_=v2_pass, spread_v9=st_sp_v9, spread_n53=st_sp_n53, spread_v8=st_sp_v8),
        V3=dict(pass_=v3_pass, rms_v9=r_d9, rms_65=r_d65, rms_v=r_dv, spearman_v9=rho_d9,
                d2_W24_mw30=d2_30, d2_W24_mw80=d2_80, d3_W15_mw30=d3_30, d3_W15_mw85=d3_85),
        V4=dict(pass_=v4_pass, rms_log_f_v9=rf_v9, rms_log_f_65=rf_65, rms_log_f_75=rf_75,
                rms_log_f_dil=rf_dil, spearman_dil_logf=rho_fd),
        V5=dict(pass_=v5_pass, n_clear=n_c2, ok_v9=ok_v9, ok_47=ok_47,
                acc_v9=(ok_v9 / n_c2) if n_c2 else None, acc_47=(ok_47 / n_c2) if n_c2 else None),
        n_pass=sum(int(x) for x in (v1_pass, v2_pass, v3_pass, v4_pass, v5_pass)),
        n_total=5,
    )

    out = dict(scores=scores, part1_pairs=P, part1_runs=list(R1.values()), part2_runs=R2)
    out_path = os.path.join(ROOT, "results/law_v9_blind.json")
    json.dump(out, open(out_path, "w"), indent=1)
    print("\nSCORES:", json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
