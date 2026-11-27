#!/usr/bin/env python3
"""Note 49: fresh pre-registered blind DEM test of the depth ODE with Note 06's K_fl(Gamma)
in 2D and 3D (runs/depth49, runs/depth49_3d), plus 3D out-of-plane rolling-wedge ceiling
kappa_3D (2 - pi/2 = 0.4292) and 3D planar Couette probe (sim/couette3d.c).

Scores:
  1. Pre-registered blind test (runs/depth49, runs/depth49_3d) vs results/note49_predictions.json (P1-P4).
  2. 3D planar Couette probe (sim/couette3d.c) across muw = 0.35..1.50.
  3. Existing 3D high-muw runs (rw46_3d, gb48_3d, d3) and full-corpus check (139 runs + blind6 + depth47).

usage: python3 analysis/depth_gamma_and_3dkappa.py   (writes results/depth_gamma_and_3dkappa.json)
"""
import json, math, os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta
import depth_and_xstar as dx
import flight_lag as fl
import giveback_l0 as gb
import kappa_rolling_wedge as krw
from lagrangian import one as lagr_one
from gamma_threshold import rise as gt_rise

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def runs_root():
    r = os.path.join(ROOT, "runs")
    if os.path.isdir(os.path.join(r, "depth49")):
        return r
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    return alt if os.path.isdir(alt) else r


RUNS = runs_root()

# Exact 3D out-of-plane rolling-wedge hemisphere integral (lever arm R*cos(psi))
_us = np.linspace(0.0, 0.9999, 250)
_ths = np.linspace(0.0, 0.5 * math.pi, 250)
_U, _TH = np.meshgrid(_us, _ths)
_CP = np.sqrt(1.0 - _U * _U)
_VR = _CP / (1.0 + _CP)
_MC3 = (_CP * np.sin(_TH)) / (1.0 + _CP * np.cos(_TH))


def kappa_3d(mw, mu=0.5):
    if mw <= 0 or mu <= 0:
        return 0.0
    return float(np.mean(_VR * (_MC3 <= np.minimum(mw, 3.0 * mu * _CP))))


_jqs_cache = {}


def jqs(G):
    k = round(float(G), 4)
    if k not in _jqs_cache:
        a = math.asin(1.0 / G)
        b = math.pi - a
        t = a
        ulands = []
        for _ in range(40):
            tl, _ = fl._flight(G, t)
            ulands.append(G * abs(math.cos(t + tl) - (math.cos(t) - tl / G)))
            t_end = t + tl
            ph = t_end % (2 * math.pi)
            t = t_end if a < ph < b else t_end + ((a - ph) % (2 * math.pi))
        _jqs_cache[k] = max(0.0, 1.0 - float(np.mean(ulands[-6:])) / (2.0 * math.pi))
    return _jqs_cache[k]


def K_n06(G):
    return 0.080 * math.exp(-jqs(G) / 0.25)


def f_ode_dim(H, mw, mu, G, dim, Kfl):
    kr = dx.kappa_rw(mw, mu) if dim == 2 else kappa_3d(mw, mu)
    if kr <= 0 or mw <= 0:
        return 0.0
    H0 = 2.0 * kr / (mw * Kfl)
    dps, vs, _ = dx.ball_ascent(G)
    dphi = float(dps[1] - dps[0])
    U = 0.0
    intU = 0.0
    intV = 0.0
    for v in vs * 0.82:
        if v > 1e-4:
            r = (H / H0) * dphi
            U = (U + r) / (1.0 + r / float(v))
        intU += U * dphi
        intV += float(v) * dphi
    return intU / max(1e-9, intV)


def gm_stats(x):
    a = np.maximum(np.abs(np.asarray(x, float)), 1e-6)
    l = np.log(a)
    return dict(median=float(np.exp(np.median(l))), rms=float(np.exp(np.sqrt(np.mean(l ** 2)))), n=int(len(l)))


def score_blind():
    preds = json.load(open(os.path.join(ROOT, "results/note49_predictions.json")))
    out_runs = []
    by_name = {}
    for entry in preds["runs"]:
        nm = entry["name"]
        sub = "depth49" if entry["dim"] == 2 else "depth49_3d"
        seeds = []
        for sd in entry["seeds"]:
            pre = os.path.join(RUNS, sub, f"{nm}_s{sd}")
            if not os.path.exists(pre + ".phase"):
                continue
            r = dx.measure_eulerian_slip(pre)
            km = krw.measure_run(pre, with_lagr=os.path.exists(pre + ".pstrobe"))
            o = lagr_one(pre) if os.path.exists(pre + ".pstrobe") else {}
            rb, on, pk, flr_pk = gt_rise(pre)
            seeds.append(dict(
                seed=sd, H=float(r["H"]), slip_E=float(r["slip_E"]), K_fl=float(r["K_fl"]),
                kap_E=float(km["kap_E"]), lag_L=float(-o.get("lag_L", float("nan"))),
                rise=int(rb), flr_peak=float(flr_pk),
            ))
        if not seeds:
            continue
        H_m = float(np.mean([s["H"] for s in seeds]))
        sl_m = float(np.mean([s["slip_E"] for s in seeds]))
        K_m = float(np.mean([s["K_fl"] for s in seeds]))
        kap_m = float(np.mean([s["kap_E"] for s in seeds]))
        lag_m = float(np.mean([s["lag_L"] for s in seeds]))
        rise_m = float(np.mean([s["rise"] for s in seeds]))
        # Also evaluate at measured H_m
        K_p = K_n06(entry["Gamma"])
        kr = dx.kappa_rw(entry["muw"], entry["mu"]) if entry["dim"] == 2 else kappa_3d(entry["muw"], entry["mu"])
        sl_at_H = kr * f_ode_dim(H_m, entry["muw"], entry["mu"], entry["Gamma"], entry["dim"], K_p)
        _, _, gr = dx.ball_ascent(entry["Gamma"])
        gap = gr * entry["Gamma"] / (entry["omega"] ** 2)
        lo_at_H = sl_at_H * gap
        lv8_at_H = abs(fl.lag_v8(entry["Gamma"], entry["omega"], entry["muw"], H_m))
        row = dict(
            name=nm, group=entry["group"], dim=entry["dim"], n_seeds=len(seeds),
            Gamma=entry["Gamma"], omega=entry["omega"], muw=entry["muw"], mu=entry["mu"],
            H_est=entry["H_est"], H_meas=H_m, rise=rise_m,
            K_fl_pred=entry["K_fl_n06"], K_fl_meas=K_m,
            slip_E_pred=entry["slip_E_pred"], slip_E_at_H=sl_at_H, slip_E_meas=sl_m,
            kap_E_meas=kap_m, kappa_eq=entry["kappa_eq"],
            lag_ode_pred=entry["lag_ode_pred"], lag_ode_at_H=lo_at_H,
            lag_v8_pred=entry["lag_v8_pred"], lag_v8_at_H=lv8_at_H, lag_L_meas=lag_m,
            seeds=seeds,
        )
        out_runs.append(row)
        by_name[nm] = row

    # Evaluate pre-registered criteria P1-P4
    r18 = by_name["d49_G18_H10"]["slip_E_meas"] / by_name["d49_G18_H30"]["slip_E_meas"]
    r24 = by_name["d49_G24_H10"]["slip_E_meas"] / by_name["d49_G24_H30"]["slip_E_meas"]
    r34 = by_name["d49_G34_H10"]["slip_E_meas"] / by_name["d49_G34_H30"]["slip_E_meas"]
    r34_50 = by_name["d49_G34_H50"]["slip_E_meas"] / by_name["d49_G34_H30"]["slip_E_meas"]
    r3d20 = by_name["d49_3d_G20_H10"]["slip_E_meas"] / by_name["d49_3d_G20_H28"]["slip_E_meas"]

    depth_runs = [r for r in out_runs if r["group"] != "kappa3d"]
    st_slip = gm_stats([r["slip_E_pred"] / r["slip_E_meas"] for r in depth_runs])
    st_slip_H = gm_stats([r["slip_E_at_H"] / r["slip_E_meas"] for r in depth_runs])
    st_lag_ode = gm_stats([r["lag_ode_pred"] / r["lag_L_meas"] for r in depth_runs])
    st_lag_v8 = gm_stats([r["lag_v8_pred"] / r["lag_L_meas"] for r in depth_runs])
    st_3d_ode = gm_stats([by_name[k]["lag_ode_pred"] / by_name[k]["lag_L_meas"] for k in ("d49_3d_G20_H10", "d49_3d_G20_H28")])
    st_3d_v8 = gm_stats([by_name[k]["lag_v8_pred"] / by_name[k]["lag_L_meas"] for k in ("d49_3d_G20_H10", "d49_3d_G20_H28")])

    P1 = bool((r18 < r24 < r34) and ((r34 - r18) >= 0.08))
    P2 = bool((r3d20 <= 0.65) and (st_3d_ode["rms"] < st_3d_v8["rms"]))
    P3 = bool((st_slip["rms"] <= 1.25) and (st_lag_ode["rms"] < st_lag_v8["rms"]))
    P4 = bool(by_name["d49_3d_mw150"]["kap_E_meas"] <= 0.44)

    return dict(
        runs=out_runs,
        ratios=dict(
            r2d_G18=r18, r2d_G24=r24, r2d_G34=r34, r2d_G34_minus_G18=r34 - r18,
            r2d_G34_H50_H30=r34_50, r3d_G20=r3d20,
            pred_G18=by_name["d49_G18_H10"]["slip_E_pred"] / by_name["d49_G18_H30"]["slip_E_pred"],
            pred_G24=by_name["d49_G24_H10"]["slip_E_pred"] / by_name["d49_G24_H30"]["slip_E_pred"],
            pred_G34=by_name["d49_G34_H10"]["slip_E_pred"] / by_name["d49_G34_H30"]["slip_E_pred"],
            pred_3d_G20=by_name["d49_3d_G20_H10"]["slip_E_pred"] / by_name["d49_3d_G20_H28"]["slip_E_pred"],
        ),
        accuracy=dict(
            slip_E_prereg=st_slip, slip_E_at_H=st_slip_H,
            lag_L_ode=st_lag_ode, lag_L_v8=st_lag_v8,
            lag_3d_G20_ode=st_3d_ode, lag_3d_G20_v8=st_3d_v8,
        ),
        criteria=dict(
            P1_2d_gamma_trend=P1, P2_3d_gamma2_drop=P2,
            P3_depth_accuracy=P3, P4_3d_rolling_ceiling=P4,
            passed=int(P1) + int(P2) + int(P3) + int(P4), total=4,
        ),
    )


def run_couette3d():
    src = os.path.join(ROOT, "sim/couette3d.c")
    exe = os.path.join(ROOT, "sim/couette3d")
    if not os.path.exists(exe) or os.path.getmtime(src) > os.path.getmtime(exe):
        subprocess.run(["cc", "-O3", "-march=native", "-ffast-math", src, "-lm", "-o", exe], check=True)
    cases = [
        ("W20_phi055_mw035", ["0.35", "0.50", "1", "0.55", "1.0", "20", "5", "12", "5e5", "1"]),
        ("W20_phi055_mw050", ["0.50", "0.50", "1", "0.55", "1.0", "20", "5", "12", "5e5", "1"]),
        ("W20_phi055_mw100", ["1.00", "0.50", "1", "0.55", "1.0", "20", "5", "12", "5e5", "1"]),
        ("W20_phi055_mw150", ["1.50", "0.50", "1", "0.55", "1.0", "20", "5", "12", "5e5", "1"]),
    ]
    procs = [(label, subprocess.Popen([exe] + args, stdout=subprocess.PIPE, text=True)) for label, args in cases]
    rows = []
    for label, p in procs:
        out, _ = p.communicate()
        if p.returncode != 0:
            raise subprocess.CalledProcessError(p.returncode, exe)
        line = out.strip()
        m1 = re.search(r"v1/vw=([-\d.]+)\s+v2/vw=([-\d.]+)\s+sp1/vw=([-\d.]+).*slid=([-\d.]+)", line)
        rec = dict(case=label, output=line)
        if m1:
            v1, v2, sp1, slid = map(float, m1.groups())
            rec.update(v1=v1, v2=v2, sp1=sp1, slid=slid, single_row_jump=(v1 - v2) / max(1e-9, 1.0 - v2))
        rows.append(rec)
    return rows


def score_depth47_n06():
    j47 = json.load(open(os.path.join(ROOT, "results/depth_and_xstar.json")))
    rows = []
    ratios_n06, ratios_fixed = [], []
    for r in j47["depth47_blind"]["runs"]:
        G = r["G"]
        K = K_n06(G)
        sl_n06 = dx.kappa_rw(r["muw"], r["mu"]) * f_ode_dim(r["H"], r["muw"], r["mu"], G, 2, K)
        sl_fix = dx.kappa_rw(r["muw"], r["mu"]) * f_ode_dim(r["H"], r["muw"], r["mu"], G, 2, 0.064)
        ratios_n06.append(sl_n06 / r["slip_E"])
        ratios_fixed.append(sl_fix / r["slip_E"])
        rows.append(dict(
            name=r["name"], Gamma=G, muw=r["muw"], mu=r["mu"], H=r["H"],
            slip_E_meas=r["slip_E"], slip_E_fixed=sl_fix, slip_E_n06=sl_n06, K_n06=K,
        ))
    by = {r["name"]: r for r in rows}
    return dict(
        runs=rows,
        rms_fixed=gm_stats(ratios_fixed),
        rms_n06=gm_stats(ratios_n06),
        dC_ratio_meas=by["dC_H10"]["slip_E_meas"] / by["dC_H30"]["slip_E_meas"],
        dC_ratio_n06=by["dC_H10"]["slip_E_n06"] / by["dC_H30"]["slip_E_n06"],
    )


def score_3d_kappa_pool():
    rels = [
        "rw46_3d/rw3d_mw035_mu050_s11",
        "gb48_3d/gb3_mw035_s11",
        "d3/d_ref",
        "gb48_3d/gb3_mw100_s11",
        "d3/d_mw1.0",
        "rw46_3d/rw3d_mw150_mu050_s11",
        "depth49_3d/d49_3d_mw150_s11",
    ]
    rows = []
    e2, e3 = [], []
    e2_hi, e3_hi = [], []
    for rel in rels:
        p = os.path.join(RUNS, rel)
        if not os.path.exists(p + ".phase"):
            continue
        m = krw.measure_run(p, with_lagr=os.path.exists(p + ".pstrobe"))
        mw, mu = float(m["muw"]), float(m["mu"])
        k2 = float(dx.kappa_rw(mw, mu))
        k3 = float(kappa_3d(mw, mu))
        ke = float(m["kap_E"])
        e2.append(k2 - ke)
        e3.append(k3 - ke)
        if mw >= 1.0:
            e2_hi.append(k2 - ke)
            e3_hi.append(k3 - ke)
        rows.append(dict(run=rel, muw=mw, mu=mu, H=float(m["H"]), kap_E=ke, kappa_2d=k2, kappa_3d=k3))
    return dict(
        runs=rows,
        rmse_all_2d=float(np.sqrt(np.mean(np.square(e2)))),
        rmse_all_3d=float(np.sqrt(np.mean(np.square(e3)))),
        rmse_hi_2d=float(np.sqrt(np.mean(np.square(e2_hi)))),
        rmse_hi_3d=float(np.sqrt(np.mean(np.square(e3_hi)))),
    )


def score_corpus():
    lv = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))

    def eval_mode(mode):
        ea, e2, e3, eb05, eb15, eg_lo, eb6 = [], [], [], [], [], [], []
        for r in lv:
            G, om, mw, H, kn, dim = r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"]
            if mode == "law_v8":
                pred = abs(r["v8"])
            else:
                use_n06 = "n06" in mode
                use_k3d = "k3d" in mode
                use_n48 = "n48" in mode
                K = K_n06(G) if use_n06 else 0.064
                d_eff = dim if use_k3d else 2
                kr = dx.kappa_rw(mw, 0.5) if d_eff == 2 else kappa_3d(mw, 0.5)
                fo = f_ode_dim(H, mw, 0.5, G, d_eff, K)
                _, _, gr = dx.ball_ascent(G)
                L = kr * fo * gr * G / (om * om)
                if use_n48:
                    zJ = gb.zJ_rankine(mw, 0.5)
                    Ec = 1.0 / (1.0 + 0.5 * L / 0.5)
                    Eh = gb.javg(0.5 * H, zJ)
                    E = Ec * Eh
                else:
                    E = float(np.mean([gb.E_note34(z, G, om) for z in np.linspace(0.2 * H, 0.8 * H, 40)]))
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
            if G <= 2.2:
                eg_lo.append(rat)

        for r in b6:
            G, om, mw, H, kn, dim = r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"], r["dim"]
            if mode == "law_v8":
                pred = abs(r["v8_at_H"])
            else:
                use_n06 = "n06" in mode
                use_k3d = "k3d" in mode
                use_n48 = "n48" in mode
                K = K_n06(G) if use_n06 else 0.064
                d_eff = dim if use_k3d else 2
                kr = dx.kappa_rw(mw, 0.5) if d_eff == 2 else kappa_3d(mw, 0.5)
                fo = f_ode_dim(H, mw, 0.5, G, d_eff, K)
                _, _, gr = dx.ball_ascent(G)
                L = kr * fo * gr * G / (om * om)
                if use_n48:
                    zJ = gb.zJ_rankine(mw, 0.5)
                    Ec = 1.0 / (1.0 + 0.5 * L / 0.5)
                    Eh = gb.javg(0.5 * H, zJ)
                    E = Ec * Eh
                else:
                    E = float(np.mean([gb.E_note34(z, G, om) for z in np.linspace(0.2 * H, 0.8 * H, 40)]))
                X = H * om / math.sqrt(kn)
                Xs = dx.xstar_law(G, dim)
                w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
                fsp = (1.0 - w) + 0.75 * w
                pred = L * (1.0 - fsp * E)
            eb6.append(pred / abs(r["drift"]))

        return dict(
            all139=gm_stats(ea), d2=gm_stats(e2), d3=gm_stats(e3),
            big05=gm_stats(eb05), big15=gm_stats(eb15), lowG=gm_stats(eg_lo), blind6=gm_stats(eb6),
        )

    modes = ["law_v8", "n48_fixedK_2dkap_n48", "n49_fixedK_k3d_n48", "n49_n06_k3d_n48", "n49_n06_k3d_n34"]
    return {m: eval_mode(m) for m in modes}


def main():
    blind = score_blind()
    c3d = run_couette3d()
    d47 = score_depth47_n06()
    k3pool = score_3d_kappa_pool()
    corp = score_corpus()

    print("=" * 98)
    print("1. PRE-REGISTERED BLIND DEM TEST (runs/depth49 + runs/depth49_3d vs results/note49_predictions.json)")
    print("=" * 98)
    for r in blind["runs"]:
        print(f"  {r['name']:15s} {r['dim']}D (n={r['n_seeds']}) G={r['Gamma']:.1f} H={r['H_meas']:4.1f} rise={r['rise']:4.1f} "
              f"| K={r['K_fl_meas']:.4f} (n06:{r['K_fl_pred']:.4f}) "
              f"| slip={r['slip_E_meas']:.3f} (pred:{r['slip_E_pred']:.3f}) "
              f"| lag={r['lag_L_meas']:.3f} (ode:{r['lag_ode_pred']:.3f} v8:{r['lag_v8_pred']:.3f}) | kap_E={r['kap_E_meas']:.3f}")
    rt = blind["ratios"]
    ac = blind["accuracy"]
    cr = blind["criteria"]
    print(f"\n  2D H10/H30 trend (law v8 predicts 0.766 at every Gamma):")
    print(f"    G=1.8: {rt['r2d_G18']:.3f} (pred {rt['pred_G18']:.3f}) | G=2.4: {rt['r2d_G24']:.3f} (pred {rt['pred_G24']:.3f}) | G=3.4: {rt['r2d_G34']:.3f} (pred {rt['pred_G34']:.3f}) | diff={rt['r2d_G34_minus_G18']:+.3f} -> P1: {'PASS' if cr['P1_2d_gamma_trend'] else 'FAIL'}")
    print(f"    G=3.4 H50/H30: {rt['r2d_G34_H50_H30']:.3f} (ODE pred 1.149, power law 1.134)")
    print(f"  3D Gamma=2.0 H10/H28: {rt['r3d_G20']:.3f} (pred {rt['pred_3d_G20']:.3f}, law v8 0.777) | lag 3D ODE ×{ac['lag_3d_G20_ode']['rms']:.2f} vs v8 ×{ac['lag_3d_G20_v8']['rms']:.2f} -> P2: {'PASS' if cr['P2_3d_gamma2_drop'] else 'FAIL'}")
    print(f"  Overall 9 depth settings: slip_E rms=×{ac['slip_E_prereg']['rms']:.3f} (at H: ×{ac['slip_E_at_H']['rms']:.3f}) | lag_L ODE ×{ac['lag_L_ode']['rms']:.3f} vs v8 ×{ac['lag_L_v8']['rms']:.3f} -> P3: {'PASS' if cr['P3_depth_accuracy'] else 'FAIL'}")
    k3_row = [r for r in blind["runs"] if r["name"] == "d49_3d_mw150"][0]
    print(f"  3D rolling ceiling (muw=mu=1.50, H={k3_row['H_meas']:.1f}): kap_E={k3_row['kap_E_meas']:.3f} (3D pred 0.429, 2D ceiling 0.500) -> P4: {'PASS' if cr['P4_3d_rolling_ceiling'] else 'FAIL'}")
    print(f"  CRITERIA PASSED: {cr['passed']} / {cr['total']}")

    print("\n" + "=" * 98)
    print("2. 3D PLANAR COUETTE CELL (sim/couette3d.c, W=20 Ly=5 phi=0.55)")
    print("=" * 98)
    for row in c3d:
        print(f"  {row['case']:18s}: {row['output']} | jump=(v1-v2)/(1-v2)={row.get('single_row_jump', 0):.3f}")

    print("\n" + "=" * 98)
    print("3. EXISTING 3D HIGH-MUW RUNS & DEPTH47 RE-SCORED WITH NOTE 06 K_fl(Gamma)")
    print("=" * 98)
    for r in k3pool["runs"]:
        print(f"  {r['run']:32s} mw={r['muw']:.2f} mu={r['mu']:.2f} H={r['H']:4.1f} | kap_E={r['kap_E']:.3f} | 2D_rw={r['kappa_2d']:.3f} | 3D_rw={r['kappa_3d']:.3f}")
    print(f"  3D pool RMSE (n={len(k3pool['runs'])}): 2D={k3pool['rmse_all_2d']:.3f} vs 3D={k3pool['rmse_all_3d']:.3f} | muw>=1.0 (n=4): 2D={k3pool['rmse_hi_2d']:.3f} vs 3D={k3pool['rmse_hi_3d']:.3f}")
    print(f"  depth47 (8 settings): fixed K=0.064 rms=×{d47['rms_fixed']['rms']:.3f} -> Note 06 K_n06(Gamma) rms=×{d47['rms_n06']['rms']:.3f} | dC H10/H30={d47['dC_ratio_meas']:.3f} (n06 pred {d47['dC_ratio_n06']:.3f})")

    print("\n" + "=" * 98)
    print("4. FULL CORPUS (139 RUNS + BLIND6)")
    print("=" * 98)
    for m, s in corp.items():
        print(f"  {m:24s} | all139: ×{s['all139']['median']:.2f}/×{s['all139']['rms']:.2f} "
              f"(2D ×{s['d2']['rms']:.2f}, 3D ×{s['d3']['rms']:.2f}) "
              f"| >=0.05: ×{s['big05']['rms']:.2f} | >=0.15: ×{s['big15']['rms']:.2f} "
              f"| G<=2.2 (n={s['lowG']['n']}): ×{s['lowG']['median']:.2f}/×{s['lowG']['rms']:.2f} "
              f"| blind6: ×{s['blind6']['median']:.2f}/×{s['blind6']['rms']:.2f}")

    out = dict(blind=blind, couette3d=c3d, depth47_n06=d47, kappa_3d_pool=k3pool, corpus=corp)
    outp = os.path.join(ROOT, "results/depth_gamma_and_3dkappa.json")
    with open(outp, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {outp}")


if __name__ == "__main__":
    main()
