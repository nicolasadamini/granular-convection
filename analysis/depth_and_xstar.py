#!/usr/bin/env python3
"""Note 47: derive the depth factor (H/30)^0.25 (+ 0.89 prefactor) from a zero-parameter
momentum-limited rolling-wedge ODE, and derive the 2D/3D landing crossover ratio sqrt(69/40)
+ Gamma-dependent threshold X*(Gamma, D) = X0(D)/(Gamma - 1).

Scores:
  1. Pre-registered blind test runs/depth47 (P1-P4) against results/note47_predictions.json.
  2. Zero-parameter depth ODE on all 139 runs (results/law_v7_check.json) + blind6.
  3. Drop-test re-analysis (runs/drop39) relative to exact free-fall impact t_exact = sqrt(2h/g),
     fixing Note 39's 0.2 d early-trigger bug, plus EMT 2D/3D wave-speed ratio sqrt(69/40).
  4. Pre-registered blind test runs/xstar47 + runs/xstar47_3d (P5-P6) against Note 47 predictions.
  5. Full-repo landing-regime check across all clear runs (1.8 <= Gamma <= 4.0, kn >= 1e5).
  6. Spread-landing give-back factor (0.75) check from results/cycle_giveback.json & law_v7_check.json.

usage: python3 analysis/depth_and_xstar.py   (writes results/depth_and_xstar.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta, load_phase
import flight_lag as fl
import lagrangian
from gamma_threshold import rise as gt_rise

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def runs_root():
    r = os.path.join(ROOT, "runs")
    if os.path.isdir(os.path.join(r, "depth47")):
        return r
    alt = os.path.join(os.path.dirname(ROOT), "granular-convection", "runs")
    return alt if os.path.isdir(alt) else r


RUNS = runs_root()


# ---------------------------------------------------------------------------
# Constant #4: Zero-parameter momentum-limited rolling-wedge ODE
# ---------------------------------------------------------------------------

def kappa_rw(muw, mu=0.5):
    """Note 46 zero-parameter rolling-wedge law."""
    return min(0.5, (2.0 / math.pi) * math.atan(min(muw, 3.0 * mu)))


_BALL_CACHE = {}


def ball_ascent(G):
    """Inelastic-ball upward flight relative velocity V_ball(phi) in units of g/omega."""
    key = round(float(G), 4)
    if key not in _BALL_CACHE:
        phi0 = math.asin(1.0 / G)
        dps = np.linspace(0.0, 7.0, 4000)
        v = G * (math.cos(phi0) - dps / G - np.cos(phi0 + dps))
        pos = np.where(v > 0)[0]
        i_end = int(pos[-1])
        _BALL_CACHE[key] = (dps[: i_end + 1], v[: i_end + 1], fl.gap_ratio(G))
    return _BALL_CACHE[key]


def f_ode(H, muw, mu=0.5, G=3.0, lam=2.0, Kfl=0.064, v_scale=0.82):
    """Dimensionless depth factor f_ode(H, muw, mu, Gamma) from:
        dU/dphi = (H / H0) * (1 - U / V(phi)),   H0 = lam * kappa_E / (muw * Kfl),
    integrated over the upward flight with V(phi) = v_scale * V_ball(phi).
    Zero parameters fitted on lag or depth.
    """
    krw = kappa_rw(muw, mu)
    if krw <= 0 or muw <= 0:
        return 0.0
    H0 = lam * krw / (muw * Kfl)
    dps, vs, _ = ball_ascent(G)
    dphi = float(dps[1] - dps[0])
    U = 0.0
    intU = 0.0
    intV = 0.0
    for v in vs * v_scale:
        if v > 1e-4:
            r = (H / H0) * dphi
            U = (U + r) / (1.0 + r / float(v))
        intU += U * dphi
        intV += float(v) * dphi
    return intU / max(1e-9, intV)


def lag_ode(G, om, muw, H, mu=0.5, lam=2.0, Kfl=0.064, v_scale=0.82):
    """Zero-parameter flight lag [d]: 1.00 * kappa_E(muw, mu) * f_ode(H, muw, mu, G) * gap_ball."""
    _, _, gr = ball_ascent(G)
    gap = gr * G / (om ** 2)
    return kappa_rw(muw, mu) * f_ode(H, muw, mu, G, lam, Kfl, v_scale) * gap


# ---------------------------------------------------------------------------
# Constant #5: EMT 2D/3D wave-speed ratio and X*(Gamma, D)
# ---------------------------------------------------------------------------

EMT_RATIO = math.sqrt((23.0 / 56.0) / (5.0 / 21.0))  # sqrt(69/40) = 1.31339...
C2D_OVER_SQRTKN = 0.629
X0_2D = (math.pi / 8.0) * C2D_OVER_SQRTKN  # 0.2470
X0_3D = X0_2D / EMT_RATIO                  # 0.1881


def xstar_law(G, dim):
    return (X0_2D if dim == 2 else X0_3D) / max(0.2, G - 1.0)


def measure_eulerian_slip(prefix):
    """Measure Eulerian upward flight slip fraction slip_E = (int (VC - VW) dt) / (int VC dt),
    plus K_fl = FnW / (mg H) in flight, H, and upward excursion ex_E.
    """
    m = load_meta(prefix)
    ph = load_phase(prefix, m)
    cnt = ph["cnt"][:, 0]
    flr = ph["floor"][:, 0] / cnt / m["mass"]
    com = ph["com"][:, 0] / cnt
    H = float(2.0 * np.min(com))
    Hbin = m["Hbin"]
    ny = ph["FnW"].shape[1]
    z = (np.arange(ny) + 0.5) * Hbin
    mid = (z >= 0.2 * H) & (z <= 0.8 * H)
    vc = np.sum(ph["VC"][:, mid], axis=1) / np.maximum(np.sum(ph["NC"][:, mid], axis=1), 1e-9)
    vw = np.sum(ph["VW"][:, mid], axis=1) / np.maximum(np.sum(ph["NW"][:, mid], axis=1), 1e-9)
    fl_mask = flr < 0.05
    up_mask = fl_mask & (vc > 0.05)
    dt_bin = 2.0 * math.pi / m["omega"] / 48.0
    ex_E = float(np.sum(vc[up_mask]) * dt_bin)
    lag_E = float(np.sum((vc - vw)[up_mask]) * dt_bin)
    slip_E = lag_E / max(ex_E, 1e-9)
    fn_wg = np.sum(ph["FnW"][:, mid], axis=1) / np.maximum(np.sum(ph["NW"][:, mid], axis=1), 1e-9)
    mg = m["mass"] / m["N"]
    K_fl = float(np.mean(fn_wg[fl_mask]) / (mg * H)) if fl_mask.any() else float("nan")
    return dict(H=H, ex_E=ex_E, lag_E=lag_E, slip_E=slip_E, K_fl=K_fl,
                G=m["Gamma"], om=m["omega"], muw=m["muw"], mu=m["mu"], kn=m["kn"])


def analyze_drop_exact(prefix):
    """Re-analyze drop test relative to exact free-fall impact t_exact = sqrt(2 h / g)."""
    m = load_meta(prefix)
    N = int(m["N"])
    dim = int(m.get("dim", 2))
    a = np.fromfile(prefix + ".pstrobe", np.float32).reshape(-1, 2 * N + 1)
    t = a[:, 0].astype(float)
    keep = np.r_[True, np.diff(t) > 1e-7]
    t = t[keep] * 2.0 * math.pi / m["omega"]
    y = a[keep, 2::2].astype(float)
    com = y.mean(1)
    top = np.percentile(y, 95, axis=1)
    v = np.gradient(com, t)
    vtop = np.gradient(top, t)
    h = m["drop"]
    t_exact = math.sqrt(2.0 * h)
    v_exact = -math.sqrt(2.0 * h)
    H_init = float(2.0 * (com[0] - h))
    r = m["radii"]
    if dim == 2:
        phi = float(np.sum(math.pi * r ** 2) / (m["W"] * H_init))
    else:
        phi = float(np.sum((4.0 / 3.0) * math.pi * r ** 3) / (m["W"] * m["Ly"] * H_init))
    mask = t >= t_exact - 0.02
    tt = t[mask]; vv = v[mask]; vt = vtop[mask]

    def cross(arr, thresh):
        idx = np.where(arr > thresh)[0]
        if len(idx) == 0:
            return float("nan")
        i = int(idx[0])
        if i == 0:
            return float(tt[0] - t_exact)
        f = (thresh - arr[i - 1]) / (arr[i] - arr[i - 1] + 1e-12)
        return float((tt[i - 1] + f * (tt[i] - tt[i - 1])) - t_exact)

    return dict(name=os.path.basename(prefix), dim=dim, H=H_init, kn=m["kn"], phi=phi,
                x=H_init / math.sqrt(m["kn"]),
                t_top=cross(vt, 0.90 * v_exact),
                t_05=cross(vv, 0.05 * v_exact),
                t_00=cross(vv, 0.0),
                t_vmax=float(tt[int(np.argmax(vv))] - t_exact),
                e_eff=float(vv.max() / abs(v_exact)))


def gm_stats(ratios):
    lr = np.log(np.abs(np.asarray(ratios, dtype=float)))
    return dict(n=int(len(lr)), median=float(np.exp(np.median(lr))),
                rms=float(np.exp(np.sqrt(np.mean(lr ** 2)))))


def score_depth47(pred):
    out_runs = []
    by_cfg = {}
    for cfg in pred["model_constant_4_depth"]["runs"]:
        nm = cfg["name"]
        seeds = []
        for s in (11, 12):
            p = os.path.join(RUNS, "depth47", f"{nm}_s{s}")
            if not os.path.exists(p + ".phase"):
                continue
            eu = measure_eulerian_slip(p)
            la = lagrangian.one(p) if os.path.exists(p + ".pstrobe") else None
            H = eu["H"]
            kE = kappa_rw(eu["muw"], eu["mu"])
            fo = f_ode(H, eu["muw"], eu["mu"], eu["G"])
            _, _, gr = ball_ascent(eu["G"])
            gap = gr * eu["G"] / (eu["om"] ** 2)
            l_ode = kE * fo * gap
            l_v8 = abs(fl.lag_v8(eu["G"], eu["om"], eu["muw"], H, gr))
            rec = dict(seed=s, H=H, slip_E=eu["slip_E"], lag_E=eu["lag_E"], ex_E=eu["ex_E"], K_fl=eu["K_fl"],
                       slip_pred=kE * fo, f_ode=fo, lag_ode=l_ode, lag_v8=l_v8)
            if la:
                rec["lag_L"] = -la["lag_L"]
                rec["E_L"] = la["E_L"]
                rec["drift_L"] = la["drift_L"]
                rec["drift_tracked"] = la["drift_tracked"]
            seeds.append(rec)
        if not seeds:
            continue
        mean_rec = dict(
            name=nm, G=cfg["G"], muw=cfg["muw"], mu=cfg["mu"], kn=cfg["kn"],
            H=float(np.mean([x["H"] for x in seeds])),
            H0=cfg["H0"],
            slip_E=float(np.mean([x["slip_E"] for x in seeds])),
            slip_E_sd=float(np.std([x["slip_E"] for x in seeds])),
            slip_pred=float(np.mean([x["slip_pred"] for x in seeds])),
            lag_L=float(np.mean([x["lag_L"] for x in seeds if "lag_L" in x])),
            lag_ode=float(np.mean([x["lag_ode"] for x in seeds])),
            lag_v8=float(np.mean([x["lag_v8"] for x in seeds])),
            K_fl=float(np.mean([x["K_fl"] for x in seeds])),
            seeds=seeds,
        )
        out_runs.append(mean_rec)
        by_cfg[nm] = mean_rec

    rA = by_cfg["dA_H10"]["slip_E"] / by_cfg["dA_H30"]["slip_E"]
    rB = by_cfg["dB_H10"]["slip_E"] / by_cfg["dB_H30"]["slip_E"]
    rC = by_cfg["dC_H10"]["slip_E"] / by_cfg["dC_H30"]["slip_E"]
    rA50 = by_cfg["dA_H50"]["slip_E"] / by_cfg["dA_H30"]["slip_E"]
    rB50 = by_cfg["dB_H50"]["slip_E"] / by_cfg["dB_H30"]["slip_E"]

    rA_L = by_cfg["dA_H10"]["lag_L"] / by_cfg["dA_H30"]["lag_L"]
    rB_L = by_cfg["dB_H10"]["lag_L"] / by_cfg["dB_H30"]["lag_L"]
    rC_L = by_cfg["dC_H10"]["lag_L"] / by_cfg["dC_H30"]["lag_L"]
    rA50_L = by_cfg["dA_H50"]["lag_L"] / by_cfg["dA_H30"]["lag_L"]
    rB50_L = by_cfg["dB_H50"]["lag_L"] / by_cfg["dB_H30"]["lag_L"]

    st_slip = gm_stats([x["slip_pred"] / x["slip_E"] for x in out_runs])
    st_lag_ode = gm_stats([x["lag_ode"] / x["lag_L"] for x in out_runs])
    st_lag_v8 = gm_stats([x["lag_v8"] / x["lag_L"] for x in out_runs])

    P1 = bool((rB - rA) >= 0.10)
    P2 = bool((rC - rA) >= 0.06)
    P3 = bool((rA50 > rB50) and (rB50 <= 1.09))
    P4 = bool((st_slip["rms"] <= 1.25) and (st_lag_ode["rms"] < st_lag_v8["rms"]))
    return dict(
        runs=out_runs,
        ratios_slip_E=dict(A_10_30=rA, B_10_30=rB, C_10_30=rC, B_minus_A=rB - rA, C_minus_A=rC - rA,
                           A_50_30=rA50, B_50_30=rB50),
        ratios_lag_L=dict(A_10_30=rA_L, B_10_30=rB_L, C_10_30=rC_L, B_minus_A=rB_L - rA_L, C_minus_A=rC_L - rA_L,
                          A_50_30=rA50_L, B_50_30=rB50_L),
        accuracy=dict(slip_E_ode=st_slip, lag_L_ode=st_lag_ode, lag_L_v8=st_lag_v8),
        criteria=dict(P1_muw_mu_shift=P1, P2_gamma_shift=P2, P3_deep_saturation=P3, P4_absolute_accuracy=P4,
                      passed=int(P1) + int(P2) + int(P3) + int(P4), total=4),
    )


def score_corpus_depth():
    lv = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))
    b6_runs = b6["runs"] if isinstance(b6, dict) else b6

    def eval_variant(lag_fn, xstar_fn=None, spread_f=0.75):
        ea, e2, e3, ebig, eb6 = [], [], [], [], []
        for r in lv:
            L = lag_fn(r["G"], r["om"], r["mw"], r["H"], r["dim"])
            E = fl.giveback_v8(r["G"], r["om"], r["H"])
            X = r["H"] * r["om"] / math.sqrt(r["kn"])
            Xs = xstar_fn(r["G"], r["dim"]) if xstar_fn else (0.12 if r["dim"] == 2 else 0.09)
            w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
            fsp = (1.0 - w) + spread_f * w
            pred = L * (1.0 - fsp * E)
            rat = pred / abs(r["drift"])
            ea.append(rat)
            (e2 if r["dim"] == 2 else e3).append(rat)
            if abs(r["drift"]) >= 0.15:
                ebig.append(rat)
        for r in b6_runs:
            dim = 2 if r.get("dim") == 2 else 3
            G, om, mw, H, kn = r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"]
            L = lag_fn(G, om, mw, H, dim)
            E = fl.giveback_v8(G, om, H)
            X = H * om / math.sqrt(kn)
            Xs = xstar_fn(G, dim) if xstar_fn else (0.12 if dim == 2 else 0.09)
            w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
            fsp = (1.0 - w) + spread_f * w
            pred = L * (1.0 - fsp * E)
            eb6.append(pred / abs(r["drift"]))
        return dict(all139=gm_stats(ea), d2=gm_stats(e2), d3=gm_stats(e3),
                    big80=gm_stats(ebig), blind6=gm_stats(eb6))

    return dict(
        law_v8=eval_variant(lambda G, om, mw, H, d: abs(fl.lag_v8(G, om, mw, H))),
        note46=eval_variant(lambda G, om, mw, H, d: 0.76 * kappa_rw(mw) * fl.gap_ratio(G) * (G / om ** 2) * (H / 30.0) ** 0.25),
        ode_zero_fit=eval_variant(lambda G, om, mw, H, d: lag_ode(G, om, mw, H)),
        ode_plus_xstar=eval_variant(lambda G, om, mw, H, d: lag_ode(G, om, mw, H), xstar_law),
        ode_plus_xstar_f050=eval_variant(lambda G, om, mw, H, d: lag_ode(G, om, mw, H), xstar_law, spread_f=0.50),
    )


def score_drop39():
    rows = []
    for p in sorted(set(f[:-8] for f in glob.glob(os.path.join(RUNS, "drop39", "*.pstrobe")))):
        rows.append(analyze_drop_exact(p))
    fits = {}
    for d in (2, 3):
        sub = [r for r in rows if r["dim"] == d]
        x = np.array([r["x"] for r in sub])
        fits[f"{d}D"] = {}
        for k in ("t_top", "t_05", "t_00", "t_vmax"):
            t = np.array([r[k] for r in sub])
            s, t0 = np.polyfit(x, t, 1)
            s0 = float(np.sum(x * t) / np.sum(x * x))
            fits[f"{d}D"][k] = dict(slope=float(s), intercept=float(t0), slope_origin=s0)
        fits[f"{d}D"]["phi_mean"] = float(np.mean([r["phi"] for r in sub]))
    return dict(runs=rows, fits=fits, c2d_over_sqrtkn=1.0 / fits["2D"]["t_top"]["slope_origin"],
                emt_ratio=EMT_RATIO)


def score_xstar47(pred):
    out_runs = []
    ok_ours, tot_ours, ok_v8, tot_v8 = 0, 0, 0, 0
    h2h_ours, h2h_v8, h2h_tot = 0, 0, 0
    for cfg in pred["model_constant_5_xstar"]["runs"]:
        nm = cfg["name"]
        dim = cfg["dim"]
        subdir = "xstar47" if dim == 2 else "xstar47_3d"
        seeds_to_check = (11, 12) if dim == 2 else (11,)
        srows = []
        for s in seeds_to_check:
            p = os.path.join(RUNS, subdir, f"{nm}_s{s}")
            if not os.path.exists(p + ".phase"):
                continue
            m = load_meta(p)
            ph = load_phase(p, m)
            cnt = ph["cnt"][:, 0]
            H = float(2.0 * np.min(ph["com"][:, 0] / cnt))
            X = H * m["omega"] / math.sqrt(m["kn"])
            rs, k0, kp, pk = gt_rise(p)
            reg_prereg = "sharp" if rs <= 7 else ("spread" if rs >= 11 else "between")
            reg_n40 = "sharp" if rs <= 6 else ("spread" if rs >= 11 else "between")
            srows.append(dict(seed=s, H=H, X=float(X), rise=int(rs), on=int(k0), pk=int(kp),
                              peak=float(pk), reg_prereg=reg_prereg, reg_n40=reg_n40))
        if not srows:
            continue
        mean_rise = float(np.mean([x["rise"] for x in srows]))
        mean_X = float(np.mean([x["X"] for x in srows]))
        mean_H = float(np.mean([x["H"] for x in srows]))
        reg_prereg = "sharp" if mean_rise <= 7.0 else ("spread" if mean_rise >= 11.0 else "between")
        reg_n40 = "sharp" if mean_rise <= 6.0 else ("spread" if mean_rise >= 11.0 else "between")
        rec = dict(name=nm, dim=dim, G=cfg["G"], om=cfg["om"], kn=cfg["kn"],
                   H=mean_H, X=mean_X, Xstar_ours=xstar_law(cfg["G"], dim),
                   rise=mean_rise, peak=float(np.mean([x["peak"] for x in srows])),
                   regime=reg_prereg, regime_n40=reg_n40,
                   pred_ours=cfg["pred_ours"], pred_v8=cfg["pred_v8"],
                   head_to_head=cfg["head_to_head"], seeds=srows)
        out_runs.append(rec)
        if reg_prereg != "between":
            tot_ours += 1; tot_v8 += 1
            if cfg["pred_ours"] == reg_prereg:
                ok_ours += 1
            if cfg["pred_v8"] == reg_prereg:
                ok_v8 += 1
            if cfg["head_to_head"]:
                h2h_tot += 1
                if cfg["pred_ours"] == reg_prereg:
                    h2h_ours += 1
                if cfg["pred_v8"] == reg_prereg:
                    h2h_v8 += 1

    P5 = bool(ok_ours >= 8 and (ok_ours - ok_v8) >= 4)
    P6 = bool(h2h_ours >= 5 and h2h_v8 <= 1)
    return dict(
        runs=out_runs,
        overall=dict(ours=f"{ok_ours}/{tot_ours}", v8=f"{ok_v8}/{tot_v8}",
                     ok_ours=ok_ours, ok_v8=ok_v8, total=tot_ours),
        head_to_head=dict(ours=f"{h2h_ours}/{h2h_tot}", v8=f"{h2h_v8}/{h2h_tot}",
                          ok_ours=h2h_ours, ok_v8=h2h_v8, total=h2h_tot),
        criteria=dict(P5_overall_accuracy=P5, P6_head_to_head=P6,
                      passed=int(P5) + int(P6), total=2),
    )


def score_all_repo_landings():
    """Score X*(Gamma, D) vs Law v8 across every clear run in the entire repo (1.8 <= G <= 4.0, kn >= 1e5)."""
    rows = []
    for f in sorted(glob.glob(os.path.join(RUNS, "*/*.phase"))):
        p = f[:-6]
        if any(tag in p for tag in ("/test", "/drop", "/depth47/", "/xstar47")):
            continue
        try:
            m = load_meta(p)
        except Exception:
            continue
        if m.get("periodic", 0) or m.get("drop", 0) > 0 or m.get("tilt", 0) or m.get("rwall", 0) or m.get("Ifac", 1) != 1:
            continue
        G = m.get("Gamma", 0); kn = m.get("kn", 0); om = m.get("omega", 0)
        if not (1.8 <= G <= 4.0) or kn < 1e5 or m.get("W", 20) < 12:
            continue
        if m.get("muw", 0.5) < 0.3 or m.get("mu", 0.5) < 0.3:
            continue
        try:
            ph = load_phase(p, m)
            cnt = ph["cnt"][:, 0]
            if np.any(cnt <= 0):
                continue
            H = float(2.0 * np.min(ph["com"][:, 0] / cnt))
            rs, k0, kp, pk = gt_rise(p)
        except Exception:
            continue
        reg = "sharp" if rs <= 7 else ("spread" if rs >= 11 else "between")
        if reg == "between":
            continue
        dim = int(m.get("dim", 2))
        X = H * om / math.sqrt(kn)
        p_ours = "spread" if X > xstar_law(G, dim) else "sharp"
        p_v8 = "spread" if X > (0.12 if dim == 2 else 0.09) else "sharp"
        rows.append(dict(name=os.path.relpath(p, RUNS), dim=dim, G=G, X=float(X),
                         rise=int(rs), regime=reg, ok_ours=(p_ours == reg), ok_v8=(p_v8 == reg)))

    def tally(sub):
        n = len(sub)
        o = sum(r["ok_ours"] for r in sub)
        v = sum(r["ok_v8"] for r in sub)
        return dict(n=n, ours=o, ours_pct=round(100.0 * o / max(n, 1), 1),
                    v8=v, v8_pct=round(100.0 * v / max(n, 1), 1))

    return dict(
        all=tally(rows),
        d2=tally([r for r in rows if r["dim"] == 2]),
        d3=tally([r for r in rows if r["dim"] == 3]),
        gamma_ne_3=tally([r for r in rows if abs(r["G"] - 3.0) > 0.05]),
        misses_ours=[r for r in rows if not r["ok_ours"]],
    )


def Kfl_gamma(G):
    """Note 06 breathing-stress Gamma scaling (fit to sweep/s_G2..G3.5 and d3/d_G2..d_ref):
    K_fl(Gamma) = 0.0215 * (Gamma - 1)^1.5 (gives 0.0215 at G=2, 0.0608 at G=3)."""
    return 0.0215 * max(0.05, G - 1.0) ** 1.5


def score_depth47_posthoc(depth47_res):
    """Post-hoc diagnostic: re-evaluate the exact same zero-param ODE on runs/depth47
    replacing constant K_fl = 0.064 with (a) each run's measured K_fl and (b) Note 06's
    K_fl(Gamma) = 0.0215 * (Gamma - 1)^1.5. Kept strictly separate from pre-registered P1-P4.
    """
    r_meas, r_kg, r_kg_lag = [], [], []
    per_run = []
    for r in depth47_res["runs"]:
        kE = kappa_rw(r["muw"], r["mu"])
        fm = f_ode(r["H"], r["muw"], r["mu"], r["G"], 2.0, r["K_fl"], 0.82)
        fg = f_ode(r["H"], r["muw"], r["mu"], r["G"], 2.0, Kfl_gamma(r["G"]), 0.82)
        _, _, gr = ball_ascent(r["G"])
        gap = gr * r["G"] / 4.0
        sm, sg, lg = kE * fm, kE * fg, kE * fg * gap
        r_meas.append(sm / r["slip_E"])
        r_kg.append(sg / r["slip_E"])
        r_kg_lag.append(lg / r["lag_L"])
        per_run.append(dict(name=r["name"], G=r["G"], K_fl_meas=r["K_fl"], K_fl_G=Kfl_gamma(r["G"]),
                            slip_E=r["slip_E"], slip_measK=sm, slip_Kgamma=sg,
                            lag_L=r["lag_L"], lag_Kgamma=lg))
    by = {x["name"]: x for x in per_run}
    return dict(
        per_run=per_run,
        slip_E_measK=gm_stats(r_meas),
        slip_E_Kgamma=gm_stats(r_kg),
        lag_L_Kgamma=gm_stats(r_kg_lag),
        dC_10_30_meas=by["dC_H10"]["slip_E"] / by["dC_H30"]["slip_E"],
        dC_10_30_Kgamma=by["dC_H10"]["slip_Kgamma"] / by["dC_H30"]["slip_Kgamma"],
        dC_10_30_measK=by["dC_H10"]["slip_measK"] / by["dC_H30"]["slip_measK"],
    )


def score_spread_factor():
    cg = json.load(open(os.path.join(ROOT, "results/cycle_giveback.json")))
    runs = cg["runs"] if isinstance(cg, dict) else cg
    sharp, spread = [], []
    for r in runs:
        if r.get("E_loc", 0) <= 0.05:
            continue
        p = os.path.join(RUNS, r["name"])
        if not os.path.exists(p + ".phase"):
            continue
        rs, _, _, _ = gt_rise(p)
        if rs <= 7:
            sharp.append(r)
        elif rs >= 11:
            spread.append(r)
    return dict(
        n_sharp=len(sharp),
        n_spread=len(spread),
        sharp_E_run_over_Eloc=float(np.median([r["E"] / r["E_loc"] for r in sharp])) if sharp else None,
        sharp_E_agg_over_Eloc=float(np.median([r["E_agg"] / r["E_loc"] for r in sharp])) if sharp else None,
        spread_E_run_over_Eloc=float(np.median([r["E"] / r["E_loc"] for r in spread])) if spread else None,
        spread_E_agg_over_Eloc=float(np.median([r["E_agg"] / r["E_loc"] for r in spread])) if spread else None,
    )


def main():
    pred = json.load(open(os.path.join(ROOT, "results/note47_predictions.json")))
    d47 = score_depth47(pred)
    res = dict(
        depth47_blind=d47,
        depth47_posthoc_Kfl=score_depth47_posthoc(d47),
        corpus_depth=score_corpus_depth(),
        drop39_exact=score_drop39(),
        xstar47_blind=score_xstar47(pred),
        repo_landings=score_all_repo_landings(),
        spread_factor=score_spread_factor(),
    )

    print("=== 1. PRE-REGISTERED BLIND TEST: CONSTANT #4 (runs/depth47) ===")
    d47 = res["depth47_blind"]
    print("cfg     G   muw   mu    H    H0  | slip_E  ode_pred  ratio | lag_L   lag_ode  lag_v8")
    for r in d47["runs"]:
        print(f"{r['name']:7s} {r['G']:3.1f} {r['muw']:4.2f} {r['mu']:4.2f} {r['H']:4.1f} {r['H0']:4.1f} | "
              f"{r['slip_E']:6.3f}   {r['slip_pred']:6.3f}   ×{r['slip_pred']/r['slip_E']:.2f} | "
              f"{r['lag_L']:6.3f}   {r['lag_ode']:6.3f}   {r['lag_v8']:6.3f}")
    re = d47["ratios_slip_E"]
    rl = d47["ratios_lag_L"]
    print(f"  slip_E ratios H10/H30: A={re['A_10_30']:.3f}, B={re['B_10_30']:.3f} (B-A={re['B_minus_A']:+.3f}), "
          f"C={re['C_10_30']:.3f} (C-A={re['C_minus_A']:+.3f}) | H50/H30: A={re['A_50_30']:.3f}, B={re['B_50_30']:.3f}")
    print(f"  lag_L  ratios H10/H30: A={rl['A_10_30']:.3f}, B={rl['B_10_30']:.3f} (B-A={rl['B_minus_A']:+.3f}), "
          f"C={rl['C_10_30']:.3f} (C-A={rl['C_minus_A']:+.3f}) | H50/H30: A={rl['A_50_30']:.3f}, B={rl['B_50_30']:.3f}")
    acc = d47["accuracy"]
    print(f"  Accuracy: slip_E ODE med×{acc['slip_E_ode']['median']:.2f} rms×{acc['slip_E_ode']['rms']:.2f} | "
          f"lag_L ODE med×{acc['lag_L_ode']['median']:.2f} rms×{acc['lag_L_ode']['rms']:.2f} vs "
          f"v8 med×{acc['lag_L_v8']['median']:.2f} rms×{acc['lag_L_v8']['rms']:.2f}")
    print("  Criteria (P1-P4):", d47["criteria"])

    print("\n=== 2. FULL CORPUS (139 RUNS + BLIND6) ===")
    for k, v in res["corpus_depth"].items():
        fmt = lambda s: f"×{s['median']:.2f}/×{s['rms']:.2f}"
        print(f"  {k:22s}: all139={fmt(v['all139'])} | 2D={fmt(v['d2'])} | 3D={fmt(v['d3'])} | big80={fmt(v['big80'])} | blind6={fmt(v['blind6'])}")

    print("\n=== 3. DROP39 EXACT-IMPACT RE-ANALYSIS & EMT RATIO ===")
    dr = res["drop39_exact"]
    for d in ("2D", "3D"):
        f = dr["fits"][d]
        print(f"  {d} (phi={f['phi_mean']:.3f}): t_top={f['t_top']['slope']:.2f}x{f['t_top']['intercept']:+.4f} "
              f"| t_00={f['t_00']['slope']:.2f}x{f['t_00']['intercept']:+.4f} "
              f"| t_vmax={f['t_vmax']['slope']:.2f}x{f['t_vmax']['intercept']:+.4f}")
    print(f"  c_2D/sqrt(kn) = {dr['c2d_over_sqrtkn']:.3f}, EMT sqrt(69/40) = {dr['emt_ratio']:.4f}")

    print("\n=== 4. PRE-REGISTERED BLIND TEST: CONSTANT #5 (runs/xstar47 + xstar47_3d) ===")
    x47 = res["xstar47_blind"]
    print("name            dim  G    X     X*   | rise  peak   meas    ours    v8    h2h")
    for r in x47["runs"]:
        print(f"{r['name']:15s} {r['dim']}D  {r['G']:3.1f} {r['X']:5.3f} {r['Xstar_ours']:5.3f} | "
              f"{r['rise']:4.1f}  ×{r['peak']:4.1f}  {r['regime']:7s} {r['pred_ours']:7s} {r['pred_v8']:6s} "
              f"{'YES' if r['head_to_head'] else ''}")
    print("  Overall:", x47["overall"], "| Head-to-head:", x47["head_to_head"])
    print("  Criteria (P5-P6):", x47["criteria"])

    print("\n=== 5. FULL REPO LANDINGS (1.8 <= G <= 4.0, kn >= 1e5, clear runs) ===")
    for k in ("all", "d2", "d3", "gamma_ne_3"):
        t = res["repo_landings"][k]
        print(f"  {k:12s}: ours {t['ours']}/{t['n']} ({t['ours_pct']}%)  vs  v8 {t['v8']}/{t['n']} ({t['v8_pct']}%)")

    print("\n=== 6. SPREAD FACTOR (cycle_giveback.json) ===")
    print(" ", res["spread_factor"])

    out_path = os.path.join(ROOT, "results/depth_and_xstar.json")
    json.dump(res, open(out_path, "w"), indent=1, default=float)
    print("\nWrote", out_path)


if __name__ == "__main__":
    main()
