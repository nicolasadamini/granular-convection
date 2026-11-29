#!/usr/bin/env python3
"""Note 51: Testing Piece #5 of Law v8 — (A) zero-parameter Floquet landing threshold
2*H*omega/c_D = dphi_crit(Gamma) vs empirical X_0(D)/(Gamma - 1), and (B) Period-2
alternating-flight mechanism for the spread-landing give-back drop (E_high -> 0, f = 1/2).

Reads pre-registered predictions from results/note51_predictions.json and scores:
  1. Pre-registration causal knockouts (runs/ko51_xstar: e = 0.1, 0.95; Gamma = 4.0)
  2. Blind Part A (runs/xstar51, runs/xstar51_3d): 5 head-to-head low-Gamma discriminators
     + 2 controls + 3D e = 0.1 restitution invariance
  3. Blind Part B (runs/xstar51, runs/xstar51_3d): 3 controlled kn-only pairs (fixed H, G, w, mu, muw)
     measuring E_high / E_low, r_rise, E_true = 1 - |drift|/lag_L, and drift RMSE
  4. Full-repo landing classification (431+ clear standard runs)
  5. Coherent full-corpus score (139 runs + blind6) for every coherent model variant

Writes results/xstar_floquet_and_p2.json.
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cycle_giveback as cg
import depth_and_xstar as dx
import depth_gamma_and_3dkappa as d49
import giveback_overburden as g50
import lagrangian
from gamma_threshold import rise as gt_rise
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = g50.runs_root()
C2D_OVER_SQRTKN = 0.629
EMT_RATIO = math.sqrt(69.0 / 40.0)


def land_phi(G, phi0):
    ps = np.linspace(phi0 + 1e-3, phi0 + 6.0 * math.pi, 6000)
    fs = np.sin(ps) - math.sin(phi0) - math.cos(phi0) * (ps - phi0) + 0.5 * (ps - phi0) ** 2 / G
    idx = np.where(fs > 0)[0]
    if len(idx) == 0:
        return None
    i = int(idx[0])
    a, b = float(ps[max(i - 1, 0)]), float(ps[i])
    for _ in range(40):
        m = 0.5 * (a + b)
        dt = m - phi0
        if math.sin(m) - math.sin(phi0) - math.cos(phi0) * dt + 0.5 * dt * dt / G > 0:
            b = m
        else:
            a = m
    return 0.5 * (a + b)


_DC_CACHE = {}


def dphi_crit(G):
    key = round(float(G), 4)
    if key in _DC_CACHE:
        return _DC_CACHE[key]
    p_to = math.asin(1.0 / G)
    eps = 1e-4
    dc = 0.0
    for dp in np.linspace(0.005, 1.8, 600):
        p1 = land_phi(G, p_to + dp)
        p2 = land_phi(G, p_to + dp + eps)
        if p1 is None or p2 is None:
            break
        if abs((p2 - p1) / eps) >= 1.0:
            dc = float(dp)
            break
    _DC_CACHE[key] = dc
    return dc


def xstar_floquet(G, dim=2):
    dc = dphi_crit(G)
    x2 = C2D_OVER_SQRTKN * dc / 2.0
    return x2 if dim == 2 else x2 / EMT_RATIO


def xstar_note47(G, dim=2):
    x0 = 0.247 if dim == 2 else 0.188
    return x0 / (G - 1.0)


def classify_rise(rs):
    return "sharp" if rs <= 7 else ("spread" if rs >= 11 else "between")


def strobe_periodicity(pre):
    if not os.path.exists(pre + ".strobe"):
        return None
    m = load_meta(pre)
    dim = int(m.get("dim", 2))
    N = int(m["N"]) + (1 if m.get("D", 0) > 0 else 0)
    stride = (3 if dim == 3 else 2) * N + 1
    raw = np.fromfile(pre + ".strobe", dtype=np.float32)
    nfr = len(raw) // stride
    if nfr < 20:
        return None
    fr = raw[: nfr * stride].reshape(nfr, stride)
    y = fr[:, (3 if dim == 3 else 2) :: (3 if dim == 3 else 2)]
    c = y.mean(axis=1)[nfr // 2 :]
    sd = float(np.std(c))
    ac1 = float(np.corrcoef(c[:-1], c[1:])[0, 1]) if sd > 1e-6 else 0.0
    ac2 = float(np.corrcoef(c[:-2], c[2:])[0, 1]) if sd > 1e-6 else 0.0
    return dict(nfr=nfr, sd_com=sd, ac1=ac1, ac2=ac2)


def score_ko51():
    ko_dir = os.path.join(RUNS, "ko51_xstar")
    if not os.path.isdir(ko_dir):
        return []
    rows = []
    for f in sorted(glob.glob(os.path.join(ko_dir, "*.phase"))):
        pre = f[:-6]
        m = load_meta(pre)
        ph = load_phase(pre, m)
        H = float(2.0 * (ph["com"][:, 0] / ph["cnt"][:, 0]).min())
        X = H * m["omega"] / math.sqrt(m["kn"])
        rs, k0, kp, pk = gt_rise(pre)
        sp = strobe_periodicity(pre)
        rows.append(dict(
            name=os.path.basename(pre), G=m["Gamma"], e=m["e"], H=H, X=X,
            Xstar_n47=xstar_note47(m["Gamma"], 2), Xstar_fl=xstar_floquet(m["Gamma"], 2),
            rise=int(rs), pk=float(pk), regime=classify_rise(rs),
            strobe=sp,
        ))
    return rows


def score_partA(pred):
    rows = []
    h2h_fl = h2h_n47 = h2h_clear = 0
    ctrl_ok_fl = ctrl_ok_n47 = 0
    p2_pass = False
    for item in pred["partA_xstar_runs"]:
        seed_rows = []
        for seed in item["seeds"]:
            pre = os.path.join(RUNS, item["dir"], f"{item['id']}_s{seed}")
            m = load_meta(pre)
            ph = load_phase(pre, m)
            H = float(2.0 * (ph["com"][:, 0] / ph["cnt"][:, 0]).min())
            X = H * m["omega"] / math.sqrt(m["kn"])
            rs, k0, kp, pk = gt_rise(pre)
            sp = strobe_periodicity(pre)
            seed_rows.append(dict(seed=seed, H=H, X=X, rise=int(rs), pk=float(pk),
                                  regime=classify_rise(rs), strobe=sp))
        H_m = float(np.mean([s["H"] for s in seed_rows]))
        X_m = float(np.mean([s["X"] for s in seed_rows]))
        rs_m = float(np.mean([s["rise"] for s in seed_rows]))
        pk_m = float(np.mean([s["pk"] for s in seed_rows]))
        reg = "sharp" if rs_m <= 7.5 else ("spread" if rs_m >= 10.5 else "between")
        xf = xstar_floquet(item["Gamma"], item["dim"])
        xn = xstar_note47(item["Gamma"], item["dim"])
        pf = item["pred_floquet"]
        pn = item["pred_note47"]
        ok_fl = (pf == reg) if reg != "between" else None
        ok_n47 = (pn == reg) if reg != "between" else None
        if item["role"].startswith("head_to_head") and reg != "between":
            h2h_clear += 1
            h2h_fl += int(ok_fl)
            h2h_n47 += int(ok_n47)
        if item["role"].startswith("control"):
            ctrl_ok_fl += int(bool(ok_fl))
            ctrl_ok_n47 += int(bool(ok_n47))
        if item["id"] == "f3_G30_e01_sp":
            p2_pass = (reg == "spread")
        rows.append(dict(
            id=item["id"], dim=item["dim"], G=item["Gamma"], om=item["omega"], kn=item["kn"], e=item["e"],
            role=item["role"], H=H_m, X=X_m, Xstar_fl=xf, Xstar_n47=xn,
            rise=rs_m, pk=pk_m, regime=reg, pred_fl=pf, pred_n47=pn,
            ok_fl=ok_fl, ok_n47=ok_n47, seeds=seed_rows,
        ))
    return dict(
        runs=rows,
        h2h=dict(clear=h2h_clear, floquet=h2h_fl, note47=h2h_n47),
        controls=dict(floquet=ctrl_ok_fl, note47=ctrl_ok_n47, total=2),
        P1_winner=("floquet" if h2h_fl >= 4 and ctrl_ok_fl == 2 else
                   ("note47" if h2h_n47 >= 4 and ctrl_ok_n47 == 2 else "inconclusive")),
        P1_pass=bool((h2h_fl >= 4 and ctrl_ok_fl == 2) or (h2h_n47 >= 4 and ctrl_ok_n47 == 2)),
        P2_3d_restitution_invariance=p2_pass,
    )


def score_partB(pred):
    pairs_out = []
    p3_all = True
    p4_drop_lagL_all = True
    p4_drop_agg_all = True
    p4_drift_up_all = True
    lr_f1, lr_f75, lr_f50, lr_f0 = [], [], [], []
    for item in pred["partB_giveback_pairs"]:
        pair_res = dict(pair_id=item["pair_id"], dim=item["dim"], G=item["Gamma"], om=item["omega"])
        for tag, kn in [("stiff", item["kn_stiff"]), ("soft", item["kn_soft"])]:
            s_list = []
            for seed in item["seeds"]:
                pre = os.path.join(RUNS, item["dir"], f"{item['pair_id']}_{tag}_s{seed}")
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
                lag_c_mean = float(np.mean(np.abs(lc[:, 0])))
                drift_mean = float(np.abs(o["drift_tracked"]))
                drift_L_mean = float(np.abs(o["drift_L"]))
                E_agg = float(c["E_agg"])
                E_true_lagL = float(1.0 - drift_L_mean / max(abs(o["lag_L"]), 1e-9))
                E_tracked_lagL = float(1.0 - drift_mean / max(abs(o["lag_L"]), 1e-9))
                s_list.append(dict(
                    seed=seed, H=float(o["H"]), X=float(o["H"] * m["omega"] / math.sqrt(kn)),
                    rise=int(rs), pk=float(pk), regime=classify_rise(rs),
                    drift=drift_mean, drift_L=drift_L_mean, lag_L=float(abs(o["lag_L"])), lag_c=lag_c_mean,
                    E_L=float(o["E_L"]), E_agg=E_agg, E_true_lagL=E_true_lagL, E_tracked_lagL=E_tracked_lagL,
                    E_low=E_lo, E_high=E_hi, hi_lo_ratio=E_hi / max(E_lo, 1e-6),
                    r_rise=c["r_rise"], cv_rise=cv_r, w_high=w_hi, skip=float(c["skip"]),
                ))
            agg = {k: float(np.mean([s[k] for s in s_list])) for k in
                   ["H", "X", "rise", "pk", "drift", "drift_L", "lag_L", "lag_c", "E_L", "E_agg",
                    "E_true_lagL", "E_tracked_lagL", "E_low", "E_high", "hi_lo_ratio", "r_rise", "cv_rise", "w_high", "skip"]}
            agg["regime"] = "sharp" if agg["rise"] <= 7.5 else ("spread" if agg["rise"] >= 10.5 else "between")
            agg["seeds"] = s_list
            pair_res[tag] = agg

        H_m = 0.5 * (pair_res["stiff"]["H"] + pair_res["soft"]["H"])
        L_pred = g50.lag_ode_49(item["dim"], item["Gamma"], item["omega"], item["muw"], item["mu"], H_m, use_n06=True)
        E50_pred = g50.E_n50(0.5 * H_m, H_m, L_pred, item["muw"], item["mu"])
        d_f1 = L_pred * (1.0 - E50_pred)
        d_f75 = L_pred * (1.0 - 0.75 * E50_pred)
        d_f50 = L_pred * (1.0 - 0.50 * E50_pred)
        d_f0 = L_pred
        d_soft = pair_res["soft"]["drift"]
        d_stiff = pair_res["stiff"]["drift"]
        lr_f1.append(math.log(d_f1 / d_soft))
        lr_f75.append(math.log(d_f75 / d_soft))
        lr_f50.append(math.log(d_f50 / d_soft))
        lr_f0.append(math.log(d_f0 / d_soft))

        E_agg_ratio = pair_res["soft"]["E_agg"] / max(pair_res["stiff"]["E_agg"], 1e-6)
        E_lagL_ratio = pair_res["soft"]["E_true_lagL"] / max(pair_res["stiff"]["E_true_lagL"], 1e-6)
        E_ode_stiff = 1.0 - d_stiff / L_pred
        E_ode_soft = 1.0 - d_soft / L_pred
        E_ode_ratio = E_ode_soft / max(E_ode_stiff, 1e-6)

        pair_res["model"] = dict(
            H_mean=H_m, L_ode=L_pred, E_n50=E50_pred,
            d_f1=d_f1, d_f75=d_f75, d_f50=d_f50, d_f0=d_f0,
            drift_ratio_soft_over_stiff=d_soft / max(d_stiff, 1e-6),
            E_agg_ratio=E_agg_ratio, E_lagL_ratio=E_lagL_ratio,
            E_ode_stiff=E_ode_stiff, E_ode_soft=E_ode_soft, E_ode_ratio=E_ode_ratio,
        )
        p3_pair = (
            pair_res["soft"]["hi_lo_ratio"] <= 0.25
            and pair_res["soft"]["r_rise"] <= -0.40
            and pair_res["stiff"]["hi_lo_ratio"] >= 0.40
        )
        p3_all = p3_all and p3_pair
        p4_drop_lagL_all = p4_drop_lagL_all and (E_lagL_ratio <= 0.75)
        p4_drop_agg_all = p4_drop_agg_all and (E_agg_ratio <= 0.75)
        p4_drift_up_all = p4_drift_up_all and (d_soft > d_stiff)
        pair_res["P3_pair"] = p3_pair
        pairs_out.append(pair_res)

    rmse_f1 = math.exp(math.sqrt(np.mean(np.square(lr_f1))))
    rmse_f75 = math.exp(math.sqrt(np.mean(np.square(lr_f75))))
    rmse_f50 = math.exp(math.sqrt(np.mean(np.square(lr_f50))))
    rmse_f0 = math.exp(math.sqrt(np.mean(np.square(lr_f0))))
    return dict(
        pairs=pairs_out,
        soft_drift_rms=dict(f100=rmse_f1, f075=rmse_f75, f050=rmse_f50, f000=rmse_f0),
        P3_p2_high_flight_collapse=p3_all,
        P4_spread_giveback_drop_prereg_lagL=bool(p4_drop_lagL_all and p4_drift_up_all and rmse_f50 < rmse_f1),
        P4_spread_giveback_drop_per_cycle_Eagg=bool(p4_drop_agg_all and p4_drift_up_all and rmse_f50 < rmse_f1),
        P4_details=dict(E_lagL_drop_all=p4_drop_lagL_all, E_agg_drop_all=p4_drop_agg_all,
                        drift_up_all=p4_drift_up_all, f50_beats_f1=bool(rmse_f50 < rmse_f1),
                        f000_beats_f50_on_soft_pairs=bool(rmse_f0 < rmse_f50)),
    )


# Frozen Note 51 run-directory scope so future batches (note 52+) do not alter Note 51's 450-run count.
NOTE51_RUN_DIRS = (
    "b37", "base", "base2", "bi37", "blind", "blind2", "blind3", "blind4", "blind5", "blind6",
    "cap", "causal", "cyl", "d3", "depth", "depth47", "depth49", "depth49_3d", "depth_w3",
    "ex43", "finestop", "gb3d", "gb48", "gb48_3d", "gb50", "gb50_3d", "gx40", "intruder",
    "intruder_stiff", "kick", "knockout", "ko46_pre", "ko47_g25", "ko47_h10", "ko47_lid",
    "ko48_land", "ko50_gb", "ko51_xstar", "lagr2d", "lagr3d", "lagr_k5", "landmap2d",
    "landmap3d", "landmap_kn", "lt37", "muwH", "mw", "numerics", "q36", "quick", "rot",
    "rough", "rw46", "rw46_3d", "seeds", "seeds2d", "smallA", "stiff", "stress", "sweep",
    "tilt", "v36", "wallc", "width", "width2d", "xstar47", "xstar47_3d", "xstar51", "xstar51_3d",
)


def score_all_repo_landings():
    rows = []
    phase_files = []
    for d in NOTE51_RUN_DIRS:
        phase_files.extend(sorted(glob.glob(os.path.join(RUNS, d, "*.phase"))))
    for f in phase_files:
        p = f[:-6]
        try:
            m = load_meta(p)
        except Exception:
            continue
        if m.get("periodic", 0) or m.get("drop", 0) > 0 or m.get("tilt", 0) or m.get("rwall", 0) or m.get("Ifac", 1) != 1:
            continue
        G = m.get("Gamma", 0); kn = m.get("kn", 0); om = m.get("omega", 0)
        if not (1.45 <= G <= 5.0) or kn < 7e4 or m.get("W", 20) < 12:
            continue
        if m.get("muw", 0.5) < 0.35 or m.get("mu", 0.5) < 0.35:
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
        if 8 <= rs <= 10:
            continue
        dim = int(m.get("dim", 2))
        X = H * om / math.sqrt(kn)
        reg = "spread" if rs >= 11 else "sharp"
        rows.append(dict(
            name=os.path.relpath(p, RUNS), dim=dim, G=G, X=X, rise=int(rs), reg=reg,
            ok_n47=((X > xstar_note47(G, dim)) == (reg == "spread")),
            ok_fl=((X > xstar_floquet(G, dim)) == (reg == "spread")),
            ok_v8=((X > (0.12 if dim == 2 else 0.09)) == (reg == "spread")),
        ))

    def tally(sub):
        n = len(sub)
        return dict(
            n=n,
            note47=sum(r["ok_n47"] for r in sub),
            note47_pct=round(100.0 * sum(r["ok_n47"] for r in sub) / max(n, 1), 1),
            floquet=sum(r["ok_fl"] for r in sub),
            floquet_pct=round(100.0 * sum(r["ok_fl"] for r in sub) / max(n, 1), 1),
            v8=sum(r["ok_v8"] for r in sub),
            v8_pct=round(100.0 * sum(r["ok_v8"] for r in sub) / max(n, 1), 1),
        )

    return dict(
        all=tally(rows),
        d2=tally([r for r in rows if r["dim"] == 2]),
        d3=tally([r for r in rows if r["dim"] == 3]),
        gamma_ne_3=tally([r for r in rows if abs(r["G"] - 3.0) > 0.05]),
        low_gamma=tally([r for r in rows if r["G"] <= 1.85]),
    )


def score_corpus_coherent():
    lv = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))
    import giveback_l0 as gb

    configs = [
        ("law_v8",           None,   None),
        ("n50_n47_f100",     "n47",  1.00),
        ("n50_n47_f075",     "n47",  0.75),
        ("n50_n47_f050",     "n47",  0.50),
        ("n50_n47_f000",     "n47",  0.00),
        ("n50_fl_f075",      "fl",   0.75),
        ("n50_fl_f050",      "fl",   0.50),
        ("n50_fl_f000",      "fl",   0.00),
    ]
    out = {}
    for name, xmode, fsp in configs:
        ea, e2, e3, eb05, eb15, esp, eb6 = [], [], [], [], [], [], []
        for r in lv:
            G, om, mw, H, kn, dim = r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"]
            if xmode is None:
                pred = abs(r["v8"])
                is_sp = (H * om / math.sqrt(kn)) > (0.12 if dim == 2 else 0.09)
            else:
                L = g50.lag_ode_49(dim, G, om, mw, 0.5, H, use_n06=True)
                E = g50.E_n50(0.5 * H, H, L, mw, 0.5)
                X = H * om / math.sqrt(kn)
                Xs = xstar_note47(G, dim) if xmode == "n47" else xstar_floquet(G, dim)
                w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
                pred = L * (1.0 - ((1.0 - w) + fsp * w) * E)
                is_sp = X > Xs
            rat = pred / abs(r["drift"])
            ea.append(rat)
            (e2 if dim == 2 else e3).append(rat)
            if abs(r["drift"]) >= 0.05:
                eb05.append(rat)
                if is_sp:
                    esp.append(rat)
            if abs(r["drift"]) >= 0.15:
                eb15.append(rat)
        for r in b6:
            G, om, mw, H, kn, dim = r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"], r["dim"]
            if xmode is None:
                pred = abs(r["v8_at_H"])
            else:
                L = g50.lag_ode_49(dim, G, om, mw, 0.5, H, use_n06=True)
                E = g50.E_n50(0.5 * H, H, L, mw, 0.5)
                X = H * om / math.sqrt(kn)
                Xs = xstar_note47(G, dim) if xmode == "n47" else xstar_floquet(G, dim)
                w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
                pred = L * (1.0 - ((1.0 - w) + fsp * w) * E)
            eb6.append(pred / abs(r["drift"]))
        out[name] = dict(
            all139=gb.gm_stats(ea), d2=gb.gm_stats(e2), d3=gb.gm_stats(e3),
            big05=gb.gm_stats(eb05), big15=gb.gm_stats(eb15),
            spread05=gb.gm_stats(esp), blind6=gb.gm_stats(eb6),
        )
    return out


def main():
    pred = json.load(open(os.path.join(ROOT, "results/note51_predictions.json")))
    ko = score_ko51()
    partA = score_partA(pred)
    partB = score_partB(pred)
    repo = score_all_repo_landings()
    corp = score_corpus_coherent()

    print("=" * 98)
    print("PART A: BLIND X*(Gamma, D) DISCRIMINATOR (Floquet zero-fit vs Note 47 1/(G-1))")
    print("=" * 98)
    print(f"{'id':15s} D  G   e    H     X   | Fl*   N47*  | rise  pk   meas    | Fl    N47   role")
    for r in partA["runs"]:
        print(f"{r['id']:15s} {r['dim']} {r['G']:3.1f} {r['e']:4.2f} {r['H']:4.1f} {r['X']:.3f} | {r['Xstar_fl']:.3f} {r['Xstar_n47']:.3f} | {r['rise']:4.1f} {r['pk']:4.1f} {r['regime']:7s} | {r['pred_fl']:6s} {r['pred_n47']:6s} {r['role']}")
    print("Head-to-head:", partA["h2h"], "| Controls:", partA["controls"],
          "| P1_pass:", partA["P1_pass"], "(winner:", partA["P1_winner"] + ")",
          "| P2 (3D e=0.1):", partA["P2_3d_restitution_invariance"])

    print("\n" + "=" * 98)
    print("PART B: CONTROLLED kn-ONLY GIVE-BACK PAIRS (both pre-registered E_L and per-cycle E_agg)")
    print("=" * 98)
    for p in partB["pairs"]:
        st, so, md = p["stiff"], p["soft"], p["model"]
        print(f"{p['pair_id']} ({p['dim']}D, G={p['G']}, w={p['om']}, H={md['H_mean']:.1f}, L_ode={md['L_ode']:.3f}, E50={md['E_n50']:.3f}):")
        print(f"  stiff (X={st['X']:.3f}, rise={st['rise']:4.1f} {st['regime']:6s}): drift={st['drift']:.3f} lag_L={st['lag_L']:.3f} lag_c={st['lag_c']:.3f} | E_L={st['E_L']:.3f} E_agg={st['E_agg']:.3f} | E_lo={st['E_low']:.2f} E_hi={st['E_high']:.2f} (hi/lo={st['hi_lo_ratio']:.2f}) r_rise={st['r_rise']:+.2f}")
        print(f"  soft  (X={so['X']:.3f}, rise={so['rise']:4.1f} {so['regime']:6s}): drift={so['drift']:.3f} lag_L={so['lag_L']:.3f} lag_c={so['lag_c']:.3f} | E_L={so['E_L']:.3f} E_agg={so['E_agg']:.3f} | E_lo={so['E_low']:.2f} E_hi={so['E_high']:.2f} (hi/lo={so['hi_lo_ratio']:.2f}) r_rise={so['r_rise']:+.2f}")
        print(f"  drift soft/stiff={md['drift_ratio_soft_over_stiff']:.2f}  E_L soft/stiff={md['E_lagL_ratio']:.2f}  E_agg soft/stiff={md['E_agg_ratio']:.2f} | pred d(f1/f75/f50/f0)={md['d_f1']:.3f}/{md['d_f75']:.3f}/{md['d_f50']:.3f}/{md['d_f0']:.3f} vs meas {so['drift']:.3f}")
    print("Soft drift RMS (f=1.00 / 0.75 / 0.50 / 0.00):", {k: round(v, 3) for k, v in partB["soft_drift_rms"].items()})
    print("P3 (P2 high-flight collapse):", partB["P3_p2_high_flight_collapse"],
          "| P4 (prereg lag_L / per-cycle E_agg):",
          partB["P4_spread_giveback_drop_prereg_lagL"], "/", partB["P4_spread_giveback_drop_per_cycle_Eagg"],
          partB["P4_details"])

    print("\n" + "=" * 98)
    print("FULL-REPO LANDINGS (including blind xstar51)")
    print("=" * 98)
    for k, v in repo.items():
        print(f"  {k:12s} (n={v['n']:3d}): Note47 {v['note47']:3d} ({v['note47_pct']:4.1f}%) | Floquet {v['floquet']:3d} ({v['floquet_pct']:4.1f}%) | Law v8 {v['v8']:3d} ({v['v8_pct']:4.1f}%)")

    print("\n" + "=" * 98)
    print("COHERENT CORPUS SCORES (139 runs + blind6)")
    print("=" * 98)
    for k, v in corp.items():
        print(f"  {k:14s}: all={v['all139']['rms']:.2f} 2D={v['d2']['rms']:.2f} 3D={v['d3']['rms']:.2f} >=05({v['big05']['n']})={v['big05']['rms']:.2f} >=15({v['big15']['n']})={v['big15']['rms']:.2f} sp05({v['spread05']['n']})={v['spread05']['rms']:.2f} b6({v['blind6']['n']})={v['blind6']['rms']:.2f}")

    out = dict(ko51_xstar=ko, partA=partA, partB=partB, repo_landings=repo, corpus=corp)
    json.dump(out, open(os.path.join(ROOT, "results/xstar_floquet_and_p2.json"), "w"), indent=2)
    print("\nWrote results/xstar_floquet_and_p2.json")


if __name__ == "__main__":
    main()
