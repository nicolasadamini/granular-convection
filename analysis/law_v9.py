#!/usr/bin/env python3
"""Law v9: complete 5-piece settings-only physical model of granular convection
in 2D and 3D, assembling all five pieces (Notes 46-68) with zero new fits:

  Piece 1 (Notes 18, 46, 53): exact inelastic bouncing-ball kinematics g(Gamma), v_imp(Gamma), gap_rb
  Piece 2 (Notes 46, 49):     2D/3D rolling-wedge wall-layer traction kappa(muw, mu, D)
  Piece 3 (Notes 47, 49, 53): wall-layer momentum ODE with K_fl(Gamma) + zero-parameter
                              on-plate elastic decompression slip Delta_L_el
  Piece 4 (Notes 48, 50):     overburden-weighted Janssen + flight cage-breaking give-back E(z)
  Piece 5 (Notes 62-68):      (5A) X*(Gamma, gap, D) from pure-gravity delayed-takeoff ballistic
                              fixed point colliding with takeoff (2.1 * phi_w = Delta_phi_clear_FP)
                              (5B) f = exp(-20.44 * dil_J4) with unified 3-parameter 2D/3D Janssen
                              dilation dil_J4 = 0.2174 * (v_imp^2 / H) / (1 + (L_D * muw / W)^2)

API:
  from law_v9 import predict_v9
  res = predict_v9(dim, Gamma, omega, muw, mu, H, W, kn)

CLI benchmark (writes results/law_v9_full_corpus.json):
  python3 analysis/law_v9.py
"""
import glob, json, math, os, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flight_lag as fl
import depth_and_xstar as dx
import depth_gamma_and_3dkappa as d49
import giveback_overburden as g50
import low_gamma_elastic_slip as lg53
import xstar_ballistic_fp_blind as x68
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n68")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

# Frozen Piece 5 constants (zero refit; from Notes 62, 67, 68)
B_DIL = 20.44
A_FREE = 0.2174
L_2D = 62.0
L_3D = 36.5
DSTOP_0 = 57.0
DSTOP_C = 55.0
DSTOP_G0 = 2.0
COLLISION_FACTOR = 2.1
W_TRANS = 0.05

# Cache ballistic fixed point by (round(G,4), round(gap_rb,4)) for fast corpus scoring
_FP_CACHE = {}


def ballistic_fp_cached(G, gap_rb):
    key = (round(float(G), 4), round(float(gap_rb), 4))
    if key not in _FP_CACHE:
        _FP_CACHE[key] = x68.solve_ballistic_fp(key[0], key[1])
    return _FP_CACHE[key]


def dil_J4(dim, W, muw, v_imp, H):
    """Note 67 unified 3-parameter 2D/3D Janssen spread dilation."""
    L_D = L_2D if int(dim) == 2 else L_3D
    return float(A_FREE * (v_imp * v_imp / H) / (1.0 + (L_D * muw / max(W, 1e-6)) ** 2))


def predict_v9(dim, Gamma, omega, muw, mu, H, W, kn):
    """Settings-only Law v9 prediction assembling all five physical pieces (Notes 46-68).

    Parameters
    ----------
    dim   : int (2 or 3)
    Gamma : float (dimensionless peak plate acceleration A * omega^2 / g)
    omega : float (angular frequency in sqrt(g / d))
    muw   : float (wall-grain friction coefficient)
    mu    : float (grain-grain friction coefficient)
    H     : float (settled bed height in grain diameters d)
    W     : float (container width between frictional side walls in d)
    kn    : float (normal spring stiffness in m * g / d)
    """
    dim = int(dim)
    G, om, mw, mu_g, H, W, kn = float(Gamma), float(omega), float(muw), float(mu), float(H), float(W), float(kn)
    A = G / (om * om)

    # Pieces 1-4 + Note 53 low-Gamma elastic decompression slip
    p53 = lg53.predict_n53(dim, G, om, mw, mu_g, H, kn)
    L_fl = float(p53["L_fl"])
    dL_el = float(p53["dL_el"])
    L = float(p53["L53"])
    E_sharp = float(p53["E53"])
    phi_w = float(p53["phi_w"])

    # Piece 5A: X*(Gamma, gap, D) from pure-gravity delayed-takeoff ballistic fixed point (Note 68)
    v_imp = float(lg53.v_imp_norm(G) * A * om)
    gap_rb = float(x68.rb_gap_over_A(G) * A) if G > 1.0 else 0.0
    if G > 1.0:
        phiL_fp, phiT_fp, cl_fp_deg, pw_star_fp = ballistic_fp_cached(G, gap_rb)
    else:
        phiL_fp, phiT_fp, cl_fp_deg, pw_star_fp = 0.0, 0.0, 360.0, 10.0
    xr_fp = phi_w / max(pw_star_fp, 1e-9)
    w_spread = 1.0 / (1.0 + math.exp(min(50.0, -(xr_fp - 1.0) / W_TRANS)))

    # Piece 5B: spread give-back factor f = exp(-20.44 * dil_J4) (Notes 62, 67)
    dil_pred = dil_J4(dim, W, mw, v_imp, H)
    f_spread = math.exp(-B_DIL * dil_pred)
    f_eff = (1.0 - w_spread) + w_spread * f_spread
    E_eff = f_eff * E_sharp
    drift = L * (1.0 - E_eff)

    return dict(
        L_fl=L_fl, dL_el=dL_el, lag=L,
        E_sharp=E_sharp, E_eff=E_eff,
        v_imp=v_imp, gap_rb=gap_rb,
        phi_w=phi_w, pw_star_fp=pw_star_fp, cl_fp_deg=cl_fp_deg, xr_fp=xr_fp,
        w_spread=w_spread, dil=dil_pred, f_spread=f_spread, f_eff=f_eff,
        drift=drift,
        # Reference baselines from same inputs
        n53_drift=float(p53["d53"]),
        v8_drift=float(p53["dv8"]),
        v8_lag=float(p53["lv8"]),
    )


def gm_stats(ratios):
    return lg53.gm_stats(ratios) if ratios else None


def rms(vals):
    return float(np.sqrt(np.mean(np.square(vals)))) if vals else None


def score_corpus_139_and_blind6():
    lv = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))

    modes = ("law_v9", "note53_f075", "law_v8_fitted")
    out = {}
    for mode in modes:
        ea, e2, e3, esh, esp, elo, eb05, eb15, la, eb6 = ([] for _ in range(10))
        for r in lv:
            dim, G, om, mw = int(r["dim"]), float(r["G"]), float(r["om"]), float(r["mw"])
            H, kn = float(r["H"]), float(r["kn"])
            W = float(r.get("W", 20.0 if dim == 2 else 12.0))
            pr = predict_v9(dim, G, om, mw, 0.5, H, W, kn)
            if mode == "law_v9":
                pred, lpred = pr["drift"], pr["lag"]
            elif mode == "note53_f075":
                pred, lpred = pr["n53_drift"], pr["lag"]
            else:
                pred, lpred = abs(float(r["v8"])), abs(float(r["lag_v7"]))
            rat = pred / abs(float(r["drift"]))
            lrat = lpred / abs(float(r["lag"]))
            ea.append(rat)
            (e2 if dim == 2 else e3).append(rat)
            la.append(lrat)
            X = H * om / math.sqrt(kn)
            Xs = dx.xstar_law(G, dim)
            (esp if X > Xs else esh).append(rat)
            if G <= 2.35:
                elo.append(rat)
            if abs(float(r["drift"])) >= 0.05:
                eb05.append(rat)
            if abs(float(r["drift"])) >= 0.15:
                eb15.append(rat)

        for r in b6:
            dim, G, om, mw = int(r["dim"]), float(r["Gamma"]), float(r["omega"]), float(r["muw"])
            H, kn = float(r["H"]), float(r["kn"])
            W = float(r.get("W", 20.0 if dim == 2 else 12.0))
            mp = os.path.join(RUNS, "blind6", f"{r['name']}.meta")
            if os.path.exists(mp):
                mm = load_meta(mp[:-5])
                W = float(mm.get("W", mm.get("Lx", W)))
            pr = predict_v9(dim, G, om, mw, 0.5, H, W, kn)
            if mode == "law_v9":
                pred = pr["drift"]
            elif mode == "note53_f075":
                pred = pr["n53_drift"]
            else:
                pred = abs(float(r["v8_at_H"]))
            eb6.append(pred / abs(float(r["drift"])))

        out[mode] = dict(
            all139=gm_stats(ea),
            d2=gm_stats(e2),
            d3=gm_stats(e3),
            sharp=gm_stats(esh),
            spread=gm_stats(esp),
            lowG=gm_stats(elo),
            big05=gm_stats(eb05),
            big15=gm_stats(eb15),
            lag_139=gm_stats(la),
            blind6=gm_stats(eb6),
        )
    return out


def score_spread_suites_n62_to_n67():
    """Score Law v9 vs Note 65 / Note 53 / Law v8 on Notes 62-67, separating strictly:
       - in_sample_n62_n65: 67 pairs included in the Notes 51-65 fit of dil_J4 (descriptive)
       - blind_n67:         14 strict valid pairs out of sample for dil_J4 (Note 67 scored 0/5 strict)."""
    suite_files = [
        ("n62", "results/f_dilation_blind.json", True),
        ("n63", "results/dil_inertial_blind.json", True),
        ("n64", "results/dil_energy_blind.json", True),
        ("n65", "results/dil_width_muw_blind.json", True),
        ("n67", "results/dil_janssen_unified_blind.json", False),
    ]
    by_suite = {}
    ins = dict(d9=[], d65=[], dv=[], f9=[], f65=[], f75=[], fdil=[], dr9=[], dr53=[], dr8=[])
    oos = dict(d9=[], d65=[], dv=[], f9=[], f65=[], f75=[], fdil=[], dr9=[], dr53=[], dr8=[])

    for sname, relp, is_insample in suite_files:
        d = json.load(open(os.path.join(ROOT, relp)))
        runs_by = {r["name"]: r for r in d.get("runs", [])}
        sd_v9, sd_65, sd_v = [], [], []
        sf_v9, sf_65, sf_75, sf_dil = [], [], [], []
        sdr_v9, sdr_n53, sdr_v8 = [], [], []
        bucket = ins if is_insample else oos

        for p in d["pairs"]:
            valid_dil = p.get("valid_dil", p.get("valid", True))
            valid_f = p.get("valid_f", p.get("valid", True))
            if not valid_dil:
                continue
            sp_name = p["spread"]
            sp_run = runs_by.get(sp_name)
            mp = os.path.join(RUNS, sp_name.removeprefix("runs/") + ".meta")
            mm = load_meta(mp[:-5]) if os.path.exists(mp) else {}
            dim = int(p.get("dim", mm.get("dim", 2)))
            G = float(p.get("G", mm.get("Gamma", 2.6)))
            om = float(p.get("om", mm.get("omega", 2.0)))
            W = float(p.get("W", mm.get("W", mm.get("Lx", 20.0 if dim == 2 else 12.0))))
            mw = float(p.get("muw", mm.get("muw", 0.5)))
            mu_g = float(mm.get("mu", 0.5))
            kn = float(mm.get("kn", sp_run["kn"] if sp_run and "kn" in sp_run else 5e4))
            H = float(p["H"]) if "H" in p else float(sp_run["h"] / (1.0 + p["dil"]))
            A = G / (om * om)
            v_imp = float(p["v"]) if "v" in p else float(lg53.v_imp_norm(G) * A * om)
            dil_obs = float(p["dil"])

            pr = predict_v9(dim, G, om, mw, mu_g, H, W, kn)
            d_v9 = pr["dil"]
            d_65 = (0.0060 if dim == 2 else 0.0145) * (v_imp * v_imp / H) * max(0.0, W - 10.0)
            d_v = 0.0627 * (v_imp * v_imp / H)
            sd_v9.append(d_v9 - dil_obs); bucket["d9"].append(d_v9 - dil_obs)
            sd_65.append(d_65 - dil_obs); bucket["d65"].append(d_65 - dil_obs)
            sd_v.append(d_v - dil_obs);   bucket["dv"].append(d_v - dil_obs)

            if valid_f and p.get("f_obs") is not None and p["f_obs"] > 0:
                fo = float(p["f_obs"])
                e9 = math.log(pr["f_spread"] / fo)
                e65 = math.log(math.exp(-B_DIL * d_65) / fo)
                e75 = math.log(0.75 / fo)
                edl = math.log(math.exp(-B_DIL * dil_obs) / fo)
                sf_v9.append(e9);   bucket["f9"].append(e9)
                sf_65.append(e65);  bucket["f65"].append(e65)
                sf_75.append(e75);  bucket["f75"].append(e75)
                sf_dil.append(edl); bucket["fdil"].append(edl)

            if sp_run and "D_cy" in sp_run and sp_run["D_cy"] > 0.02 and mw > 0.0:
                dr_obs = float(sp_run["D_cy"])
                sdr_v9.append(pr["drift"] / dr_obs);      bucket["dr9"].append(pr["drift"] / dr_obs)
                sdr_n53.append(pr["n53_drift"] / dr_obs); bucket["dr53"].append(pr["n53_drift"] / dr_obs)
                sdr_v8.append(pr["v8_drift"] / dr_obs);   bucket["dr8"].append(pr["v8_drift"] / dr_obs)

        by_suite[sname] = dict(
            in_sample_for_dil_J4=is_insample,
            n_dil=len(sd_v9), n_f=len(sf_v9), n_drift=len(sdr_v9),
            dil_rms=dict(v9=rms(sd_v9), n65=rms(sd_65), n63=rms(sd_v)),
            f_rms_factor=dict(
                v9=math.exp(rms(sf_v9)) if sf_v9 else None,
                n65=math.exp(rms(sf_65)) if sf_65 else None,
                const075=math.exp(rms(sf_75)) if sf_75 else None,
                from_meas_dil=math.exp(rms(sf_dil)) if sf_dil else None,
            ),
            spread_drift=dict(
                v9=gm_stats(sdr_v9), n53=gm_stats(sdr_n53), v8=gm_stats(sdr_v8),
            ) if sdr_v9 else None,
        )

    def summarize(b):
        return dict(
            n_dil=len(b["d9"]), n_f=len(b["f9"]), n_drift=len(b["dr9"]),
            dil_rms=dict(v9=rms(b["d9"]), n65=rms(b["d65"]), n63=rms(b["dv"])),
            f_rms_factor=dict(
                v9=math.exp(rms(b["f9"])) if b["f9"] else None,
                n65=math.exp(rms(b["f65"])) if b["f65"] else None,
                const075=math.exp(rms(b["f75"])) if b["f75"] else None,
                from_meas_dil=math.exp(rms(b["fdil"])) if b["fdil"] else None,
            ),
            spread_drift=dict(
                v9=gm_stats(b["dr9"]), n53=gm_stats(b["dr53"]), v8=gm_stats(b["dr8"]),
            ) if b["dr9"] else None,
        )

    return dict(
        by_suite=by_suite,
        in_sample_n62_n65=summarize(ins),
        blind_n67=summarize(oos),
    )


def score_all_clear_landings():
    """Score X*_FP (Law v9) vs X*_47 (Law v8) across EVERY clear landing in runs/ (Notes 01-68)."""
    tot = ok_v9 = ok_47 = dis = v9_win = n47_win = 0
    tot_2d = ok_v9_2d = ok_47_2d = 0
    tot_3d = ok_v9_3d = ok_47_3d = 0
    for meta_p in sorted(Path(RUNS).rglob("*.meta")):
        base = str(meta_p)[:-5]
        if not os.path.exists(base + ".phase"):
            continue
        try:
            m = load_meta(base)
            G, om, kn = float(m["Gamma"]), float(m["omega"]), float(m["kn"])
            if G < 1.3 or G > 4.0:
                continue
            dim = int(m.get("dim", 3 if ("Ly" in m or "3d" in base.lower()) else 2))
            ph = load_phase(base, m)
            cnt = np.maximum(ph["cnt"][:, 0], 1e-9)
            H = float(2.0 * np.min(ph["com"][:, 0] / cnt))
            rb, _, _, _, _ = x68.rise_and_edges(base)
        except Exception:
            continue
        cls = "sharp" if rb <= 7 else ("spread" if rb >= 11 else "between")
        if cls == "between":
            continue
        A = G / (om * om)
        c_rat = 0.629 if dim == 2 else 0.629 / dx.EMT_RATIO
        phi_w = float(2.0 * H * om / (c_rat * math.sqrt(kn)))
        gap_rb = float(x68.rb_gap_over_A(G) * A)
        _, _, _, pw_v9 = ballistic_fp_cached(G, gap_rb)
        pw_47 = float(math.pi / (4.0 * (G - 1.0)))
        p9 = "spread" if phi_w > pw_v9 else "sharp"
        p47 = "spread" if phi_w > pw_47 else "sharp"
        tot += 1
        if p9 == cls: ok_v9 += 1
        if p47 == cls: ok_47 += 1
        if p9 != p47:
            dis += 1
            if p9 == cls: v9_win += 1
            if p47 == cls: n47_win += 1
        if dim == 2:
            tot_2d += 1
            if p9 == cls: ok_v9_2d += 1
            if p47 == cls: ok_47_2d += 1
        else:
            tot_3d += 1
            if p9 == cls: ok_v9_3d += 1
            if p47 == cls: ok_47_3d += 1

    return dict(
        all=dict(n=tot, ok_v9=ok_v9, acc_v9=ok_v9 / tot, ok_47=ok_47, acc_47=ok_47 / tot),
        d2=dict(n=tot_2d, ok_v9=ok_v9_2d, acc_v9=ok_v9_2d / tot_2d, ok_47=ok_47_2d, acc_47=ok_47_2d / tot_2d),
        d3=dict(n=tot_3d, ok_v9=ok_v9_3d, acc_v9=ok_v9_3d / tot_3d, ok_47=ok_47_3d, acc_47=ok_47_3d / tot_3d),
        disagreements=dict(n=dis, v9_wins=v9_win, n47_wins=n47_win, v9_frac=(v9_win / dis) if dis else None),
    )


def score_giveback_bands():
    gbp = json.load(open(os.path.join(ROOT, "results/giveback_profile.json")))
    out = {}
    for key, lo, hi in [("interior_158", 0.10, 0.85), ("all_232", 0.0, 1.0)]:
        e_v9, e_v8 = [], []
        for r in gbp:
            W = float(r.get("W", 20.0 if int(r["dim"]) == 2 else 12.0))
            pr = predict_v9(r["dim"], r["G"], r["om"], r["muw"], 0.5, r["H"], W, r.get("kn", 5e5))
            for b in r["bands"]:
                if lo * r["H"] <= b["z"] <= hi * r["H"] and b["lag"] < -0.05 and 0 <= b["E"] <= 1.2:
                    ev9 = g50.E_n50(b["z"], r["H"], pr["lag"], r["muw"], 0.5)
                    ev8 = 1.0 / (1.0 + b["z"] * (r["G"] / r["om"]) / 13.5)
                    e_v9.append(ev9 - b["E"])
                    e_v8.append(ev8 - b["E"])
        out[key] = dict(n=len(e_v9), rms_v9=rms(e_v9), rms_v8=rms(e_v8))
    return out


def main():
    res = dict(
        model="Law v9 (5-piece settings-only physical model, Notes 46-68, zero refit)",
        corpus_139_and_blind6=score_corpus_139_and_blind6(),
        giveback_bands=score_giveback_bands(),
        spread_suites_n62_n67=score_spread_suites_n62_to_n67(),
        all_clear_landings=score_all_clear_landings(),
    )
    out_path = os.path.join(ROOT, "results/law_v9_full_corpus.json")
    json.dump(res, open(out_path, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
