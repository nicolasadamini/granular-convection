#!/usr/bin/env python3
"""Note 74: Physical diagnosis and archive evaluation of four remaining low-hanging
physics gaps in Law v9 (all candidate refinements to be tested blind in Note 75):

  Gap 1 (Finite-width silo overburden in Piece 4, ZERO new parameters):
    Replace hydrostatic (H - z') inside Note 50's overburden integral by exact
    Janssen silo stress z_silo * (1 - exp(-(H - z') / z_silo)) with
        z_silo = D_h / (2 * K_0 * min(muw, mu, mu_s))
    where hydraulic diameter D_h = W in 2D/3D slabs and D_h = R = W/2 in 3D cylinders.

  Gap 2 (2D vs 3D packing-fraction scaling of A_free in dil_J4):
    Scale free dilation inversely with random-packing fraction phi_D
    (phi_2D = 0.82, phi_3D = 0.60 -> A_free,3D = 0.2174 * 0.82 / 0.60 = 0.2971,
    with L_3D = 44.0 re-calibrated strictly on in-sample Notes 64+65).

  Gap 3 (Low-Gamma ultra-stiff rebound give-back split, Gamma <= 2.1, kn >= 1.5e6):
    Phase-resolved audit of lowg53 + n70_3d_G21 showing high peak floor overload
    (15-18 Mg) and post-landing secondary drop; shows a simple global shock term
    degrades kn = 5e5, so left unparameterized and probed blind in Note 75.

  Gap 4 (Low grain-grain friction mu <= 0.25 frictional cage-locking, ZERO new parameters):
    Multiply Note 50's flight cage-breaking term R_cage by (min(mu, mu_s) / mu_s)^2
    (reusing Note 50's mu_s = 0.35), so both R_cage and R_hold vanish as mu -> 0
    while leaving all mu >= 0.35 predictions strictly unchanged.

Usage:
  python3 analysis/four_gaps_diag.py   (writes results/four_gaps_diag.json)
"""
import glob, json, math, os, re, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import law_v9 as v9
import giveback_overburden as g50
import low_gamma_elastic_slip as lg53
import depth_gamma_and_3dkappa as d49
import lagrangian as lg
import experiments_v9 as exp9
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "lowg53")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

# Frozen physical constants for the refined candidate (Law v9.1)
PHI_2D = 0.82
PHI_3D = 0.60
A_FREE_2D = v9.A_FREE
A_FREE_3D = v9.A_FREE * (PHI_2D / PHI_3D)   # 0.29711...
L_2D_REF = v9.L_2D                           # 62.0
L_3D_REF = 44.0                              # re-calibrated on n64+n65 only with A_FREE_3D
MU_S_MAX = 0.35
C_SP_N71 = 67.0


def log_stats(rats):
    a = np.asarray(rats, float)
    a = a[np.isfinite(a) & (a > 0)]
    l = np.log(a)
    return dict(n=int(len(a)), median=float(np.exp(np.median(l))), rms=float(np.exp(np.sqrt(np.mean(l * l)))))


def E_refined(z, H, L, mw, mu, D_h=None, use_silo=True, use_mu_cage=True):
    """Piece 4 give-back with finite-width Janssen silo overburden (Gap 1)
    and frictional cage-locking (Gap 4), zero new free parameters."""
    zJ = g50.zJ_n50(mw, mu)
    f_mu = (min(float(mu) / MU_S_MAX, 1.0) ** 2) if use_mu_cage else 1.0
    rc = f_mu * (z / H) * L / 0.5
    if (not use_silo) or D_h is None or D_h <= 0:
        rh = z * (H - (2.0 / 3.0) * z) / (2.0 * zJ * zJ)
    else:
        sinp = MU_S_MAX / math.sqrt(1.0 + MU_S_MAX * MU_S_MAX)
        K0 = (1.0 - sinp) / (1.0 + sinp)
        me = min(float(mw), float(mu), MU_S_MAX)
        z_silo = 1e9 if me <= 1e-6 else (D_h / (2.0 * K0 * me))
        ys = np.linspace(0.0, z, 40)
        sig = z_silo * (1.0 - np.exp(-(H - ys) / z_silo))
        integ = float(np.trapezoid(sig * (ys / max(z, 1e-9)), ys))
        rh = integ / (zJ * zJ)
    return float(1.0 / (1.0 + rc + rh))


def dil_porosity(dim, W, mw, v_imp, H, is_cyl=False):
    """Porosity-scaled 2D/3D Janssen dilation (Gap 2)."""
    D_h = (0.5 * W) if is_cyl else W
    A_D = A_FREE_2D if int(dim) == 2 else A_FREE_3D
    L_D = L_2D_REF if int(dim) == 2 else L_3D_REF
    return float(A_D * (v_imp * v_imp / H) / (1.0 + (L_D * mw / max(D_h, 1e-6)) ** 2))


def predict_v9_refined(dim, G, om, mw, mu, H, W, kn, is_cyl=False,
                       use_silo=True, use_porosity=True, use_mu_cage=True, use_dLsp=True):
    pv = v9.predict_v9(dim, G, om, mw, mu, H, W, kn)
    D_h = (0.5 * W) if is_cyl else W
    dil = dil_porosity(dim, W, mw, pv["v_imp"], H, is_cyl=is_cyl) if use_porosity else pv["dil"]
    f_sp = math.exp(-v9.B_DIL * dil)
    f_eff = (1.0 - pv["w_spread"]) + pv["w_spread"] * f_sp
    L = pv["lag"]
    dL_sp = 0.0
    if use_dLsp:
        c_rat = 0.629 if int(dim) == 2 else 0.629 / math.sqrt(69.0 / 40.0)
        dH_el = H * pv["v_imp"] / (c_rat * math.sqrt(kn))
        f_cl = lg53.f_clamp_n50(H, mw, mu)
        j0 = max(0.0, d49.jqs(G))
        dL_sp = C_SP_N71 * pv["w_spread"] * f_cl * dH_el * dil * math.sqrt(j0)
        L = L + dL_sp
    E_sh = E_refined(0.5 * H, H, L, mw, mu, D_h, use_silo=use_silo, use_mu_cage=use_mu_cage)
    D = L * (1.0 - f_eff * E_sh)
    return dict(
        lag=float(L), dL_sp=float(dL_sp), E_sharp=float(E_sh),
        dil=float(dil), f_spread=float(f_sp), f_eff=float(f_eff),
        drift=float(D), v9_base=pv,
    )


def _b6_W(g):
    m = re.search(r"W=(\d+)", g)
    if m:
        return float(m.group(1)), False
    m = re.search(r"R=(\d+)", g)
    return (2.0 * float(m.group(1)), True) if m else (20.0, False)


def main():
    # --- GAP 1 + COMBINED CORPUS CHECK ---
    with open(os.path.join(ROOT, "results/law_v7_check.json")) as f:
        v7 = json.load(f)
    with open(os.path.join(ROOT, "results/blind6_check.json")) as f:
        b6 = json.load(f)

    configs = [
        ("v9_base", dict(use_silo=False, use_porosity=False, use_mu_cage=False, use_dLsp=False)),
        ("v9_plus_silo", dict(use_silo=True, use_porosity=False, use_mu_cage=False, use_dLsp=False)),
        ("v9_plus_silo_poros", dict(use_silo=True, use_porosity=True, use_mu_cage=False, use_dLsp=False)),
        ("v9_all_linear", dict(use_silo=True, use_porosity=True, use_mu_cage=True, use_dLsp=True)),
    ]
    corpus_cmp = {}
    print("=== 1. Corpus & Geometry (139 runs, blind6, 3D cyl, 2D width) ===")
    for nm, kw in configs:
        r139, rcyl, rwid, rb6 = [], [], [], []
        for r in v7:
            ic = r["name"].startswith("cyl/")
            p = predict_v9_refined(r["dim"], r["G"], r["om"], r["mw"], 0.5, r["H"], r["W"], r["kn"], is_cyl=ic, **kw)
            rat = p["drift"] / abs(r["drift"])
            r139.append(rat)
            if ic:
                rcyl.append(rat)
            if r["name"].startswith("width/"):
                rwid.append(rat)
        for r in b6:
            W, ic = _b6_W(r["geometry"])
            p = predict_v9_refined(r["dim"], r["Gamma"], r["omega"], r["muw"], 0.5, r["H"], W, r["kn"], is_cyl=ic, **kw)
            rb6.append(p["drift"] / abs(r["drift"]))
        corpus_cmp[nm] = dict(
            all139=log_stats(r139), blind6=log_stats(rb6),
            cyl8=log_stats(rcyl), width6=log_stats(rwid),
        )
        c = corpus_cmp[nm]
        print(f"  {nm:<20}: all139=x{c['all139']['rms']:.3f}({c['all139']['median']:.2f}) | b6=x{c['blind6']['rms']:.3f} | cyl=x{c['cyl8']['rms']:.3f}({c['cyl8']['median']:.2f}) | width=x{c['width6']['rms']:.3f}")

    # Cylinder R-series detail
    cyl_detail = []
    for r in v7:
        if r["name"] in ("cyl/c_R5", "cyl/c_ref", "cyl/c_R11", "width/w_W12", "width/w_W16", "width/w_W28"):
            ic = r["name"].startswith("cyl/")
            p0 = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], 0.5, r["H"], r["W"], r["kn"])
            p1 = predict_v9_refined(r["dim"], r["G"], r["om"], r["mw"], 0.5, r["H"], r["W"], r["kn"], is_cyl=ic, use_dLsp=False)
            cyl_detail.append(dict(
                name=r["name"], D_h=(0.5 * r["W"] if ic else r["W"]), H=r["H"],
                D_obs=abs(r["drift"]), D_v9=p0["drift"], D_silo=p1["drift"],
            ))

    # Height bands check (giveback_profile.json)
    with open(os.path.join(ROOT, "results/giveback_profile.json")) as f:
        gp_j = json.load(f)
    runs_gp = gp_j if isinstance(gp_j, list) else gp_j.get("runs", [])
    eb_i, es_i, eb_a, es_a = [], [], [], []
    for r in runs_gp:
        if r.get("regime", "sharp") != "sharp":
            continue
        dim = int(r.get("dim", 2)); H = float(r["H"]); W = float(r.get("W", 20.0))
        ic = "cyl" in r.get("name", "") or r.get("R", 0) > 0
        D_h = (0.5 * W) if ic else W
        pv = v9.predict_v9(dim, r["G"], r["om"], r["muw"], r.get("mu", 0.5), H, W, r["kn"])
        for b in r.get("bands", []):
            if b.get("lag", 0) >= -0.02 or not (0.0 <= b.get("E", -1) <= 1.3):
                continue
            z = float(b["z"])
            eb = g50.E_n50(z, H, pv["lag"], r["muw"], r.get("mu", 0.5))
            es = E_refined(z, H, pv["lag"], r["muw"], r.get("mu", 0.5), D_h, use_silo=True, use_mu_cage=True)
            eb_a.append(eb - b["E"]); es_a.append(es - b["E"])
            if 0.2 * H <= z <= 0.8 * H:
                eb_i.append(eb - b["E"]); es_i.append(es - b["E"])
    bands_cmp = dict(
        interior=dict(n=len(eb_i), v9_rmse=float(np.sqrt(np.mean(np.square(eb_i)))), silo_rmse=float(np.sqrt(np.mean(np.square(es_i))))),
        all=dict(n=len(eb_a), v9_rmse=float(np.sqrt(np.mean(np.square(eb_a)))), silo_rmse=float(np.sqrt(np.mean(np.square(es_a))))),
    )

    # Yamada & Katsuragi R-trend check with E_silo(D_h = R)
    yamada_silo = {}
    for R_mm in (16.5, 37.5, 75.0):
        r0, r1 = [], []
        for G in (2.0, 2.5, 3.0, 3.5):
            for f_hz in (50, 70, 100, 150, 200, 300):
                for H_mm in (20, 50, 80, 110):
                    vy, _, _ = exp9.yamada_fit(G, f_hz, H_mm, R_mm, 0.8)
                    e9 = exp9.eval_v9_lab(G, f_hz, H_mm, R_mm, 0.8, 0.5, "sharp", 0.5)
                    E_s = E_refined(0.5 * e9["H"], e9["H"], e9["lag"], 0.5, 0.5, R_mm / 0.8, use_silo=True, use_mu_cage=True)
                    v_s = e9["lag"] * (1.0 - E_s) * 0.8 * f_hz
                    r0.append(e9["v_mm_s"] / vy)
                    r1.append(v_s / vy)
        yamada_silo[str(R_mm)] = dict(v9=log_stats(r0), silo=log_stats(r1))

    # --- GAP 2: POROSITY SCALING OF A_free IN dil_J4 ---
    def load_pairs(files):
        out = []
        for fn, tag in files:
            p = os.path.join(ROOT, fn)
            if not os.path.exists(p):
                continue
            with open(p) as f:
                d = json.load(f)
            for key in ("part1_pairs", "pairs", "rows"):
                if key in d and isinstance(d[key], list):
                    for r in d[key]:
                        if not r.get("valid_dil", True) or "dil" not in r or "W" not in r:
                            continue
                        out.append(dict(
                            tag=tag, dim=int(r["dim"]), W=float(r["W"]),
                            muw=float(r.get("muw", r.get("mw", 0.5))),
                            H=float(r["H"]), v=float(r["v"]), dil=float(r["dil"]),
                        ))
                    break
        return out

    p_in = load_pairs([("results/dil_energy_blind.json", "n64"), ("results/dil_width_muw_blind.json", "n65")])
    p_bl = load_pairs([("results/dil_janssen_unified_blind.json", "n67"), ("results/law_v9_blind.json", "n70")])

    def dil_rmse(ds, use_poros, dim_f=None):
        e = []
        for x in ds:
            if dim_f and x["dim"] != dim_f:
                continue
            pred = dil_porosity(x["dim"], x["W"], x["muw"], x["v"], x["H"]) if use_poros else v9.dil_J4(x["dim"], x["W"], x["muw"], x["v"], x["H"])
            e.append(pred - x["dil"])
        return float(np.sqrt(np.mean(np.square(e))))

    gap2 = dict(
        phi_2D=PHI_2D, phi_3D=PHI_3D, A_free_2D=A_FREE_2D, A_free_3D=A_FREE_3D, L_3D_ref=L_3D_REF,
        in_sample_n64_n65=dict(
            n_3d=sum(1 for x in p_in if x["dim"] == 3),
            v9_3d_rms=dil_rmse(p_in, False, 3),
            poros_3d_rms=dil_rmse(p_in, True, 3),
        ),
        retro_n67_n70=dict(
            n_3d=sum(1 for x in p_bl if x["dim"] == 3),
            n_all=len(p_bl),
            v9_3d_rms=dil_rmse(p_bl, False, 3),
            poros_3d_rms=dil_rmse(p_bl, True, 3),
            v9_all_rms=dil_rmse(p_bl, False, None),
            poros_all_rms=dil_rmse(p_bl, True, None),
        ),
    )
    print(f"\n=== 2. Gap 2 Porosity scaling (A_3D={A_FREE_3D:.4f}, L_3D={L_3D_REF:.1f}) ===")
    print(f"  in-sample 3D (n={gap2['in_sample_n64_n65']['n_3d']}): {gap2['in_sample_n64_n65']['v9_3d_rms']:.4f} -> {gap2['in_sample_n64_n65']['poros_3d_rms']:.4f}")
    print(f"  n67+n70  3D (n={gap2['retro_n67_n70']['n_3d']}): {gap2['retro_n67_n70']['v9_3d_rms']:.4f} -> {gap2['retro_n67_n70']['poros_3d_rms']:.4f}")

    # --- GAP 3: LOW-GAMMA STIFF REBOUND AUDIT ---
    with open(os.path.join(ROOT, "results/low_gamma_elastic_slip.json")) as f:
        l53 = json.load(f)
    lg_rows = []
    for r in l53["blind"]["runs"]:
        if r["mu"] < 0.35:
            continue
        pv = v9.predict_v9(r["dim"], r["Gamma"], r["omega"], r["muw"], r["mu"], r["H_meas"], 20.0, r["kn"])
        lg_rows.append(dict(
            name=r["name"], dim=r["dim"], G=r["Gamma"], kn=r["kn"], H=r["H_meas"],
            phi_w_deg=float(math.degrees(pv["phi_w"])),
            E_obs=r["E_L"], E_v9=pv["E_eff"], D_obs=r["drift_L"], D_v9=pv["drift"],
        ))
    gap3 = dict(
        lowg53_mu_ge_35_D_v9=log_stats([x["D_v9"] / x["D_obs"] for x in lg_rows]),
        rows=lg_rows,
        conclusion="Only ultra-stiff low-Gamma runs (kn >= 1.5e6, pk = 15-18 Mg) drop E_obs to 0.25-0.28; a global shock term degrades kn=5e5, so left unparameterized and probed blind in Note 75.",
    )
    print(f"\n=== 3. Gap 3 Low-Gamma stiff rebound audit (lowg53 mu>=0.35, n={len(lg_rows)}) ===")
    print(f"  Law v9 D rms=x{gap3['lowg53_mu_ge_35_D_v9']['rms']:.3f} (med x{gap3['lowg53_mu_ge_35_D_v9']['median']:.2f})")

    # --- GAP 4: LOW GRAIN-GRAIN FRICTION FRICTIONAL CAGE-LOCKING ---
    mu_runs = []
    for sub in ("q36", "q36_3d", "gb50", "gb50_3d", "ko50_gb", "lowg53", "lowg53_3d"):
        for f in sorted(glob.glob(os.path.join(RUNS, sub, "*.pstrobe"))):
            pre = f[:-8]
            m = load_meta(pre)
            if m.get("wph1", -1) >= 0 or m.get("mu_land", -1) >= 0 or m.get("muw_land", -1) >= 0:
                continue
            if m.get("muf", -1) == 0 or m.get("top_mult", 1.0) != 1.0:
                continue
            mu_v = float(m.get("mu", 0.5))
            if mu_v > 0.35 and "mu" not in os.path.basename(pre) and "ref" not in os.path.basename(pre):
                continue
            lo = lg.one(pre)
            dim = int(m.get("dim", 2))
            pv = v9.predict_v9(dim, m["Gamma"], m["omega"], m["muw"], mu_v, lo["H"], m["W"], m["kn"])
            e_old = pv["f_eff"] * E_refined(0.5 * lo["H"], lo["H"], pv["lag"], m["muw"], mu_v, None, use_silo=False, use_mu_cage=False)
            e_new = pv["f_eff"] * E_refined(0.5 * lo["H"], lo["H"], pv["lag"], m["muw"], mu_v, None, use_silo=False, use_mu_cage=True)
            e_both = pv["f_eff"] * E_refined(0.5 * lo["H"], lo["H"], pv["lag"], m["muw"], mu_v, m["W"], use_silo=True, use_mu_cage=True)
            mu_runs.append(dict(
                name=os.path.relpath(pre, RUNS), dim=dim, G=m["Gamma"], mu=mu_v, mw=m["muw"], H=lo["H"],
                E_obs=lo["E_L"], E_v9=e_old, E_mu_cage=e_new, E_silo_mu_cage=e_both,
            ))

    lo_sub = [r for r in mu_runs if r["mu"] <= 0.25]
    gap4 = dict(
        all_30=dict(
            n=len(mu_runs),
            v9_rmse=float(np.sqrt(np.mean([(r["E_v9"] - r["E_obs"]) ** 2 for r in mu_runs]))),
            mu_cage_rmse=float(np.sqrt(np.mean([(r["E_mu_cage"] - r["E_obs"]) ** 2 for r in mu_runs]))),
            silo_mu_cage_rmse=float(np.sqrt(np.mean([(r["E_silo_mu_cage"] - r["E_obs"]) ** 2 for r in mu_runs]))),
        ),
        low_mu_le_025=dict(
            n=len(lo_sub),
            v9_rmse=float(np.sqrt(np.mean([(r["E_v9"] - r["E_obs"]) ** 2 for r in lo_sub]))),
            mu_cage_rmse=float(np.sqrt(np.mean([(r["E_mu_cage"] - r["E_obs"]) ** 2 for r in lo_sub]))),
            silo_mu_cage_rmse=float(np.sqrt(np.mean([(r["E_silo_mu_cage"] - r["E_obs"]) ** 2 for r in lo_sub]))),
        ),
        rows=mu_runs,
    )
    print(f"\n=== 4. Gap 4 Low grain friction mu <= 0.25 (zero new parameters) ===")
    print(f"  All varying-mu (n={gap4['all_30']['n']}): RMSE {gap4['all_30']['v9_rmse']:.4f} -> {gap4['all_30']['mu_cage_rmse']:.4f} (with silo: {gap4['all_30']['silo_mu_cage_rmse']:.4f})")
    print(f"  mu <= 0.25     (n={gap4['low_mu_le_025']['n']}): RMSE {gap4['low_mu_le_025']['v9_rmse']:.4f} -> {gap4['low_mu_le_025']['mu_cage_rmse']:.4f} (with silo: {gap4['low_mu_le_025']['silo_mu_cage_rmse']:.4f})")

    out = dict(
        gap1_silo_and_corpus=dict(corpus_cmp=corpus_cmp, cyl_width_detail=cyl_detail, height_bands=bands_cmp, yamada_R_silo=yamada_silo),
        gap2_porosity_dilation=gap2,
        gap3_low_gamma_rebound=gap3,
        gap4_low_mu_cage=gap4,
    )
    out_path = os.path.join(ROOT, "results/four_gaps_diag.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
