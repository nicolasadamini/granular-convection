#!/usr/bin/env python3
"""Note 50: overburden-weighted Janssen give-back model (2D & 3D + low grain friction mu):

    E(z, H) = 1 / (1 + R_cage(z) + R_hold(z, H))
            = 1 / (1 + (z / H) * lag_ode / (d / 2) + z * (H - 2z/3) / (2 * z_J^2))

with z_J = lam / (K_0 * min(muw, mu, mu_s)), lam = 2 d, mu_s = 0.35, and
K_0 = K_a(arctan 0.35) = 0.5067 (z_J = 11.35 d on the plateau mu, muw >= 0.35),
using Note 49's lag_ode (K_fl(Gamma) from Note 06 + 3D rolling ceiling kappa_3D).

Scores:
  1. Pre-registered blind DEM test (runs/gb50 + runs/gb50_3d vs results/note50_predictions.json, P1-P4).
  2. Causal knockouts in runs/ko50_gb vs matched reference runs.
  3. All height bands (158 interior, 232 all valid, gb48, depth49) and 28 varying-mu runs.
  4. Full 139-run corpus + blind6 against law v8 and Note 48.

usage: python3 analysis/giveback_overburden.py   (writes results/giveback_overburden.json)
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta
from lagrangian import one as lagr_one
from gamma_threshold import rise as gt_rise
import giveback_profile as gp
import giveback_l0 as gb
import depth_and_xstar as dx
import depth_gamma_and_3dkappa as d49

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def runs_root():
    r = os.path.join(ROOT, "runs")
    if os.path.isdir(os.path.join(r, "gb50")):
        return r
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    return alt if os.path.isdir(alt) else r


RUNS = runs_root()


def zJ_n50(mw, mu, mu_s_max=0.35, lam=2.0):
    sinp = mu_s_max / math.sqrt(1.0 + mu_s_max * mu_s_max)
    K0 = (1.0 - sinp) / (1.0 + sinp)
    me = min(float(mw), float(mu), float(mu_s_max))
    return 1e9 if me <= 1e-6 else lam / (K0 * me)


def lag_ode_49(dim, G, om, mw, mu, H, use_n06=True):
    K = d49.K_n06(G) if use_n06 else 0.064
    kr = dx.kappa_rw(mw, mu) if dim == 2 else d49.kappa_3d(mw, mu)
    fo = d49.f_ode_dim(H, mw, mu, G, dim, K)
    _, _, gr = dx.ball_ascent(G)
    return float(kr * fo * gr * G / (om * om))


def E_n50(z, H, L, mw, mu):
    zJ = zJ_n50(mw, mu)
    rc = (z / H) * L / 0.5
    rh = z * (H - (2.0 / 3.0) * z) / (2.0 * zJ * zJ)
    return float(1.0 / (1.0 + rc + rh))


def interp_E_at_z(bands, z_tgt=8.0):
    valid = [(b["z"], b["E"]) for b in bands if b["lag"] < -0.02 and 0.0 <= b["E"] <= 1.3]
    if not valid:
        return float("nan")
    zs = np.array([v[0] for v in valid], float)
    es = np.array([v[1] for v in valid], float)
    return float(np.interp(z_tgt, zs, es))


def rmse(a, b):
    return float(np.sqrt(np.mean((np.asarray(a, float) - np.asarray(b, float)) ** 2)))


def score_blind():
    preds = json.load(open(os.path.join(ROOT, "results/note50_predictions.json")))
    out_runs = []
    by = {}
    for entry in preds["runs"]:
        nm = entry["name"]
        sub = "gb50" if entry["dim"] == 2 else "gb50_3d"
        seeds = []
        for sd in entry["seeds"]:
            pre = os.path.join(RUNS, sub, f"{nm}_s{sd}")
            if not os.path.exists(pre + ".pstrobe"):
                continue
            o = lagr_one(pre)
            rb, on, pk, fpk = gt_rise(pre)
            bs = gp.profile(pre)
            ez8 = interp_E_at_z(bs, 8.0)
            seeds.append(dict(
                seed=sd, H=float(o["H"]), lag_L=float(-o["lag_L"]),
                E_L=float(o["E_L"]), E_z8=ez8, rise=int(rb), flr_peak=float(fpk),
                bands=[dict(z=float(b["z"]), lag=float(-b["lag"]), E=float(b["E"])) for b in bs],
            ))
        if not seeds:
            continue
        H_m = float(np.mean([s["H"] for s in seeds]))
        lag_m = float(np.mean([s["lag_L"] for s in seeds]))
        E_m = float(np.mean([s["E_L"] for s in seeds]))
        Ez8_m = float(np.mean([s["E_z8"] for s in seeds]))
        rise_m = float(np.mean([s["rise"] for s in seeds]))
        L_H = lag_ode_49(entry["dim"], entry["Gamma"], entry["omega"], entry["muw"], entry["mu"], H_m, True)
        e50_H = E_n50(0.5 * H_m, H_m, L_H, entry["muw"], entry["mu"])
        e48_H = gb.E_note48(0.5 * H_m, H_m, entry["Gamma"], entry["omega"], entry["muw"], entry["mu"])[0]
        e34_H = gb.E_note34(0.5 * H_m, entry["Gamma"], entry["omega"])
        row = dict(
            name=nm, group=entry["group"], dim=entry["dim"], n_seeds=len(seeds),
            Gamma=entry["Gamma"], omega=entry["omega"], muw=entry["muw"], mu=entry["mu"],
            H_est=entry["H_est"], H_meas=H_m, rise=rise_m,
            lag_ode=entry["lag_ode"], lag_L=lag_m,
            E_L=E_m, E_mid_n50=entry["E_mid_n50"], E_mid_n48=entry["E_mid_n48"], E_mid_n34=entry["E_mid_n34"],
            E_mid_n50_at_H=e50_H, E_mid_n48_at_H=e48_H, E_mid_n34_at_H=e34_H,
            E_z8=Ez8_m, E_z8_n50=entry["E_z8_n50"], E_z8_n48=entry["E_z8_n48"], E_z8_n34=entry["E_z8_n34"],
            seeds=seeds,
        )
        out_runs.append(row)
        by[nm] = row

    # Evaluate P1-P4 strictly
    z8_12 = by["gb50_w3_H12"]["E_z8"]
    z8_28 = by["gb50_w3_H28"]["E_z8"]
    z8_48 = by["gb50_w3_H48"]["E_z8"]
    P1 = bool((z8_12 > z8_28 > z8_48) and ((z8_12 - z8_48) >= 0.15))

    z8_3d12 = by["gb50_3d_w25_H12"]["E_z8"]
    z8_3d30 = by["gb50_3d_w25_H30"]["E_z8"]
    r3d = [by["gb50_3d_w25_H12"], by["gb50_3d_w25_H30"]]
    rm3d_50 = rmse([r["E_mid_n50"] for r in r3d], [r["E_L"] for r in r3d])
    rm3d_48 = rmse([r["E_mid_n48"] for r in r3d], [r["E_L"] for r in r3d])
    rm3d_34 = rmse([r["E_mid_n34"] for r in r3d], [r["E_L"] for r in r3d])
    P2 = bool(((z8_3d12 - z8_3d30) >= 0.10) and (rm3d_50 < rm3d_48) and (rm3d_50 < rm3d_34))

    dmu18 = by["gb50_mu15_H18"]["E_L"] - by["gb50_mu50_H18"]["E_L"]
    dmu38 = by["gb50_mu15_H38"]["E_L"] - by["gb50_mu50_H38"]["E_L"]
    rmu = [by[k] for k in ("gb50_mu15_H18", "gb50_mu50_H18", "gb50_mu15_H38", "gb50_mu50_H38")]
    rmmu_50 = rmse([r["E_mid_n50"] for r in rmu], [r["E_L"] for r in rmu])
    rmmu_48 = rmse([r["E_mid_n48"] for r in rmu], [r["E_L"] for r in rmu])
    rmmu_34 = rmse([r["E_mid_n34"] for r in rmu], [r["E_L"] for r in rmu])
    P3 = bool((dmu18 >= 0.10) and (dmu38 >= 0.20) and (rmmu_50 < rmmu_48) and (rmmu_50 < rmmu_34))

    rm_all_50 = rmse([r["E_mid_n50"] for r in out_runs], [r["E_L"] for r in out_runs])
    rm_all_48 = rmse([r["E_mid_n48"] for r in out_runs], [r["E_L"] for r in out_runs])
    rm_all_34 = rmse([r["E_mid_n34"] for r in out_runs], [r["E_L"] for r in out_runs])
    rm_all_50_H = rmse([r["E_mid_n50_at_H"] for r in out_runs], [r["E_L"] for r in out_runs])
    P4 = bool((rm_all_50 <= 0.10) and (rm_all_50 < rm_all_48) and (rm_all_50 < rm_all_34) and (by["gb50_w3_H48"]["E_L"] < 0.30))

    return dict(
        runs=out_runs,
        contrasts=dict(
            z8_2d=[z8_12, z8_28, z8_48], z8_2d_drop=z8_12 - z8_48,
            z8_3d=[z8_3d12, z8_3d30], z8_3d_drop=z8_3d12 - z8_3d30,
            dmu_H18=dmu18, dmu_H38=dmu38,
            E_w3_H48=by["gb50_w3_H48"]["E_L"],
        ),
        rmse=dict(
            all9_n50=rm_all_50, all9_n50_at_H=rm_all_50_H, all9_n48=rm_all_48, all9_n34=rm_all_34,
            d3_pair_n50=rm3d_50, d3_pair_n48=rm3d_48, d3_pair_n34=rm3d_34,
            mu_set_n50=rmmu_50, mu_set_n48=rmmu_48, mu_set_n34=rmmu_34,
        ),
        criteria=dict(
            P1_2d_fixed_z8_overburden=P1,
            P2_3d_fixed_z8_overburden=P2,
            P3_lowmu_two_depths=P3,
            P4_absolute_amplitude=P4,
            passed=int(P1) + int(P2) + int(P3) + int(P4),
            total=4,
        ),
    )


def score_knockouts():
    pairs = [
        ("ko50_mu015_all", "ko48_land/verify_ref"),
        ("ko50_mu015_fl", "ko48_land/verify_ref"),
        ("ko50_ref_nospin", "ko48_land/verify_ref"),
        ("ko50_mid035_ld0", "gb48/gb_mid_mw035_s11"),
        ("ko50_mid100_ld0", "gb48/gb_mid_mw100_s11"),
        ("ko50_hiom_ld0", "gb48/gb_hiom_H43_s11"),
        ("ko50_hiom_nospin", "gb48/gb_hiom_H43_s11"),
        ("ko50_G34H50_ld0", "depth49/d49_G34_H50_s11"),
    ]
    rows = []
    for ko_nm, ref_rel in pairs:
        pko = os.path.join(RUNS, "ko50_gb", ko_nm)
        prf = os.path.join(RUNS, ref_rel)
        if not (os.path.exists(pko + ".pstrobe") and os.path.exists(prf + ".pstrobe")):
            continue
        oko, orf = lagr_one(pko), lagr_one(prf)
        rb_ko = gt_rise(pko)[0]
        rb_rf = gt_rise(prf)[0]
        rows.append(dict(
            ko=ko_nm, ref=ref_rel,
            H_ko=float(oko["H"]), rise_ko=int(rb_ko), lag_ko=float(-oko["lag_L"]), E_ko=float(oko["E_L"]),
            H_ref=float(orf["H"]), rise_ref=int(rb_rf), lag_ref=float(-orf["lag_L"]), E_ref=float(orf["E_L"]),
        ))
    return rows


def score_bands_and_mu():
    gbp = json.load(open(os.path.join(ROOT, "results/giveback_profile.json")))
    out = {}
    for key, lo, hi in [("interior_158", 0.10, 0.85), ("all_232", 0.0, 1.0)]:
        e50_64, e50_n06, e48, e34 = [], [], [], []
        for r in gbp:
            L64 = lag_ode_49(r["dim"], r["G"], r["om"], r["muw"], 0.5, r["H"], False)
            Ln06 = lag_ode_49(r["dim"], r["G"], r["om"], r["muw"], 0.5, r["H"], True)
            for b in r["bands"]:
                if lo * r["H"] <= b["z"] <= hi * r["H"] and b["lag"] < -0.05 and 0 <= b["E"] <= 1.2:
                    e50_64.append(E_n50(b["z"], r["H"], L64, r["muw"], 0.5) - b["E"])
                    e50_n06.append(E_n50(b["z"], r["H"], Ln06, r["muw"], 0.5) - b["E"])
                    e48.append(gb.E_note48(b["z"], r["H"], r["G"], r["om"], r["muw"], 0.5)[0] - b["E"])
                    e34.append(gb.E_note34(b["z"], r["G"], r["om"]) - b["E"])
        out[key] = dict(
            n=len(e50_64),
            n50_K64=float(np.sqrt(np.mean(np.square(e50_64)))),
            n50_Kn06=float(np.sqrt(np.mean(np.square(e50_n06)))),
            n48=float(np.sqrt(np.mean(np.square(e48)))),
            n34=float(np.sqrt(np.mean(np.square(e34)))),
        )

    # Varying-mu pool (q36, v36, rw46, ko50_mu015_all)
    mlo_50, mlo_48, mlo_34 = [], [], []
    mall_50, mall_48, mall_34 = [], [], []
    for sub, pat in [("q36", "mu0*.meta"), ("q36", "muf0*.meta"), ("v36", "long_mu02*.meta"), ("rw46", "*.meta"), ("ko50_gb", "ko50_mu015_all.meta")]:
        for p in sorted(glob.glob(os.path.join(RUNS, sub, pat))):
            pre = p[:-5]
            if not os.path.exists(pre + ".pstrobe"):
                continue
            m = load_meta(pre)
            o = lagr_one(pre)
            H = float(o["H"])
            L = lag_ode_49(2, m["Gamma"], m["omega"], m["muw"], m["mu"], H, True)
            d50 = E_n50(0.5 * H, H, L, m["muw"], m["mu"]) - o["E_L"]
            d48 = gb.E_note48(0.5 * H, H, m["Gamma"], m["omega"], m["muw"], m["mu"])[0] - o["E_L"]
            d34 = gb.E_note34(0.5 * H, m["Gamma"], m["omega"]) - o["E_L"]
            mall_50.append(d50); mall_48.append(d48); mall_34.append(d34)
            if m["mu"] < 0.25:
                mlo_50.append(d50); mlo_48.append(d48); mlo_34.append(d34)
    out["mu_low"] = dict(n=len(mlo_50), n50=float(np.sqrt(np.mean(np.square(mlo_50)))), n48=float(np.sqrt(np.mean(np.square(mlo_48)))), n34=float(np.sqrt(np.mean(np.square(mlo_34)))))
    out["mu_all"] = dict(n=len(mall_50), n50=float(np.sqrt(np.mean(np.square(mall_50)))), n48=float(np.sqrt(np.mean(np.square(mall_48)))), n34=float(np.sqrt(np.mean(np.square(mall_34)))))
    return out


def score_corpus():
    lv = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    b6 = json.load(open(os.path.join(ROOT, "results/blind6_check.json")))
    out = {}
    for mode in ["law_v8", "note48_K64", "note50_K64", "note50_Kn06"]:
        ea, e2, e3, eb05, eb15, eb6 = [], [], [], [], [], []
        for r in lv:
            G, om, mw, H, kn, dim = r["G"], r["om"], r["mw"], r["H"], r["kn"], r["dim"]
            if mode == "law_v8":
                pred = abs(r["v8"])
            else:
                use_n06 = (mode == "note50_Kn06")
                use_k3d = (mode != "note48_K64")
                L = lag_ode_49(dim if use_k3d else 2, G, om, mw, 0.5, H, use_n06)
                E = gb.E_note48(0.5 * H, H, G, om, mw, 0.5)[0] if mode == "note48_K64" else E_n50(0.5 * H, H, L, mw, 0.5)
                X = H * om / math.sqrt(kn)
                Xs = dx.xstar_law(G, dim)
                w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
                pred = L * (1.0 - ((1.0 - w) + 0.75 * w) * E)
            rat = pred / abs(r["drift"])
            ea.append(rat); (e2 if dim == 2 else e3).append(rat)
            if abs(r["drift"]) >= 0.05: eb05.append(rat)
            if abs(r["drift"]) >= 0.15: eb15.append(rat)
        for r in b6:
            G, om, mw, H, kn, dim = r["Gamma"], r["omega"], r["muw"], r["H"], r["kn"], r["dim"]
            if mode == "law_v8":
                pred = abs(r["v8_at_H"])
            else:
                use_n06 = (mode == "note50_Kn06")
                use_k3d = (mode != "note48_K64")
                L = lag_ode_49(dim if use_k3d else 2, G, om, mw, 0.5, H, use_n06)
                E = gb.E_note48(0.5 * H, H, G, om, mw, 0.5)[0] if mode == "note48_K64" else E_n50(0.5 * H, H, L, mw, 0.5)
                X = H * om / math.sqrt(kn)
                Xs = dx.xstar_law(G, dim)
                w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
                pred = L * (1.0 - ((1.0 - w) + 0.75 * w) * E)
            eb6.append(pred / abs(r["drift"]))
        out[mode] = dict(
            all139=gb.gm_stats(ea), d2=gb.gm_stats(e2), d3=gb.gm_stats(e3),
            big05=gb.gm_stats(eb05), big15=gb.gm_stats(eb15), blind6=gb.gm_stats(eb6),
        )
    return out


def main():
    blind = score_blind()
    kos = score_knockouts()
    bm = score_bands_and_mu()
    corp = score_corpus()

    print("=" * 102)
    print("1. PRE-REGISTERED BLIND DEM TEST (runs/gb50 + runs/gb50_3d vs results/note50_predictions.json)")
    print("=" * 102)
    for r in blind["runs"]:
        print(f"  {r['name']:16s} {r['dim']}D (n={r['n_seeds']}) H={r['H_meas']:4.1f} r={r['rise']:4.1f} mu={r['mu']:.2f} "
              f"| E_L={r['E_L']:.3f} (n50:{r['E_mid_n50']:.3f} n48:{r['E_mid_n48']:.3f} n34:{r['E_mid_n34']:.3f}) "
              f"| E(z=8)={r['E_z8']:.3f} (n50:{r['E_z8_n50']:.3f} n48:{r['E_z8_n48']:.3f} n34:{r['E_z8_n34']:.3f})")
    c, rm, cr = blind["contrasts"], blind["rmse"], blind["criteria"]
    print(f"\n  P1 (2D fixed z=8 d overburden): {c['z8_2d'][0]:.3f} -> {c['z8_2d'][1]:.3f} -> {c['z8_2d'][2]:.3f} (drop {c['z8_2d_drop']:+.3f}, pred +0.340, N48 -0.044, N34 0.000) -> {'PASS' if cr['P1_2d_fixed_z8_overburden'] else 'FAIL'}")
    print(f"  P2 (3D fixed z=8 d overburden): {c['z8_3d'][0]:.3f} -> {c['z8_3d'][1]:.3f} (drop {c['z8_3d_drop']:+.3f}, pred +0.214, N48 -0.038) | 3D mid RMSE: n50={rm['d3_pair_n50']:.3f} n48={rm['d3_pair_n48']:.3f} n34={rm['d3_pair_n34']:.3f} -> {'PASS' if cr['P2_3d_fixed_z8_overburden'] else 'FAIL'}")
    print(f"  P3 (low-mu at H=18, 38): dE_18={c['dmu_H18']:+.3f} (pred +0.178), dE_38={c['dmu_H38']:+.3f} (pred +0.318) | RMSE: n50={rm['mu_set_n50']:.3f} n48={rm['mu_set_n48']:.3f} n34={rm['mu_set_n34']:.3f} -> {'PASS' if cr['P3_lowmu_two_depths'] else 'FAIL'}")
    print(f"  P4 (overall amplitude): all9 RMSE n50={rm['all9_n50']:.4f} (at H: {rm['all9_n50_at_H']:.4f}) vs n48={rm['all9_n48']:.4f} n34={rm['all9_n34']:.4f} | E(w3,H48)={c['E_w3_H48']:.3f} -> {'PASS' if cr['P4_absolute_amplitude'] else 'FAIL'}")
    print(f"  CRITERIA PASSED: {cr['passed']} / {cr['total']}")

    print("\n" + "=" * 102)
    print("2. CAUSAL KNOCKOUTS (runs/ko50_gb)")
    print("=" * 102)
    for k in kos:
        print(f"  {k['ko']:18s} (H={k['H_ko']:4.1f}, r={k['rise_ko']:2d}): lag={k['lag_ko']:.3f} E={k['E_ko']:.3f} | ref {k['ref']:24s}: lag={k['lag_ref']:.3f} E={k['E_ref']:.3f}")

    print("\n" + "=" * 102)
    print("3. HEIGHT BANDS & VARYING-MU POOL")
    print("=" * 102)
    for k in ("interior_158", "all_232"):
        v = bm[k]
        print(f"  {k:14s} (n={v['n']:3d}): n50(K64)={v['n50_K64']:.4f} n50(Kn06)={v['n50_Kn06']:.4f} | n48={v['n48']:.4f} | n34={v['n34']:.4f}")
    for k in ("mu_low", "mu_all"):
        v = bm[k]
        print(f"  {k:14s} (n={v['n']:3d}): n50={v['n50']:.4f} | n48={v['n48']:.4f} | n34={v['n34']:.4f}")

    print("\n" + "=" * 102)
    print("4. FULL CORPUS (139 RUNS + BLIND6)")
    print("=" * 102)
    for m, s in corp.items():
        print(f"  {m:14s} | all139: ×{s['all139']['median']:.2f}/×{s['all139']['rms']:.2f} (2D ×{s['d2']['rms']:.2f}, 3D ×{s['d3']['rms']:.2f}) | >=0.05: ×{s['big05']['rms']:.2f} | >=0.15: ×{s['big15']['rms']:.2f} | blind6: ×{s['blind6']['median']:.2f}/×{s['blind6']['rms']:.2f}")

    out = dict(blind=blind, knockouts=kos, bands_and_mu=bm, corpus=corp)
    outp = os.path.join(ROOT, "results/giveback_overburden.json")
    with open(outp, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {outp}")


if __name__ == "__main__":
    main()
