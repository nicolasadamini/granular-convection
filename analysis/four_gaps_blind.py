#!/usr/bin/env python3
"""Note 75: Unified pre-registered blind 2D/3D DEM test of the four physical
refinements diagnosed in Note 74 (26 fresh unseen runs across 13 settings x 2 seeds):

  Part 1 (Gap 1 — Finite-width Janssen silo overburden in Piece 4, ZERO new params):
    Narrow vs wide 2D sharp slabs (W = 8 vs 28 d, H ~ 32 d) and small vs large 3D
    sharp cylinders (R = 4 vs 7 d, H ~ 20 d).
  Part 2 (Gap 2 — Porosity-scaled 3D free dilation A_free,3D = 0.2971, L_3D = 44.0):
    Two fresh wide low-muw 3D sharp/spread pairs (W = 20 mw = 0.30, W = 18 mw = 0.35).
  Part 3 (Gap 4 — Frictional cage-locking R_cage*(min(mu, 0.35)/0.35)^2, ZERO new params):
    Fresh low-mu runs in 2D (mu = 0.12, 0.18 at G = 2.8) and 3D (mu = 0.20 at G = 2.4).
  Part 4 (Gap 3 — Low-Gamma ultra-stiff rebound probe):
    Fresh 2D G = 1.9 stiff (kn = 2e6) vs moderate (kn = 3e5) pair.

Usage:
  python3 analysis/four_gaps_blind.py --preregister  (writes results/note75_predictions.json)
  python3 analysis/four_gaps_blind.py                (scores runs/n75_* -> results/four_gaps_blind.json)
"""
import argparse, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import giveback_slow as gs
import lagrangian as lg
import return_map as rm
import law_v9 as v9
import four_gaps_diag as fg74
from drift_budget import budget as db_budget
from lib import load_meta, load_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n70")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

SEEDS = (131, 132)

PART1_SILO = [
    dict(name="s2d_W8",  dim=2, is_cyl=False, W=8,  R=0,   Ly=1, N=270,  H_est=32.0, G=2.8, om=2.0, mw=0.50, mu=0.50, kn=5e5, group="slab2d", narrow=True),
    dict(name="s2d_W28", dim=2, is_cyl=False, W=28, R=0,   Ly=1, N=940,  H_est=32.0, G=2.8, om=2.0, mw=0.50, mu=0.50, kn=5e5, group="slab2d", narrow=False),
    dict(name="cyl_R4",  dim=3, is_cyl=True,  W=8,  R=4.0, Ly=8, N=1100, H_est=20.0, G=2.8, om=2.5, mw=0.50, mu=0.50, kn=5e5, group="cyl3d",  narrow=True),
    dict(name="cyl_R7",  dim=3, is_cyl=True,  W=14, R=7.0, Ly=14,N=3350, H_est=20.0, G=2.8, om=2.5, mw=0.50, mu=0.50, kn=5e5, group="cyl3d",  narrow=False),
]

PART2_POROS = [
    dict(name="p3d_W20_mw30_sh", dim=3, W=20, Ly=5, N=1850, H_est=17.5, G=2.6, om=1.8, mw=0.30, mu=0.50, kn=5e5,   role="sharp",  pair="p3d_W20_mw30"),
    dict(name="p3d_W20_mw30_sp", dim=3, W=20, Ly=5, N=1850, H_est=17.5, G=2.6, om=1.8, mw=0.30, mu=0.50, kn=35000, role="spread", pair="p3d_W20_mw30"),
    dict(name="p3d_W18_mw35_sh", dim=3, W=18, Ly=5, N=1900, H_est=20.0, G=2.8, om=2.0, mw=0.35, mu=0.50, kn=5e5,   role="sharp",  pair="p3d_W18_mw35"),
    dict(name="p3d_W18_mw35_sp", dim=3, W=18, Ly=5, N=1900, H_est=20.0, G=2.8, om=2.0, mw=0.35, mu=0.50, kn=50000, role="spread", pair="p3d_W18_mw35"),
]

PART3_LOWMU = [
    dict(name="m2d_mu12", dim=2, W=20, Ly=1, N=620,  H_est=29.5, G=2.8, om=2.0, mw=0.50, mu=0.12, kn=5e5),
    dict(name="m2d_mu18", dim=2, W=20, Ly=1, N=540,  H_est=25.8, G=2.8, om=2.0, mw=0.50, mu=0.18, kn=5e5),
    dict(name="m3d_mu20", dim=3, W=16, Ly=5, N=1550, H_est=18.8, G=2.4, om=1.8, mw=0.50, mu=0.20, kn=5e5),
]

PART4_REBOUND = [
    dict(name="r2d_stiff", dim=2, W=20, Ly=1, N=540, H_est=25.8, G=1.9, om=2.0, mw=0.50, mu=0.50, kn=2.0e6, stiff=True),
    dict(name="r2d_mod",   dim=2, W=20, Ly=1, N=540, H_est=25.8, G=1.9, om=2.0, mw=0.50, mu=0.50, kn=3.0e5, stiff=False),
]


def log_stats(rats):
    a = np.asarray(rats, float)
    a = a[np.isfinite(a) & (a > 0)]
    if len(a) == 0:
        return None
    l = np.log(a)
    return dict(n=int(len(a)), median=float(np.exp(np.median(l))), rms=float(np.exp(np.sqrt(np.mean(l * l)))))


def preregister():
    p1 = []
    for sp in PART1_SILO:
        b = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["mw"], sp["mu"], sp["H_est"], sp["W"], sp["kn"])
        r = fg74.predict_v9_refined(sp["dim"], sp["G"], sp["om"], sp["mw"], sp["mu"], sp["H_est"], sp["W"], sp["kn"],
                                    is_cyl=sp["is_cyl"], use_silo=True, use_porosity=True, use_mu_cage=True, use_dLsp=False)
        p1.append(dict(**sp, seeds=list(SEEDS), L_v9=b["lag"], E_v9=b["E_eff"], D_v9=b["drift"],
                       E_silo=r["E_sharp"] * r["f_eff"], D_silo=r["drift"]))

    p2 = []
    for sp in PART2_POROS:
        b = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["mw"], sp["mu"], sp["H_est"], sp["W"], sp["kn"])
        r = fg74.predict_v9_refined(sp["dim"], sp["G"], sp["om"], sp["mw"], sp["mu"], sp["H_est"], sp["W"], sp["kn"],
                                    is_cyl=False, use_silo=True, use_porosity=True, use_mu_cage=True, use_dLsp=True)
        p2.append(dict(**sp, seeds=list(SEEDS), phi_w_deg=float(math.degrees(b["phi_w"])),
                       pw_star_deg=float(math.degrees(b["pw_star_fp"])),
                       dil_v9=b["dil"], dil_poros=r["dil"],
                       f_v9=b["f_eff"], f_poros=r["f_eff"],
                       L_v9=b["lag"], L_ref=r["lag"], D_v9=b["drift"], D_ref=r["drift"]))

    p3 = []
    for sp in PART3_LOWMU:
        b = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["mw"], sp["mu"], sp["H_est"], sp["W"], sp["kn"])
        r = fg74.predict_v9_refined(sp["dim"], sp["G"], sp["om"], sp["mw"], sp["mu"], sp["H_est"], sp["W"], sp["kn"],
                                    is_cyl=False, use_silo=True, use_porosity=True, use_mu_cage=True, use_dLsp=False)
        p3.append(dict(**sp, seeds=list(SEEDS), L_v9=b["lag"], E_v9=b["E_eff"], D_v9=b["drift"],
                       E_ref=r["E_sharp"] * r["f_eff"], D_ref=r["drift"]))

    p4 = []
    for sp in PART4_REBOUND:
        b = v9.predict_v9(sp["dim"], sp["G"], sp["om"], sp["mw"], sp["mu"], sp["H_est"], sp["W"], sp["kn"])
        p4.append(dict(**sp, seeds=list(SEEDS), phi_w_deg=float(math.degrees(b["phi_w"])),
                       L_v9=b["lag"], E_v9=b["E_eff"], D_v9=b["drift"]))

    pred = dict(
        note=75,
        description="Unified pre-registered blind 2D/3D test of Note 74's refinements: silo overburden (G1), 3D porosity dilation (G2), low-Gamma stiff rebound probe (G3), and low-mu frictional cage-locking (G4).",
        criteria=dict(
            G1="Part 1 (8 sharp narrow/wide slab & cylinder runs): E_silo beats base Law v9 on both E RMSE and tracked drift RMS (D_silo / gs_D), AND E(narrow) > E(wide) and D(wide) > D(narrow) in both 2D slab and 3D cylinder.",
            G2="Part 2 (4 fresh 3D spread/sharp pairs): porosity-scaled dil (A_3D=0.2971, L_3D=44) beats shared dil_J4 on dil RMS with RMS <= 0.025, AND refined Law v9 (+silo+poros+dL_sp) beats base Law v9 on the 4 spread drifts.",
            G3="Part 4 (4 fresh 2D G=1.9 stiff vs moderate runs): ultra-stiff kn=2e6 shows lower give-back than kn=3e5 by >= 0.08 while Law v9 lag RMS stays <= 1.35.",
            G4="Part 3 (6 fresh low-mu 2D & 3D runs): zero-parameter frictional cage-locking R_cage*(mu/0.35)^2 beats base Law v9 on E RMSE (and achieves E RMSE <= 0.12) and on tracked drift RMS.",
        ),
        part1_silo=p1, part2_porosity=p2, part3_lowmu=p3, part4_rebound=p4,
    )
    out_path = os.path.join(ROOT, "results/note75_predictions.json")
    with open(out_path, "w") as f:
        json.dump(pred, f, indent=1)
    print(f"Wrote pre-registration {out_path}")
    print("\nPart 1 (Silo overburden, 8 runs):")
    for r in p1:
        print(f"  {r['name']:<10} {r['dim']}D cyl={int(r['is_cyl'])} W={r['W']:2} H={r['H_est']:4.1f} | E_v9={r['E_v9']:.2f}->{r['E_silo']:.2f} | D_v9={r['D_v9']:.3f}->{r['D_silo']:.3f}")
    print("\nPart 2 (3D Porosity dilation, 8 runs / 4 pairs):")
    for r in p2:
        print(f"  {r['name']:<16} kn={r['kn']:6.0f} pw={r['phi_w_deg']:4.1f}/{r['pw_star_deg']:4.1f} | dil v9={r['dil_v9']:.3f}->poros={r['dil_poros']:.3f} | D v9={r['D_v9']:.3f}->ref={r['D_ref']:.3f}")
    print("\nPart 3 (Low-mu frictional cage-locking, 6 runs):")
    for r in p3:
        print(f"  {r['name']:<10} {r['dim']}D mu={r['mu']:.2f} H={r['H_est']:4.1f} | E v9={r['E_v9']:.2f}->ref={r['E_ref']:.2f} | D v9={r['D_v9']:.3f}->ref={r['D_ref']:.3f}")
    print("\nPart 4 (Low-Gamma stiff rebound probe, 4 runs):")
    for r in p4:
        print(f"  {r['name']:<10} kn={r['kn']:.1e} pw={r['phi_w_deg']:4.1f} | L_v9={r['L_v9']:.3f} E_v9={r['E_v9']:.2f} D_v9={r['D_v9']:.3f}")


def measure_run(pre):
    m, fl = gs.flights(pre)
    db = db_budget(pre)
    lo = lg.one(pre)
    dim = int(m.get("dim", 2))
    G = float(m["Gamma"])
    om = float(m["omega"])
    W = float(m["W"])
    Rc = float(m.get("R", 0.0))
    mw = float(m.get("muw", 0.5))
    mu = float(m.get("mu", 0.5))
    kn = float(m["kn"])
    h = float(np.mean([f["h"] for f in fl])) if fl else float(db["H"])
    nc = sum(f["n_cyc"] for f in fl) if fl else 1.0
    Lt = -sum(f["lag"] for f in fl) if fl else float("nan")
    Dt = -sum(f["drift"] for f in fl) if fl else float("nan")
    E_fl = float((Lt - Dt) / Lt) if (fl and Lt > 0) else float("nan")
    return dict(
        path=os.path.relpath(pre, RUNS), dim=dim, is_cyl=(Rc > 0), R=Rc, W=W, G=G, om=om, mw=mw, mu=mu, kn=kn,
        H_db=float(db["H"]), h_fl=h, H_lg=float(lo["H"]),
        db_L=float(abs(db["lag"])), db_D=float(abs(db["drift"])),
        lg_L=float(abs(lo["lag_L"])), lg_D=float(abs(lo["drift_L"])), E_lg=float(lo["E_L"]),
        gs_L=float(Lt / nc), gs_D=float(Dt / nc), E_fl=E_fl,
    )


def score():
    with open(os.path.join(ROOT, "results/note75_predictions.json")) as f:
        pred = json.load(f)

    # Part 1: Silo overburden
    p1_runs = []
    for sp in pred["part1_silo"]:
        sub = "n75_2d" if sp["dim"] == 2 else "n75_3d"
        for sd in sp["seeds"]:
            r = measure_run(os.path.join(RUNS, sub, f"{sp['name']}_s{sd}"))
            b = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], r["kn"])
            rf = fg74.predict_v9_refined(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], r["kn"],
                                         is_cyl=r["is_cyl"], use_silo=True, use_porosity=True, use_mu_cage=True, use_dLsp=False)
            p1_runs.append(dict(**r, setting=sp["name"], seed=sd, group=sp["group"], narrow=sp["narrow"],
                                E_v9=b["E_eff"], D_v9=b["drift"], E_silo=rf["E_sharp"] * rf["f_eff"], D_silo=rf["drift"]))

    g1_E_v9 = float(np.sqrt(np.mean([(r["E_v9"] - r["E_fl"]) ** 2 for r in p1_runs])))
    g1_E_silo = float(np.sqrt(np.mean([(r["E_silo"] - r["E_fl"]) ** 2 for r in p1_runs])))
    g1_D_v9 = log_stats([r["D_v9"] / r["gs_D"] for r in p1_runs])
    g1_D_silo = log_stats([r["D_silo"] / r["gs_D"] for r in p1_runs])
    e2_n = float(np.mean([r["E_fl"] for r in p1_runs if r["setting"] == "s2d_W8"]))
    e2_w = float(np.mean([r["E_fl"] for r in p1_runs if r["setting"] == "s2d_W28"]))
    d2_n = float(np.mean([r["gs_D"] for r in p1_runs if r["setting"] == "s2d_W8"]))
    d2_w = float(np.mean([r["gs_D"] for r in p1_runs if r["setting"] == "s2d_W28"]))
    e3_n = float(np.mean([r["E_fl"] for r in p1_runs if r["setting"] == "cyl_R4"]))
    e3_w = float(np.mean([r["E_fl"] for r in p1_runs if r["setting"] == "cyl_R7"]))
    d3_n = float(np.mean([r["gs_D"] for r in p1_runs if r["setting"] == "cyl_R4"]))
    d3_w = float(np.mean([r["gs_D"] for r in p1_runs if r["setting"] == "cyl_R7"]))
    g1_pass = bool(g1_E_silo < g1_E_v9 and g1_D_silo["rms"] < g1_D_v9["rms"]
                   and e2_n > e2_w and d2_w > d2_n and e3_n > e3_w and d3_w > d3_n)

    # Part 2: 3D Porosity dilation
    p2_by = {}
    for sp in pred["part2_porosity"]:
        for sd in sp["seeds"]:
            r = measure_run(os.path.join(RUNS, "n75_3d", f"{sp['name']}_s{sd}"))
            p2_by.setdefault((sp["pair"], sd), {})[sp["role"]] = r

    p2_pairs = []
    for (pk, sd), d in sorted(p2_by.items()):
        sh, sp = d["sharp"], d["spread"]
        dil_obs = float((sp["h_fl"] - sh["h_fl"]) / sh["h_fl"])
        f_obs = float(sp["E_fl"] / sh["E_fl"]) if sh["E_fl"] > 0 else float("nan")
        b = v9.predict_v9(3, sp["G"], sp["om"], sp["mw"], sp["mu"], sh["H_db"], sp["W"], sp["kn"])
        rf = fg74.predict_v9_refined(3, sp["G"], sp["om"], sp["mw"], sp["mu"], sh["H_db"], sp["W"], sp["kn"],
                                     is_cyl=False, use_silo=True, use_porosity=True, use_mu_cage=True, use_dLsp=True)
        p2_pairs.append(dict(
            pair=pk, seed=sd, W=sp["W"], mw=sp["mw"], H=sh["H_db"],
            dil_obs=dil_obs, dil_v9=b["dil"], dil_poros=rf["dil"],
            f_obs=f_obs, f_v9=b["f_eff"], f_poros=rf["f_eff"],
            sp_gsD=sp["gs_D"], D_v9=b["drift"], D_ref=rf["drift"],
        ))
    g2_dil_v9 = float(np.sqrt(np.mean([(p["dil_v9"] - p["dil_obs"]) ** 2 for p in p2_pairs])))
    g2_dil_por = float(np.sqrt(np.mean([(p["dil_poros"] - p["dil_obs"]) ** 2 for p in p2_pairs])))
    g2_D_v9 = log_stats([p["D_v9"] / p["sp_gsD"] for p in p2_pairs])
    g2_D_ref = log_stats([p["D_ref"] / p["sp_gsD"] for p in p2_pairs])
    g2_pass = bool(g2_dil_por < g2_dil_v9 and g2_dil_por <= 0.025 and g2_D_ref["rms"] < g2_D_v9["rms"])

    # Part 3: Low-mu frictional cage-locking
    p3_runs = []
    for sp in pred["part3_lowmu"]:
        sub = "n75_2d" if sp["dim"] == 2 else "n75_3d"
        for sd in sp["seeds"]:
            r = measure_run(os.path.join(RUNS, sub, f"{sp['name']}_s{sd}"))
            b = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_lg"], r["W"], r["kn"])
            rf = fg74.predict_v9_refined(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_lg"], r["W"], r["kn"],
                                         is_cyl=False, use_silo=True, use_porosity=True, use_mu_cage=True, use_dLsp=False)
            p3_runs.append(dict(**r, setting=sp["name"], seed=sd,
                                E_v9=b["E_eff"], D_v9=b["drift"], E_ref=rf["E_sharp"] * rf["f_eff"], D_ref=rf["drift"]))
    g4_E_v9 = float(np.sqrt(np.mean([(r["E_v9"] - r["E_lg"]) ** 2 for r in p3_runs])))
    g4_E_ref = float(np.sqrt(np.mean([(r["E_ref"] - r["E_lg"]) ** 2 for r in p3_runs])))
    g4_D_v9 = log_stats([r["D_v9"] / max(r["lg_D"], 1e-4) for r in p3_runs])
    g4_D_ref = log_stats([r["D_ref"] / max(r["lg_D"], 1e-4) for r in p3_runs])
    g4_pass = bool(g4_E_ref < g4_E_v9 and g4_E_ref <= 0.12 and g4_D_ref["rms"] < g4_D_v9["rms"])

    # Part 4: Low-Gamma stiff rebound probe
    p4_runs = []
    for sp in pred["part4_rebound"]:
        for sd in sp["seeds"]:
            r = measure_run(os.path.join(RUNS, "n75_2d", f"{sp['name']}_s{sd}"))
            b = v9.predict_v9(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_lg"], r["W"], r["kn"])
            p4_runs.append(dict(**r, setting=sp["name"], seed=sd, stiff=sp["stiff"],
                                L_v9=b["lag"], E_v9=b["E_eff"], D_v9=b["drift"]))
    e_stiff = float(np.mean([r["E_lg"] for r in p4_runs if r["stiff"]]))
    e_mod = float(np.mean([r["E_lg"] for r in p4_runs if not r["stiff"]]))
    g3_L_v9 = log_stats([r["L_v9"] / r["lg_L"] for r in p4_runs])
    g3_pass = bool((e_mod - e_stiff) >= 0.08 and g3_L_v9["rms"] <= 1.35)

    scores = dict(
        G1=dict(pass_=g1_pass, E_v9_rmse=g1_E_v9, E_silo_rmse=g1_E_silo, D_v9=g1_D_v9, D_silo=g1_D_silo,
                slab2d=dict(E_W8=e2_n, E_W28=e2_w, D_W8=d2_n, D_W28=d2_w),
                cyl3d=dict(E_R4=e3_n, E_R7=e3_w, D_R4=d3_n, D_R7=d3_w)),
        G2=dict(pass_=g2_pass, dil_v9_rms=g2_dil_v9, dil_poros_rms=g2_dil_por, D_v9=g2_D_v9, D_ref=g2_D_ref),
        G3=dict(pass_=g3_pass, E_stiff_2e6=e_stiff, E_mod_3e5=e_mod, dE_mod_minus_stiff=float(e_mod - e_stiff), L_v9=g3_L_v9),
        G4=dict(pass_=g4_pass, E_v9_rmse=g4_E_v9, E_ref_rmse=g4_E_ref, D_v9=g4_D_v9, D_ref=g4_D_ref),
        n_pass=int(sum([g1_pass, g2_pass, g3_pass, g4_pass])),
        n_total=4,
    )
    out = dict(scores=scores, part1_runs=p1_runs, part2_pairs=p2_pairs, part3_runs=p3_runs, part4_runs=p4_runs)
    out_path = os.path.join(ROOT, "results/four_gaps_blind.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)

    print(f"=== Note 75 Strict Pre-Registered Score: {scores['n_pass']}/{scores['n_total']} PASS ===")
    print(f"  G1 ({'PASS' if g1_pass else 'FAIL'}): Silo E rmse {g1_E_v9:.4f}->{g1_E_silo:.4f}, D rms x{g1_D_v9['rms']:.3f}->x{g1_D_silo['rms']:.3f} | 2D E {e2_n:.2f} vs {e2_w:.2f} D {d2_n:.3f} vs {d2_w:.3f} | 3D cyl E {e3_n:.2f} vs {e3_w:.2f} D {d3_n:.3f} vs {d3_w:.3f}")
    print(f"  G2 ({'PASS' if g2_pass else 'FAIL'}): 3D Poros dil rms {g2_dil_v9:.4f}->{g2_dil_por:.4f}, sp D rms x{g2_D_v9['rms']:.3f}->x{g2_D_ref['rms']:.3f}")
    print(f"  G3 ({'PASS' if g3_pass else 'FAIL'}): Low-G rebound E(2e6)={e_stiff:.2f} vs E(3e5)={e_mod:.2f} (dE={e_mod-e_stiff:+.2f}), L_v9 rms=x{g3_L_v9['rms']:.3f}")
    print(f"  G4 ({'PASS' if g4_pass else 'FAIL'}): Low-mu E rmse {g4_E_v9:.4f}->{g4_E_ref:.4f}, D rms x{g4_D_v9['rms']:.3f}->x{g4_D_ref['rms']:.3f}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--preregister", action="store_true")
    args = ap.parse_args()
    if args.preregister:
        preregister()
    else:
        score()
