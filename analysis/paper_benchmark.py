#!/usr/bin/env python3
"""Reproducible verification benchmark for all quantitative results in the paper.

Reads ONLY committed files in ``results/*.json`` (no raw ``runs/`` required) and
evaluates the standalone unified model ``analysis/convection_law.py`` alongside
pre-registered blind suites and published experimental benchmarks.

Writes ``results/paper_summary.json`` and prints every table cited in the paper.

Usage:
  python3 analysis/paper_benchmark.py
"""
from __future__ import annotations

import json
import math
import os
import re
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "analysis"))
import convection_law as cl


def load_json(relpath: str):
    with open(os.path.join(ROOT, relpath)) as f:
        return json.load(f)


def log_stats(ratios) -> dict:
    a = np.asarray(ratios, dtype=float)
    a = a[np.isfinite(a) & (a > 0.0)]
    l = np.log(a)
    return dict(
        n=int(len(a)),
        median=float(np.exp(np.median(l))),
        rms=float(np.exp(np.sqrt(np.mean(l * l)))),
    )


def _parse_b6_geom(g: str) -> tuple[float, bool]:
    m = re.search(r"W=(\d+)", g)
    if m:
        return float(m.group(1)), False
    m = re.search(r"R=(\d+)", g)
    return (2.0 * float(m.group(1)), True) if m else (20.0, False)


def evaluate_corpus_and_blind6() -> dict:
    v7 = load_json("results/law_v7_check.json")
    b6 = load_json("results/blind6_check.json")
    out = {}

    for label, variant in (("law_v8_fitted", None), ("law_v9_frozen", "v9"), ("law_v9_refined", "refined")):
        all139, d2, d3, sharp, spread, cyl8, width6, lag139 = ([] for _ in range(8))
        for r in v7:
            dim, G, om, mw = int(r["dim"]), float(r["G"]), float(r["om"]), float(r["mw"])
            H, kn = float(r["H"]), float(r["kn"])
            W = float(r.get("W", 20.0 if dim == 2 else 12.0))
            name = r.get("name", "")
            is_cyl = name.startswith("cyl/")
            obs_d = abs(float(r["drift"]))
            obs_l = abs(float(r["lag"]))
            if variant is None:
                pred_d = abs(float(r["v8"]))
                pred_l = abs(float(r["lag_v7"]))
                is_sp = cl.predict(dim, G, om, mw, 0.5, H, W, kn, is_cyl=is_cyl, variant="v9")["w_spread"] >= 0.5
            else:
                pr = cl.predict(dim, G, om, mw, 0.5, H, W, kn, is_cyl=is_cyl, hertz=False, variant=variant)
                pred_d = pr["drift"]
                pred_l = pr["lag"]
                is_sp = pr["w_spread"] >= 0.5
            rat = pred_d / obs_d
            all139.append(rat)
            lag139.append(pred_l / obs_l)
            (d2 if dim == 2 else d3).append(rat)
            (spread if is_sp else sharp).append(rat)
            if is_cyl:
                cyl8.append(rat)
            if name.startswith("width/"):
                width6.append(rat)

        eb6 = []
        for r in b6:
            dim = int(r["dim"])
            W, is_cyl = _parse_b6_geom(r["geometry"])
            obs_d = abs(float(r["drift"]))
            if variant is None:
                pred_d = abs(float(r["v8_at_H"]))
            else:
                pr = cl.predict(dim, float(r["Gamma"]), float(r["omega"]), float(r["muw"]), 0.5,
                                float(r["H"]), W, float(r["kn"]), is_cyl=is_cyl, hertz=False, variant=variant)
                pred_d = pr["drift"]
            eb6.append(pred_d / obs_d)

        out[label] = dict(
            all139=log_stats(all139),
            d2=log_stats(d2),
            d3=log_stats(d3),
            sharp=log_stats(sharp),
            spread=log_stats(spread),
            cyl8=log_stats(cyl8),
            width6=log_stats(width6),
            lag139=log_stats(lag139),
            blind6=log_stats(eb6),
        )
    return out


def summarize_blind_suites() -> dict:
    v9_full = load_json("results/law_v9_full_corpus.json")
    fg74 = load_json("results/four_gaps_diag.json")
    x68 = load_json("results/xstar_ballistic_fp_blind.json")
    n70 = load_json("results/law_v9_blind.json")
    n72 = load_json("results/hertz_v9_blind.json")
    n73 = load_json("results/hertz_kov_and_restitution.json")
    n75 = load_json("results/four_gaps_blind.json")
    exp9 = load_json("results/experiments_v9.json")

    # Compute exact Hertz all-16 stats from Note 73
    h_runs = n73["part_a_runs"]
    h_all_L = log_stats([r["L_v9"] / r["db_L"] for r in h_runs])
    h_all_D_v9 = log_stats([r["D_v9"] / r["gs_D"] for r in h_runs])
    h_all_D_v8 = log_stats([r["D_v8"] / r["gs_D"] for r in h_runs])
    h_sp_D_v9 = log_stats([r["D_v9"] / r["gs_D"] for r in h_runs if r["role"] == "spread"])
    h_sp_D_v8 = log_stats([r["D_v8"] / r["gs_D"] for r in h_runs if r["role"] == "spread"])
    h_sh_D_v9 = log_stats([r["D_v9"] / r["gs_D"] for r in h_runs if r["role"] == "sharp"])
    h_sh_D_v8 = log_stats([r["D_v8"] / r["gs_D"] for r in h_runs if r["role"] == "sharp"])

    # Compute Note 70 Part 1 spread drift under refined Law v9 (with porosity + silo + dL_sp)
    n70_by_name = {r["name"]: r for r in n70["part1_runs"]}
    n70_sp_ref = []
    for p in n70["part1_pairs"]:
        sp = n70_by_name[p["spread"]]
        pref = cl.predict(sp["dim"], sp["G"], sp["om"], sp["muw"], sp["mu"], p["H"], sp["W"], sp["kn"],
                          is_cyl=False, hertz=False, variant="refined")
        n70_sp_ref.append(pref["drift"] / p["sp_D_obs"])

    return dict(
        height_bands=v9_full["giveback_bands"],
        all_clear_landings=v9_full["all_clear_landings"],
        note68_xstar_blind=dict(
            strict_score=f"{x68['scores']['n_pass']}/{x68['scores']['n_total']}",
            disagreement_acc_fp=x68["scores"]["B4"],
            all_test_acc=x68["scores"]["B3"],
        ),
        note70_v9_blind=dict(
            strict_score=f"{sum(1 for k in ('V1','V2','V3','V4','V5') if n70['scores'][k]['pass_'])}/5",
            all_24_v9=n70["scores"]["V1"]["all_v9"],
            all_24_n53=n70["scores"]["V1"]["all_n53"],
            all_24_v8=n70["scores"]["V1"]["all_v8"],
            spread_12_v9=n70["scores"]["V2"]["spread_v9"],
            spread_12_refined_posthoc=log_stats(n70_sp_ref),
            spread_12_v8=n70["scores"]["V2"]["spread_v8"],
            dil_rms_v9=n70["scores"]["V3"]["rms_v9"],
            dil_rms_n65=n70["scores"]["V3"]["rms_65"],
            f_rms_v9=float(math.exp(n70["scores"]["V4"]["rms_log_f_v9"])),
            xstar_disagree=n70["scores"]["V5"],
        ),
        note72_soft_lag_blind=dict(
            strict_score=f"{sum(1 for k in ('H1','H2','H3','H4','L1','L2') if n72['scores'][k]['pass_'])}/6",
            lin_12_L_v9=n72["scores"]["L1"]["dbL_v9"],
            lin_12_L_cand=n72["scores"]["L1"]["dbL_cand"],
            lin_12_D_v9=n72["scores"]["L2"]["gsD_v9"],
            lin_12_D_cand=n72["scores"]["L2"]["gsD_cand"],
            lin_12_D_v8=n72["scores"]["L2"]["gsD_v8"],
        ),
        note73_hertz_and_restitution_blind=dict(
            strict_score=f"{sum(1 for k in ('K1','K2','K3','K4','R1','R2') if n73['scores'][k]['pass_'])}/6",
            hertz_all16_L_v9=h_all_L,
            hertz_all16_D_v9=h_all_D_v9,
            hertz_all16_D_v8=h_all_D_v8,
            hertz_sharp8_D_v9=h_sh_D_v9,
            hertz_sharp8_D_v8=h_sh_D_v8,
            hertz_spread8_D_v9=h_sp_D_v9,
            hertz_spread8_D_v8=h_sp_D_v8,
            hertz_xstar_clear=dict(
                ok=sum(
                    1 for r in h_runs
                    if r["landing"] in ("sharp", "spread")
                    and ((r["landing"] == "spread") == (cl.predict(r["dim"], r["G"], r["om"], r["mw"], r["mu"], r["H_db"], r["W"], r["kn"], hertz=True, variant="v9")["w_spread"] >= 0.5))
                ),
                n=sum(1 for r in h_runs if r["landing"] in ("sharp", "spread")),
            ),
            hertz_dil_rms=n73["scores"]["K3"]["dil_rms"],
            restitution_12=n73["scores"]["R2"],
            restitution_spread=n73["scores"]["R1"],
        ),
        note75_four_gaps_blind=dict(
            strict_score=f"{n75['scores']['n_pass']}/{n75['scores']['n_total']}",
            G1_silo=n75["scores"]["G1"],
            G2_porosity_3d=n75["scores"]["G2"],
            G3_lowG_rebound=n75["scores"]["G3"],
            G4_low_mu=n75["scores"]["G4"],
        ),
        archive_diagnostics_note74=dict(
            porosity_in_sample_n64_n65=fg74["gap2_porosity_dilation"]["in_sample_n64_n65"],
            porosity_retro_n67_n70=fg74["gap2_porosity_dilation"]["retro_n67_n70"],
            low_mu_archive=fg74["gap4_low_mu_cage"],
        ),
        experiments_zero_tuning=dict(
            yamada_grid_d08_mw05_sharp=exp9["yamada_grid_summary"]["d0.8_mw0.5_sharp"],
            yamada_power_laws_d08_mw05_sharp=exp9["yamada_power_laws_d08_mw05"]["sharp"],
            yamada_stated=exp9["yamada_stated"],
            garcimartin_ratios=exp9["garcimartin"],
            cyl_dem_3d=dict(v8=exp9["cyl_dem_3d"]["v8"], v9=exp9["cyl_dem_3d"]["v9"]),
        ),
    )


def main() -> None:
    corpus = evaluate_corpus_and_blind6()
    suites = summarize_blind_suites()
    summary = dict(corpus=corpus, suites=suites)
    out_path = os.path.join(ROOT, "results/paper_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=1)

    print("=== TABLE 1: 139-RUN CORPUS + BLIND6 + CYLINDERS (Drift RMS) ===")
    for k in ("law_v8_fitted", "law_v9_frozen", "law_v9_refined"):
        c = corpus[k]
        print(
            f"  {k:<15} all139=x{c['all139']['rms']:.3f} (med x{c['all139']['median']:.2f}) | "
            f"2D=x{c['d2']['rms']:.3f} 3D=x{c['d3']['rms']:.3f} | "
            f"cyl8=x{c['cyl8']['rms']:.3f} | blind6=x{c['blind6']['rms']:.3f}"
        )

    print("\n=== TABLE 2: PRE-REGISTERED BLIND SUITES ===")
    print(f"  Note 28 blind6 (9 runs):         v8 x{corpus['law_v8_fitted']['blind6']['rms']:.3f} | v9 x{corpus['law_v9_frozen']['blind6']['rms']:.3f} | v9+ x{corpus['law_v9_refined']['blind6']['rms']:.3f}")
    print(f"  Note 68 X* blind ({suites['note68_xstar_blind']['strict_score']}):          disagreements {suites['note68_xstar_blind']['disagreement_acc_fp']['fp_wins']}/{suites['note68_xstar_blind']['disagreement_acc_fp']['n_dis']} vs {suites['note68_xstar_blind']['disagreement_acc_fp']['n47_wins']}/{suites['note68_xstar_blind']['disagreement_acc_fp']['n_dis']} Note 47")
    n70 = suites["note70_v9_blind"]
    print(f"  Note 70 v9 end-to-end ({n70['strict_score']}):    all24 v9 x{n70['all_24_v9']['rms']:.3f} vs v8 x{n70['all_24_v8']['rms']:.3f} | sp12 v9 x{n70['spread_12_v9']['rms']:.3f} (v9+ x{n70['spread_12_refined_posthoc']['rms']:.3f}) | X* {n70['xstar_disagree']['ok_v9']}/{n70['xstar_disagree']['n_clear']}")
    n72 = suites["note72_soft_lag_blind"]
    print(f"  Note 72 soft-bed dL_sp ({n72['strict_score']}):   lin12 D v9 x{n72['lin_12_D_v9']['rms']:.3f} -> v9+dLsp x{n72['lin_12_D_cand']['rms']:.3f} (v8 x{n72['lin_12_D_v8']['rms']:.3f})")
    n73 = suites["note73_hertz_and_restitution_blind"]
    print(f"  Note 73 Hertz+rest ({n73['strict_score']}):       Hertz16 L x{n73['hertz_all16_L_v9']['rms']:.3f} D x{n73['hertz_all16_D_v9']['rms']:.3f} (v8 x{n73['hertz_all16_D_v8']['rms']:.3f}), X* {n73['hertz_xstar_clear']['ok']}/{n73['hertz_xstar_clear']['n']} | Rest12 D x{n73['restitution_12']['D_v9']['rms']:.3f}")
    n75 = suites["note75_four_gaps_blind"]
    print(f"  Note 75 four gaps ({n75['strict_score']}):        G2 dil {n75['G2_porosity_3d']['dil_v9_rms']:.4f}->{n75['G2_porosity_3d']['dil_poros_rms']:.4f}, D x{n75['G2_porosity_3d']['D_v9']['rms']:.3f}->x{n75['G2_porosity_3d']['D_ref']['rms']:.3f} | G4 E {n75['G4_low_mu']['E_v9_rmse']:.4f}->{n75['G4_low_mu']['E_ref_rmse']:.4f}")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
