#!/usr/bin/env python3
"""Note 66: blind test of X*(Gamma, gap, D) as impact-wave collision with takeoff
(phi_w* = Delta_phi_clear / 2.1), causal gap/d shift in 2D and 3D, and the
cycle-to-cycle gap(k) -> phi_T(k+1) memory flip.

usage: python3 analysis/xstar_collision_blind.py   (writes results/xstar_collision_blind.json)
"""
import glob, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lagrangian
import return_map as rm
from lib import load_meta, load_phase
from skips import cycle_ids
from giveback_flight import segments

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n66")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

COLLISION_FACTOR = 2.1  # frozen from 222 sharp controls in results/note66_predictions.json


def rise_and_edges(r):
    """Backward-from-peak rise (fixes bin-0 wrap) plus peak kp and falling edge kfall (flr <= 0.5)."""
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
    kfall = kp
    for k in range(1, nb):
        if f[(kp + k) % nb] <= 0.5:
            kfall = (kp + k) % nb
            break
    return int(rb), int(k0), int(kp), int(kfall), float(f[kp])


def measure_run(r):
    m = load_meta(r)
    ph = load_phase(r, m)
    dim = int(m.get("dim", 2))
    G = float(m["Gamma"])
    om = float(m["omega"])
    A = G / (om * om)
    kn = float(m["kn"])
    cnt = np.maximum(ph["cnt"][:, 0], 1e-9)
    H = float(2.0 * np.min(ph["com"][:, 0] / cnt))
    c_rat = 0.629 if dim == 2 else 0.629 / math.sqrt(69.0 / 40.0)
    phi_w = float(2.0 * H * om / (c_rat * math.sqrt(kn)))
    pw47 = float(math.pi / (4.0 * (G - 1.0)))
    xr_meas = float(phi_w / pw47)

    rb, k0, kp, kfall, fpk = rise_and_edges(r)
    phi0_deg = math.degrees(math.asin(1.0 / G))
    cl_kp_deg = float((phi0_deg - kp * 7.5) % 360.0)
    d50_deg = float(((kfall * 7.5 - phi0_deg + 180.0) % 360.0) - 180.0)
    cls = rm.landing_class(rb)

    # Return map gap(k) -> phi_T(k+1) -> gap(k+1) using Note 54's 0.3 d bottom crossings
    F = lagrangian.frames(r, m)
    ids = cycle_ids(r, m)
    bot = np.percentile(F[..., 1], 5, axis=2)
    rest = float(np.median(bot.min(1)))
    phiT, gap = [], []
    for s in segments(ids):
        P = np.concatenate([F[c, :48] for c in s] + [F[s[-1], 48:]])
        b = np.percentile(P[..., 1], 5, axis=1) - rest
        for a, e in rm.stretches(b):
            ia, ie = int(round(a)), int(round(e))
            if ie <= ia + 1:
                continue
            phiT.append((a % 48) * (2.0 * math.pi / 48.0))
            gap.append(float(b[ia:ie + 1].max()))
    n_fl = len(gap)
    if n_fl >= 15:
        phiT = np.array(phiT)
        gap = np.array(gap)
        med = float(np.median(phiT))
        dT = ((phiT - med + math.pi) % (2.0 * math.pi)) - math.pi
        g_rel = gap / max(float(np.mean(gap)), 1e-6)
        s_gT = float(np.cov(g_rel[:-1], dT[1:])[0, 1] / max(float(np.var(g_rel[:-1])), 1e-9))
        s_Tg = float(np.cov(dT, g_rel)[0, 1] / max(float(np.var(dT)), 1e-9))
        lam_g = float(s_gT * s_Tg)
        r_gT = float(rm.spearman(g_rel[:-1], dT[1:]))
        sd_T_deg = float(np.std(dT) * 180.0 / math.pi)
    else:
        s_gT = s_Tg = lam_g = r_gT = sd_T_deg = None

    nm = os.path.relpath(r, RUNS)
    base = os.path.basename(r)
    # name format: n66_2d_G32_g08_x070_s71 -> ladder = n66_2d_G32_g08, xr_tag = x070
    parts = base.split("_")
    ladder = "_".join(parts[:4])
    xr_tag = parts[4]
    xr_target = int(xr_tag[1:]) / 100.0
    return dict(
        name=nm, ladder=ladder, xr_target=xr_target, dim=dim, G=G, om=om,
        gap_id=float(rm.ideal_gap_max(G, A)), H=H, kn=kn, phi_w=phi_w, pw47=pw47, xr_meas=xr_meas,
        rise=rb, cls=cls, kp_deg=kp * 7.5, cl_kp_deg=cl_kp_deg, d50_deg=d50_deg, fpk=fpk,
        n_flights=n_fl, sd_T_deg=sd_T_deg, s_gT=s_gT, lam_g=lam_g, r_gT=r_gT,
    )


def main():
    run_paths = sorted(p[:-8] for d in ("n66", "n66_3d") for p in glob.glob(os.path.join(RUNS, d, "*.pstrobe")))
    R = [measure_run(r) for r in run_paths]

    # Compute each ladder's stiff control (xr_target == 0.40) mean clearance cl_kp_deg
    ctrl_cl = {}
    for lad in sorted(set(x["ladder"] for x in R)):
        cs = [x["cl_kp_deg"] for x in R if x["ladder"] == lad and abs(x["xr_target"] - 0.40) < 0.02]
        ctrl_cl[lad] = float(np.mean(cs)) if cs else None

    for x in R:
        cl_deg = ctrl_cl[x["ladder"]]
        x["ctrl_cl_deg"] = cl_deg
        x["pw_star_coll"] = float(math.radians(cl_deg) / COLLISION_FACTOR) if cl_deg is not None else None
        x["pred_coll"] = ("spread" if x["phi_w"] > x["pw_star_coll"] else "sharp") if x["pw_star_coll"] is not None else None
        x["pred_n47"] = "spread" if x["phi_w"] > x["pw47"] else "sharp"
        print("%-34s %dD G%.1f gap%4.1f xr%.2f pw%.3f(c*%.3f 47:%.3f) rise%2d %-7s cl%5.1f d50%+5.1f r_gT%s lam%s" % (
            x["name"], x["dim"], x["G"], x["gap_id"], x["xr_meas"], x["phi_w"],
            x["pw_star_coll"] or 0.0, x["pw47"], x["rise"], x["cls"], x["cl_kp_deg"], x["d50_deg"],
            "%+.2f" % x["r_gT"] if x["r_gT"] is not None else "  nan",
            "%+.2f" % x["lam_g"] if x["lam_g"] is not None else "  nan"))

    S = dict(n_runs=len(R), ctrl_cl_deg=ctrl_cl)

    # C1: clearance shrinkage at Gamma = 3.2 (2D & 3D) vs invariance at Gamma = 2.1 (2D)
    d_cl_2d_32 = ctrl_cl["n66_2d_G32_g08"] - ctrl_cl["n66_2d_G32_g64"]
    d_cl_3d_32 = ctrl_cl["n66_3d_G32_g08"] - ctrl_cl["n66_3d_G32_g64"]
    d_cl_2d_21 = ctrl_cl["n66_2d_G21_g08"] - ctrl_cl["n66_2d_G21_g32"]
    S["C1"] = dict(
        d_cl_2d_G32=d_cl_2d_32, d_cl_3d_G32=d_cl_3d_32, d_cl_2d_G21=d_cl_2d_21,
        pass_=bool(d_cl_2d_32 >= 10.0 and d_cl_3d_32 >= 10.0 and abs(d_cl_2d_21) <= 10.0),
    )

    # C2: collision rule vs Note 47 on non-control clear runs (xr > 0.5)
    test_clr = [x for x in R if x["xr_target"] > 0.5 and x["cls"] in ("sharp", "spread")]
    ok_coll = sum(x["pred_coll"] == x["cls"] for x in test_clr)
    ok_n47 = sum(x["pred_n47"] == x["cls"] for x in test_clr)
    acc_coll = ok_coll / len(test_clr) if test_clr else 0.0
    acc_n47 = ok_n47 / len(test_clr) if test_clr else 0.0
    disagree = [x for x in test_clr if x["pred_coll"] != x["pred_n47"]]
    S["C2"] = dict(
        n_clear=len(test_clr), ok_coll=ok_coll, acc_coll=acc_coll, ok_n47=ok_n47, acc_n47=acc_n47,
        n_disagree=len(disagree),
        disagree_coll_right=sum(x["pred_coll"] == x["cls"] for x in disagree),
        disagree_n47_right=sum(x["pred_n47"] == x["cls"] for x in disagree),
        pass_=bool(acc_coll >= 0.85 and acc_coll > acc_n47),
    )

    # C3: gap/d shift of X* at xr in {0.70, 0.95}
    def mid_stats(lad):
        sub = [x for x in R if x["ladder"] == lad and x["xr_target"] in (0.70, 0.95)]
        return float(np.mean([x["rise"] for x in sub])), int(sum(x["cls"] == "spread" for x in sub))
    r2_08, s2_08 = mid_stats("n66_2d_G32_g08")
    r2_64, s2_64 = mid_stats("n66_2d_G32_g64")
    r3_08, s3_08 = mid_stats("n66_3d_G32_g08")
    r3_64, s3_64 = mid_stats("n66_3d_G32_g64")
    r1_08, s1_08 = mid_stats("n66_2d_G21_g08")
    r1_32, s1_32 = mid_stats("n66_2d_G21_g32")
    S["C3"] = dict(
        d_rise_2d_G32=r2_64 - r2_08, spread_2d_G32=[s2_08, s2_64],
        d_rise_3d_G32=r3_64 - r3_08, spread_3d_G32=[s3_08, s3_64],
        d_rise_2d_G21=r1_32 - r1_08, spread_2d_G21=[s1_08, s1_32],
        pass_=bool((r2_64 - r2_08) >= 4.0 and s2_64 > s2_08
                   and (r3_64 - r3_08) >= 4.0 and s3_64 > s3_08
                   and abs(r1_32 - r1_08) <= 3.0),
    )

    # C4: d50 >= 15 deg across all clear runs among the 48 runs
    all_clr = [x for x in R if x["cls"] in ("sharp", "spread")]
    ok_d50 = sum((x["d50_deg"] >= 15.0) == (x["cls"] == "spread") for x in all_clr)
    acc_d50 = ok_d50 / len(all_clr) if all_clr else 0.0
    S["C4"] = dict(
        n_clear=len(all_clr), ok_d50=ok_d50, acc_d50=acc_d50,
        med_d50_sharp=float(np.median([x["d50_deg"] for x in all_clr if x["cls"] == "sharp"])),
        med_d50_spread=float(np.median([x["d50_deg"] for x in all_clr if x["cls"] == "spread"])),
        pass_=bool(acc_d50 >= 0.85),
    )

    # C5: cycle-to-cycle gap(k) -> phi_T(k+1) memory flip
    sh_m = [x for x in all_clr if x["cls"] == "sharp" and x["r_gT"] is not None]
    sp_m = [x for x in all_clr if x["cls"] == "spread" and x["r_gT"] is not None]
    med_r_sh = float(np.median([x["r_gT"] for x in sh_m])) if sh_m else None
    med_l_sh = float(np.median([x["lam_g"] for x in sh_m])) if sh_m else None
    med_r_sp = float(np.median([x["r_gT"] for x in sp_m])) if sp_m else None
    med_l_sp = float(np.median([x["lam_g"] for x in sp_m])) if sp_m else None
    frac_sp_pos = float(np.mean([x["r_gT"] > 0 for x in sp_m])) if sp_m else None
    S["C5"] = dict(
        n_sharp=len(sh_m), n_spread=len(sp_m),
        med_r_sharp=med_r_sh, med_lam_sharp=med_l_sh,
        med_r_spread=med_r_sp, med_lam_spread=med_l_sp, frac_spread_pos=frac_sp_pos,
        pass_=bool(med_r_sh is not None and med_r_sp is not None
                   and med_r_sh <= 0.15 and med_l_sh >= -0.10
                   and med_r_sp >= 0.30 and frac_sp_pos >= 0.75 and med_l_sp <= -0.20),
    )

    S["passed"] = sum(int(S[k]["pass_"]) for k in ("C1", "C2", "C3", "C4", "C5"))
    S["total"] = 5

    print("\n=== SCORES ===")
    print(json.dumps(S, indent=1))
    json.dump(dict(scores=S, runs=R),
              open(os.path.join(ROOT, "results/xstar_collision_blind.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
