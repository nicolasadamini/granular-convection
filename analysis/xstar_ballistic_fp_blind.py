#!/usr/bin/env python3
"""Note 68: settings-only blind 2D/3D test of X*(Gamma, gap, D) from the pure-gravity
delayed-takeoff ballistic fixed point:
  phi_T = max(phi_0, phi_L(Gamma, phi_T) + dstop(gap_rb) - 2*pi)
  dstop(gap_rb) = 57.0 + 55.0 / (1 + gap_rb / 2.0)  [deg]
  cl_FP = (phi_0 + 2*pi) - phi_L,   phi_w*_FP = radians(cl_FP) / 2.1.

usage: python3 analysis/xstar_ballistic_fp_blind.py   (writes results/xstar_ballistic_fp_blind.json)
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
if not os.path.isdir(os.path.join(RUNS, "n68")):
    alt = "/Users/nicolasadamini/Dev/granular-convection/runs"
    if os.path.isdir(alt):
        RUNS = alt

# Frozen constants (committed in results/note68_predictions.json before any run started)
DSTOP_0 = 57.0
DSTOP_C = 55.0
DSTOP_G0 = 2.0
COLLISION_FACTOR = 2.1


def dstop_deg(gap_rb):
    return float(DSTOP_0 + DSTOP_C / (1.0 + max(gap_rb, 0.0) / DSTOP_G0))


def rb_gap_over_A(G):
    phi0 = math.asin(1.0 / G)
    phis = np.linspace(phi0, phi0 + 2.35 * math.pi, 400)
    dts = phis - phi0
    gaps = np.sin(phi0) + np.cos(phi0) * dts - 0.5 * dts * dts / G - np.sin(phis)
    pos = np.where(gaps[1:] <= 0)[0]
    end = int(pos[0]) + 1 if len(pos) else len(phis) - 1
    return float(np.max(gaps[:end]))


def solve_ballistic_fp(G, gap_rb):
    """Pure gravity (g = 1.0) delayed-takeoff ballistic fixed point."""
    phi0 = math.asin(1.0 / G)
    ds_rad = math.radians(dstop_deg(gap_rb))
    phiT = phi0
    phiL = phi0 + math.pi
    for _ in range(40):
        phis = np.linspace(phiT, phiT + 2.35 * math.pi, 400)
        dts = phis - phiT
        gaps = np.sin(phiT) + np.cos(phiT) * dts - 0.5 * dts * dts / G - np.sin(phis)
        pos = np.where(gaps[1:] <= 0)[0]
        if len(pos):
            i = int(pos[0]) + 1
            g0, g1 = float(gaps[i - 1]), float(gaps[i])
            phiL = float(phis[i - 1] + (phis[i] - phis[i - 1]) * g0 / max(g0 - g1, 1e-12))
        else:
            phiL = float(phis[-1])
        phiT_new = max(phi0, phiL + ds_rad - 2.0 * math.pi)
        phiT = 0.5 * phiT + 0.5 * phiT_new
    cl_deg = float(math.degrees((phi0 + 2.0 * math.pi) - phiL))
    pw_star = float(math.radians(cl_deg) / COLLISION_FACTOR)
    return float(math.degrees(phiL)), float(math.degrees(phiT)), cl_deg, pw_star


def rise_and_edges(r):
    """Backward-from-peak rise (fixes bin-0 wrap) plus peak kp and falling edge kfall."""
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


def measure_run(r, ctrl_map):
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
    cl47_deg = float(math.degrees(COLLISION_FACTOR * pw47))

    gap_rb = float(rb_gap_over_A(G) * A)
    phiL_fp, phiT_fp, cl_fp_deg, pw_fp = solve_ballistic_fp(G, gap_rb)

    rb, k0, kp, kfall, fpk = rise_and_edges(r)
    phi0_deg = math.degrees(math.asin(1.0 / G))
    cl_kp_deg = float((phi0_deg - kp * 7.5) % 360.0)
    cls = rm.landing_class(rb)

    # Return map gap(k) -> phi_T(k+1) -> gap(k+1) (identical to Note 66)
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
        cT = np.median(phiT)
        phiT = ((phiT - cT + math.pi) % (2.0 * math.pi)) - math.pi + cT
        g0_arr, T1_arr = gap[:-1], phiT[1:]
        T0_arr, g0_same = phiT, gap
        s_gT = float(np.cov(g0_arr, T1_arr)[0, 1] / max(np.var(g0_arr), 1e-12))
        s_Tg = float(np.cov(T0_arr, g0_same)[0, 1] / max(np.var(T0_arr), 1e-12))
        lam_g = float(s_gT * s_Tg)
        r_gT = float(np.corrcoef(g0_arr, T1_arr)[0, 1]) if np.std(g0_arr) > 1e-9 and np.std(T1_arr) > 1e-9 else 0.0
    else:
        s_gT = lam_g = r_gT = None

    rel = os.path.relpath(r, RUNS)
    parts = rel.rsplit("_", 2)
    ladder = parts[0]
    tag = parts[1] if len(parts) >= 3 else "?"
    is_ctrl = bool(ctrl_map.get((ladder, tag), False))
    pred_fp = "spread" if phi_w > pw_fp else "sharp"
    pred_n47 = "spread" if phi_w > pw47 else "sharp"
    return dict(
        name=rel, ladder=ladder, tag=tag, is_ctrl=is_ctrl,
        dim=dim, G=G, om=om, gap_rb=gap_rb, H=H, kn=kn,
        phi_w=phi_w, pw_fp=pw_fp, pw_47=pw47,
        rise=rb, cls=cls, kp_deg=kp * 7.5,
        cl_kp_deg=cl_kp_deg, cl_fp_deg=cl_fp_deg, cl_47_deg=cl47_deg,
        phiT_fp_deg=phiT_fp, fpk=fpk,
        n_flights=n_fl, s_gT=s_gT, lam_g=lam_g, r_gT=r_gT,
        pred_fp=pred_fp, pred_n47=pred_n47,
    )


def rms(vals):
    return float(np.sqrt(np.mean(np.square(vals)))) if vals else None


def main():
    preds = json.load(open(os.path.join(ROOT, "results/note68_predictions.json")))
    ctrl_map = {}
    for lad in preds["runs"]["ladders"]:
        for lv in lad["levels"]:
            ctrl_map[(lad["ladder"], lv["tag"])] = bool(lv["ctrl"])

    run_paths = sorted(p[:-8] for d in ("n68", "n68_3d") for p in glob.glob(os.path.join(RUNS, d, "*.pstrobe")))
    R = []
    for r in run_paths:
        d = measure_run(r, ctrl_map)
        R.append(d)
        rstr = "%+.2f" % d["r_gT"] if d["r_gT"] is not None else " None"
        print("%-34s %dD G%.1f g%.1f pw%.3f(FP%.3f/47%.3f) rise%2d %-7s cl%5.1f(FP%5.1f) r_gT %s" % (
            d["name"], d["dim"], d["G"], d["gap_rb"], d["phi_w"], d["pw_fp"], d["pw_47"],
            d["rise"], d["cls"], d["cl_kp_deg"], d["cl_fp_deg"], rstr), flush=True)

    ctrls = [d for d in R if d["is_ctrl"]]
    def mean_cl(lad):
        vals = [d["cl_kp_deg"] for d in ctrls if d["ladder"] == lad]
        return float(np.mean(vals)) if vals else None

    # B1: Settings-only cl_FP across all 16 sharp controls + Gamma=3.4 positive & shrinking
    rms_cl_fp = rms([d["cl_fp_deg"] - d["cl_kp_deg"] for d in ctrls])
    rms_cl_47 = rms([d["cl_47_deg"] - d["cl_kp_deg"] for d in ctrls])
    cl_2d_34_08 = mean_cl("n68/n68_2d_G34_g08")
    cl_2d_34_64 = mean_cl("n68/n68_2d_G34_g64")
    cl_3d_34_08 = mean_cl("n68_3d/n68_3d_G34_g08")
    cl_3d_34_64 = mean_cl("n68_3d/n68_3d_G34_g64")
    sh_2d_34 = (cl_2d_34_08 - cl_2d_34_64) if (cl_2d_34_08 is not None and cl_2d_34_64 is not None) else None
    sh_3d_34 = (cl_3d_34_08 - cl_3d_34_64) if (cl_3d_34_08 is not None and cl_3d_34_64 is not None) else None
    b1_pass = bool(
        rms_cl_fp is not None and rms_cl_47 is not None
        and rms_cl_fp <= 10.0 and rms_cl_fp < rms_cl_47
        and cl_2d_34_08 is not None and cl_2d_34_08 >= 25.0
        and cl_3d_34_08 is not None and cl_3d_34_08 >= 25.0
        and sh_2d_34 is not None and sh_2d_34 >= 7.5
        and sh_3d_34 is not None and sh_3d_34 >= 7.5
    )

    # B2: 3D Gamma = 2.0 null-shift control
    cl_3d_20_10 = mean_cl("n68_3d/n68_3d_G20_g10")
    cl_3d_20_45 = mean_cl("n68_3d/n68_3d_G20_g45")
    sh_3d_20 = abs(cl_3d_20_10 - cl_3d_20_45) if (cl_3d_20_10 is not None and cl_3d_20_45 is not None) else None
    b2_pass = bool(sh_3d_20 is not None and sh_3d_34 is not None and sh_3d_20 <= 7.5 and sh_3d_20 < sh_3d_34)

    # B3: Settings-only classification on all non-control clear runs
    test_clear = [d for d in R if not d["is_ctrl"] and d["cls"] in ("sharp", "spread")]
    n_tc = len(test_clear)
    ok_fp = sum(1 for d in test_clear if d["pred_fp"] == d["cls"])
    ok_47 = sum(1 for d in test_clear if d["pred_n47"] == d["cls"])
    acc_fp = (ok_fp / n_tc) if n_tc else None
    acc_47 = (ok_47 / n_tc) if n_tc else None
    b3_pass = bool(n_tc > 0 and acc_fp >= 0.80 and acc_fp > acc_47)

    # B4: Disagreement runs (clear runs where pred_fp != pred_n47)
    all_clear = [d for d in R if d["cls"] in ("sharp", "spread")]
    dis = [d for d in all_clear if d["pred_fp"] != d["pred_n47"]]
    n_dis = len(dis)
    fp_wins = sum(1 for d in dis if d["pred_fp"] == d["cls"])
    n47_wins = sum(1 for d in dis if d["pred_n47"] == d["cls"])
    b4_pass = bool(n_dis >= 4 and fp_wins > n47_wins and (fp_wins / n_dis) >= 0.65)

    # B5: Second blind replication of gap(k) -> phi_T(k+1) memory flip
    sh_fl = [d for d in all_clear if d["cls"] == "sharp" and d["r_gT"] is not None]
    sp_fl = [d for d in all_clear if d["cls"] == "spread" and d["r_gT"] is not None]
    med_r_sh = float(np.median([d["r_gT"] for d in sh_fl])) if sh_fl else None
    med_l_sh = float(np.median([d["lam_g"] for d in sh_fl])) if sh_fl else None
    med_r_sp = float(np.median([d["r_gT"] for d in sp_fl])) if sp_fl else None
    frac_pos_sp = float(np.mean([d["r_gT"] > 0 for d in sp_fl])) if sp_fl else None
    med_l_sp = float(np.median([d["lam_g"] for d in sp_fl])) if sp_fl else None
    b5_pass = bool(
        all(x is not None for x in (med_r_sh, med_l_sh, med_r_sp, frac_pos_sp, med_l_sp))
        and med_r_sh <= 0.15 and med_l_sh >= -0.10
        and med_r_sp >= 0.25 and frac_pos_sp >= 0.70 and med_l_sp <= -0.15
    )

    scores = dict(
        n_runs=len(R), n_ctrls=len(ctrls), n_test_clear=n_tc,
        B1=dict(pass_=b1_pass, rms_cl_fp=rms_cl_fp, rms_cl_47=rms_cl_47,
                cl_2d_34_08=cl_2d_34_08, cl_2d_34_64=cl_2d_34_64, shrink_2d_34=sh_2d_34,
                cl_3d_34_08=cl_3d_34_08, cl_3d_34_64=cl_3d_34_64, shrink_3d_34=sh_3d_34),
        B2=dict(pass_=b2_pass, cl_3d_20_10=cl_3d_20_10, cl_3d_20_45=cl_3d_20_45,
                abs_shift_3d_20=sh_3d_20, shrink_3d_34=sh_3d_34),
        B3=dict(pass_=b3_pass, ok_fp=ok_fp, ok_47=ok_47, n=n_tc, acc_fp=acc_fp, acc_47=acc_47),
        B4=dict(pass_=b4_pass, n_dis=n_dis, fp_wins=fp_wins, n47_wins=n47_wins,
                fp_frac=(fp_wins / n_dis) if n_dis else None),
        B5=dict(pass_=b5_pass, n_sharp=len(sh_fl), med_r_sharp=med_r_sh, med_lam_sharp=med_l_sh,
                n_spread=len(sp_fl), med_r_spread=med_r_sp, frac_pos_spread=frac_pos_sp, med_lam_spread=med_l_sp),
        n_pass=sum(int(x) for x in (b1_pass, b2_pass, b3_pass, b4_pass, b5_pass)),
        n_total=5,
    )

    out = dict(scores=scores, runs=R)
    out_path = os.path.join(ROOT, "results/xstar_ballistic_fp_blind.json")
    json.dump(out, open(out_path, "w"), indent=1)
    print("\nSCORES:", json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
