#!/usr/bin/env python3
"""Reproducible verification of all causal knockouts cited in Notes 46, 47, and 48.

Reads archived knockout runs in runs/ko46_pre, runs/ko47_h10, runs/ko47_lid, runs/ko47_g25,
and runs/ko48_land, and runs the standalone C probes sim/couette_kappa.c and sim/slab1d.c.

usage: python3 analysis/knockouts_46_48.py   (writes results/knockouts_46_48.json)
"""
import glob, json, math, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta
from drift_budget import budget
from lagrangian import one as lagr_one, frames
from gamma_threshold import rise as gt_rise
import kappa_rolling_wedge as krw
import depth_and_xstar as dx

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def runs_root():
    r = os.path.join(ROOT, "runs")
    if os.path.isdir(os.path.join(r, "ko48_land")):
        return r
    alt = os.path.join(os.path.dirname(ROOT), "granular-convection", "runs")
    return alt if os.path.isdir(alt) else r


RUNS = runs_root()


def ensure_bin(name):
    src = os.path.join(ROOT, "sim", name + ".c")
    exe = os.path.join(ROOT, "sim", name)
    if not os.path.exists(exe) or os.path.getmtime(src) > os.path.getmtime(exe):
        subprocess.run(["cc", "-O3", "-march=native", "-ffast-math", src, "-lm", "-o", exe], check=True)
    return exe


def check_note46():
    # 1. 7 exploratory pre-Note-46 runs (runs/ko46_pre)
    by_nm = {}
    for p in sorted(glob.glob(os.path.join(RUNS, "ko46_pre/*.phase"))):
        pre = p[:-6]
        key = os.path.basename(pre).rsplit("_s", 1)[0]
        r = krw.measure_run(pre, with_lagr=False)
        by_nm.setdefault(key, []).append(r)
    pre_rows = []
    for k, vs in sorted(by_nm.items()):
        mw, mu = vs[0]["muw"], vs[0]["mu"]
        ke = float(np.mean([v["kap_E"] for v in vs]))
        pre_rows.append(dict(name=k, muw=mw, mu=mu, n=len(vs), kap_E=ke, pred_rw=krw.kappa_rw(mw, mu)))

    # 2. Zero-gravity planar Couette cell (sim/couette_kappa)
    exe = ensure_bin("couette_kappa")
    couette = []
    for label, args in [
        ("flat_mw10_mu05", ["1.0", "0.5", "1.0", "0.82", "1.0", "20", "20", "5e5", "1", "0.0"]),
        ("flat_mw15_mu05", ["1.5", "0.5", "1.0", "0.82", "1.0", "20", "20", "5e5", "1", "0.0"]),
        ("rough_rwall05",  ["1.0", "0.5", "1.0", "0.82", "1.0", "20", "20", "5e5", "1", "0.5"]),
    ]:
        out = subprocess.check_output([exe] + args, text=True).strip()
        couette.append(dict(case=label, output=out))
    return dict(pre_runs=pre_rows, couette=couette)


def check_note47():
    # 1. H=10 cold (e=0.1) and rough-wall knockouts (runs/ko47_h10)
    h10 = []
    for p in sorted(glob.glob(os.path.join(RUNS, "ko47_h10/*.phase"))):
        pre = p[:-6]
        r = dx.measure_eulerian_slip(pre)
        o = lagr_one(pre) if os.path.exists(pre + ".pstrobe") else {}
        h10.append(dict(name=os.path.basename(pre), H=r["H"], slip_E=r["slip_E"],
                        K_fl=r["K_fl"], lag_L=float(-o.get("lag_L", float("nan")))))

    # 2. Heavy-lid knockout at fixed H~10 (runs/ko47_lid)
    lid = []
    for p in sorted(glob.glob(os.path.join(RUNS, "ko47_lid/*.phase"))):
        pre = p[:-6]
        r = dx.measure_eulerian_slip(pre)
        o = lagr_one(pre) if os.path.exists(pre + ".pstrobe") else {}
        lid.append(dict(name=os.path.basename(pre), H=r["H"], slip_E=r["slip_E"],
                        K_fl=r["K_fl"], lag_L=float(-o.get("lag_L", float("nan")))))

    # 3. Extra seeds at Gamma=2.5 (runs/ko47_g25)
    g25 = []
    for p in sorted(glob.glob(os.path.join(RUNS, "ko47_g25/*.phase"))):
        pre = p[:-6]
        m = load_meta(pre)
        rb, on, pk, flr_pk = gt_rise(pre)
        g25.append(dict(name=os.path.basename(pre), kn=m["kn"], rise=int(rb), on=int(on), peak=float(flr_pk)))

    # 4. 1-DOF unilateral elastic slab negative test (sim/slab1d)
    exe = ensure_bin("slab1d")
    slab_out = subprocess.check_output([exe], text=True).strip().splitlines()[:12]
    return dict(h10=h10, lid=lid, g25=g25, slab1d_head=slab_out)


def check_note48():
    # 1. Five zero-landing-friction runs + live sim/dem verify_ld0 (Mechanism 1 isolation)
    zero_ld = []
    band_errs = []
    for nm in ["ld0_w2_g2", "ld_mw0_mu00", "ld0_w2_mw150", "ld0_w2_H58", "ld_mw0_mu00_w1", "verify_ld0"]:
        pre = os.path.join(RUNS, "ko48_land", nm)
        if not os.path.exists(pre + ".phase"):
            continue
        m = load_meta(pre)
        b = budget(pre)
        o = lagr_one(pre)
        H = float(b["H"])
        lo = dx.lag_ode(m["Gamma"], m["omega"], m["muw"], H, m["mu"])
        ec_mid = 1.0 / (1.0 + 0.5 * lo / 0.5)
        row = dict(name=nm, G=m["Gamma"], om=m["omega"], muw=m["muw"], H=H,
                   lag_L=float(-o["lag_L"]), E_L=float(o["E_L"]), E_E=float(b["E"]),
                   lag_ode=lo, E_cage_mid=ec_mid)
        # Band-by-band RMSE for the 5 primary frictionless runs (b0..b3)
        if nm != "verify_ld0" and os.path.exists(pre + ".pstrobe"):
            fs = frames(pre, m)
            W = m["W"]
            yc = fs[:, :, :, 1].mean(axis=(0, 2))
            ph_lo = int(np.argmin(yc))
            lags_z = [[] for _ in range(4)]
            drs_z = [[] for _ in range(4)]
            for cyc in range(len(fs)):
                fr = fs[cyc]
                x0, y0 = fr[ph_lo, :, 0], fr[ph_lo, :, 1]
                mid_x = (x0 > 3.0) & (x0 < W - 3.0)
                wmask = (x0 < 1.5) | (x0 > W - 1.5)
                ph_pk = int(np.argmin((fr[:, wmask, 1].mean(1) - y0[wmask].mean()) - (fr[:, mid_x, 1].mean(1) - y0[mid_x].mean())))
                dy_fl = fr[ph_pk, :, 1] - y0
                dy_cy = fr[-1, :, 1] - fr[0, :, 1]
                for bi in range(4):
                    z0, z1 = bi * H / 5.0, (bi + 1) * H / 5.0
                    in_b = (y0 >= z0) & (y0 < z1)
                    wi = np.where(in_b & ((x0 < 1.3) | (x0 > W - 1.3)))[0]
                    ci = np.where(in_b & mid_x)[0]
                    if len(wi) and len(ci):
                        lags_z[bi].append(float(np.mean(dy_fl[ci]) - np.mean(dy_fl[wi])))
                        drs_z[bi].append(float(np.mean(dy_cy[ci]) - np.mean(dy_cy[wi])))
            for bi in range(4):
                lg = float(np.mean(lags_z[bi]))
                dr = float(np.mean(drs_z[bi]))
                Em = 1.0 - dr / max(lg, 1e-4)
                z = (bi + 0.5) * H / 5.0
                Ep = 1.0 / (1.0 + (z / H) * lo / 0.5)
                band_errs.append(Ep - Em)
        zero_ld.append(row)

    # 2. Landing-only mu_land and muw_land sweeps
    sweeps = []
    for nm, tag in [
        ("ld_mw05_mu00", "mu_land=0.00"), ("swap_fl05_ld01", "mu_land=0.10"),
        ("lmu2_015", "mu_land=0.15"), ("lmu2_025", "mu_land=0.25"),
        ("lmu2_035", "mu_land=0.35"), ("swap_ref05", "ref (0.50, 0.50)"),
        ("ld_mw0_mu05", "muw_land=0.00"), ("lmw3_002", "muw_land=0.02"),
        ("lmw3_008", "muw_land=0.08"), ("lmw3_020", "muw_land=0.20"),
        ("lmw3_150", "muw_land=1.50"),
        # fresh controls, committed sim/dem.c, landing setting recorded in .meta
        ("verify_ref", "fresh ref"), ("verify_ld0", "fresh mu_land=muw_land=0"),
        ("verify_lmu015", "fresh mu_land=0.15"), ("verify_lmw000", "fresh muw_land=0.00"),
        ("verify_lmw150", "fresh muw_land=1.50"),
    ]:
        pre = os.path.join(RUNS, "ko48_land", nm)
        if not os.path.exists(pre + ".phase"):
            continue
        b = budget(pre)
        o = lagr_one(pre)
        sweeps.append(dict(name=nm, setting=tag, H=float(b["H"]), lag_L=float(-o["lag_L"]),
                           E_L=float(o["E_L"]), E_E=float(b["E"])))

    return dict(
        zero_landing_friction=zero_ld,
        mech1_20band_rmse=float(np.sqrt(np.mean(np.square(band_errs)))) if band_errs else None,
        mech1_20band_bias=float(np.mean(band_errs)) if band_errs else None,
        landing_friction_sweeps=sweeps,
    )


def main():
    n46 = check_note46()
    n47 = check_note47()
    n48 = check_note48()

    print("=== NOTE 46 KNOCKOUTS (runs/ko46_pre + sim/couette_kappa) ===")
    for r in n46["pre_runs"]:
        print(f"  {r['name']:16s} mw={r['muw']:4.2f} mu={r['mu']:4.2f} (n={r['n']}) | kap_E={r['kap_E']:.3f} pred={r['pred_rw']:.3f}")
    for c in n46["couette"]:
        print(f"  couette {c['case']:16s}: {c['output']}")

    print("\n=== NOTE 47 KNOCKOUTS (runs/ko47_h10, runs/ko47_lid, runs/ko47_g25, sim/slab1d) ===")
    for r in n47["h10"]:
        print(f"  h10/{r['name']:12s} H={r['H']:4.1f} | slip_E={r['slip_E']:.3f} lag_L={r['lag_L']:.3f} K_fl={r['K_fl']:.3f}")
    for r in n47["lid"]:
        print(f"  lid/{r['name']:14s} H={r['H']:4.1f} | slip_E={r['slip_E']:.3f} lag_L={r['lag_L']:.3f} K_fl={r['K_fl']:.3f}")
    for r in n47["g25"]:
        print(f"  g25/{r['name']:10s} kn={r['kn']:.0e} | rise={r['rise']:2d} on={r['on']:2d} peak={r['peak']:.2f}")

    print("\n=== NOTE 48 KNOCKOUTS (runs/ko48_land) ===")
    for r in n48["zero_landing_friction"]:
        print(f"  {r['name']:16s} G={r['G']:.1f} om={r['om']:.1f} mw={r['muw']:.2f} H={r['H']:4.1f} | lag_L={r['lag_L']:.3f} E_L={r['E_L']:.3f} E_cage={r['E_cage_mid']:.3f}")
    print(f"  Pure Mech 1 (20 interior bands across 5 frictionless runs): RMSE={n48['mech1_20band_rmse']:.4f}, bias={n48['mech1_20band_bias']:+.4f}")
    for r in n48["landing_friction_sweeps"]:
        print(f"  {r['name']:16s} {r['setting']:18s} | lag_L={r['lag_L']:.3f} E_L={r['E_L']:.3f} E_E={r['E_E']:.3f}")

    out = dict(note46=n46, note47=n47, note48=n48)
    out_path = os.path.join(ROOT, "results/knockouts_46_48.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
