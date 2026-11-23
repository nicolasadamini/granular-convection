#!/usr/bin/env python3
"""Test the flight-memory slip model on stiff-regime runs.

For each run, measures:
  u_wall  : wall-layer drift per cycle (strobe, relative to bed at same height)
  N_f     : mean wall normal force per wall grain during flight (floor force < 5% of weight)
  tf      : measured flight duration (phase radians)
  M_meas  : memory integral of the measured wall friction acceleration over the flight,
            -sum (phi_L - phi) a(phi) dphi / omega^2  (= flight slip of an isolated wall grain)
and the model with rigid bouncing-ball kinematics:
  s_model = - mu_w * N_f * I_C(Gamma) / omega^2      (per isolated wall grain, mass ~1)
Then u_wall ~ s / k_eff with one constant k_eff (calibrated on the reference run).
usage: slip_model.py RUN [RUN...] --ref NAME [--json out]
"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from lib import load_meta, load_phase, wall_drift, roll_flux
from bball import flight


def measure(p, hlo=0.2, hhi=0.8):
    m = load_meta(p); ph = load_phase(p, m)
    NPH = m["NPH"]; om = m["omega"]
    cnt = ph["cnt"][:, :1]
    mass = np.sum(m["radii"] ** 2 * 4)
    floor = ph["floor"][:, 0] / cnt[:, 0] / mass
    com = roll_flux(p)["com"]; h = 2 * com
    hs = slice(int(hlo * h), int(hhi * h))
    F = ((ph["FtL"] + ph["FtR"]) / cnt)[:, hs].sum(1)
    Fn = (ph["FnW"] / cnt)[:, hs].sum(1)
    nW = (ph["NW"] / cnt)[:, hs].sum(1)
    a = F / np.maximum(nW, 1e-9)
    nf = Fn / np.maximum(nW, 1e-9)
    flying = floor < 0.05
    phi = (np.arange(NPH) + 0.5) / NPH * 2 * np.pi
    # flight interval: longest circular run of flying bins
    f2 = np.concatenate([flying, flying])
    best, start, cur = 0, 0, 0
    for k in range(2 * NPH):
        cur = cur + 1 if f2[k] else 0
        if cur > best and cur <= NPH:
            best, start = cur, k - cur + 1
    idx = [(start + s) % NPH for s in range(best)]
    dphi = 2 * np.pi / NPH
    tf = best * dphi
    mem = (np.arange(best)[::-1] + 0.5) * dphi
    M_meas = np.sum(mem * a[idx]) * dphi / om ** 2
    N_f = float(np.mean(nf[idx])) if best else np.nan
    uw, uwe = wall_drift(p)
    fl = flight(m["Gamma"])
    I_C = fl["I_C"] if fl else 0.0
    return dict(name=os.path.basename(p), Gamma=m["Gamma"], omega=om, muw=m["muw"], mu=m["mu"], e=m["e"],
                N=m["Nsmall"], u_wall=uw, u_wall_err=uwe, N_f=N_f, tf=tf, tf_bb=fl["tf"] if fl else 0,
                M_meas=M_meas, I_C=I_C, s_model=-m["muw"] * N_f * I_C / om ** 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--ref")
    ap.add_argument("--json")
    a = ap.parse_args()
    rows = [measure(p) for p in a.runs]
    ref = next((r for r in rows if r["name"] == a.ref), rows[0])
    k_mem = ref["M_meas"] / ref["u_wall"]
    k_mod = ref["s_model"] / ref["u_wall"]
    print(f"calibration on {ref['name']}: k_eff(memory of measured force)={k_mem:.2f}, k_eff(model)={k_mod:.2f}")
    print(f"{'run':12s} {'Γ':>4s} {'ω':>4s} {'μw':>5s} {'e':>4s} {'u_wall':>7s} {'±':>5s} {'N_f':>5s} {'tf':>5s} {'tf_bb':>5s} {'pred_mem':>8s} {'pred_mod':>8s}")
    for r in rows:
        r["pred_mem"] = r["M_meas"] / k_mem
        r["pred_mod"] = r["s_model"] / k_mod
        print(f"{r['name']:12s} {r['Gamma']:4.1f} {r['omega']:4.1f} {r['muw']:5.2f} {r['e']:4.2f} {r['u_wall']:7.3f} {r['u_wall_err']:5.3f} "
              f"{r['N_f']:5.2f} {r['tf']:5.2f} {r['tf_bb']:5.2f} {r['pred_mem']:8.3f} {r['pred_mod']:8.3f}")
    if a.json:
        json.dump(rows, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
