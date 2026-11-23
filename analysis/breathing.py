#!/usr/bin/env python3
"""In-flight stress as the bed's 'breathing': momentum budget of the expansion mode (note 06).

For each run with a .stress file:
  q(phi)  = top-to-bottom relative velocity of the bed, from the mass-weighted linear fit of
            v_y(y) about the centre of mass (q = eps_dot * H, H = sqrt(12 I / M)).
  identity: in flight (no floor force, gravity uniform) d/dt [rho H^2 q / 12] = integral sigma_yy dy,
            so the flight-averaged mid-bed stress is  sigma_fl = rho H dq / (8 t_fl)
            for a parabolic profile (dq = q at landing - q at lift-off).
  v_imp   = largest downward speed of the centre of mass relative to the box (impact speed).
  R       = dq / v_imp, the bed's 'breathing restitution'.
  N_f     = mean wall normal force per wall grain in flight (as in slip_model.py).
usage: breathing.py RUN [RUN...] [--json out]
"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from lib import load_meta, load_phase
from stress import load_stress, flight_mask
from bball import flight


def flight_bins(fly):
    NPH = len(fly); f2 = np.concatenate([fly, fly]); best = start = cur = 0
    for k in range(2 * NPH):
        cur = cur + 1 if f2[k] else 0
        if cur > best and cur <= NPH:
            best, start = cur, k - cur + 1
    return np.array([(start + s) % NPH for s in range(best)])


def breathing(p, hlo=0.2, hhi=0.8):
    m = load_meta(p); S = load_stress(p, m); NPH = m["NPH"]; om = m["omega"]
    dt = 2 * np.pi / om / NPH
    fly, floor = flight_mask(p, m)
    rho = np.nan_to_num(S["rho"][:, :, 2]); vy = np.nan_to_num(S["vy"][:, :, 2]); syy = np.nan_to_num(S["Syy"][:, :, 2])
    ys = np.arange(rho.shape[1]) + 0.5
    M = rho.sum(1); yc = (rho * ys).sum(1) / M
    I = (rho * (ys[None] - yc[:, None]) ** 2).sum(1)
    Hs = np.sqrt(12 * I / M); H = float(Hs.mean())
    q = (rho * vy * (ys[None] - yc[:, None])).sum(1) / I * H
    vcom = (rho * vy).sum(1) / M
    smid = np.array([syy[i, int(yc[i])] for i in range(NPH)])
    idx = flight_bins(fly)
    t_fl = len(idx) * dt
    dq = q[idx[-1]] - q[idx[0]]
    rho0 = float(np.median(rho[:, int(H / 2)]))
    ph = load_phase(p, m); cnt = ph["cnt"][:, :1]
    hs = slice(int(hlo * H), int(hhi * H))
    nf = (ph["FnW"] / cnt)[:, hs].sum(1) / np.maximum((ph["NW"] / cnt)[:, hs].sum(1), 1e-9)
    fb = flight(m["Gamma"])
    return dict(name=os.path.basename(p), Gamma=m["Gamma"], omega=om, H=H, rho=rho0, v_imp=float(-vcom.min()),
                q_min=float(q.min()), q_lo=float(q[idx[0]]), q_end=float(q[idx[-1]]), dq=float(dq),
                R=float(dq / -vcom.min()), t_fl=t_fl, sigma_fl=float(smid[idx].mean()),
                sigma_pred=rho0 * H * dq / (8 * t_fl), N_f=float(nf[idx].mean()),
                lift_deg=float(idx[0] * 360 / NPH), land_deg=float(((idx[-1] + 1) % NPH) * 360 / NPH),
                bb_u=float(-fb["u_land"] * 9.81 / 9.81 / om) if fb else np.nan, bb_tf=float(fb["tf"] / om) if fb else np.nan,
                q=q.tolist(), smid=smid.tolist(), vcom=vcom.tolist(), fly=fly.tolist())


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("runs", nargs="+"); ap.add_argument("--json")
    a = ap.parse_args()
    rows = [breathing(p) for p in a.runs]
    print(f"{'run':8s} {'Γ':>4s} {'ω':>4s} {'H':>5s} {'v_imp':>5s} {'q_min':>6s} {'q_lo':>6s} {'q_end':>6s} {'R':>5s} "
          f"{'t_fl':>5s} {'σ_fl':>5s} {'ρHΔq/8t':>8s} {'N_f':>5s} {'N_f/σ':>5s}")
    for d in rows:
        print(f"{d['name']:8s} {d['Gamma']:4.1f} {d['omega']:4.1f} {d['H']:5.1f} {d['v_imp']:5.2f} {d['q_min']:+6.2f} {d['q_lo']:+6.2f} "
              f"{d['q_end']:+6.2f} {d['R']:5.2f} {d['t_fl']:5.2f} {d['sigma_fl']:5.2f} {d['sigma_pred']:8.2f} {d['N_f']:5.2f} {d['N_f']/d['sigma_fl']:5.2f}")
    if a.json:
        json.dump(rows, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
