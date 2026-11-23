#!/usr/bin/env python3
"""Summary table for a set of runs: roll flux, upwelling, wall-layer width, mean wall traction.
usage: summary.py RUNDIR [--json out.json] [--glob pattern]"""
import argparse, glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from lib import displacement_field, load_meta, load_phase, roll_flux, wall_drift


def run_summary(p):
    m = load_meta(p)
    rf = roll_flux(p)
    f = displacement_field(p, lag=5, dx=1.0, dy=2.0)
    W = m["W"]
    com = rf["com"]
    h = 2 * com  # bed height estimate
    ysel = (f["yc"] > 0.3 * h) & (f["yc"] < 0.7 * h)
    prof = np.nanmean(f["uy"][:, ysel], axis=1)  # u_y(x) mid-bed
    # remove the x-uniform part (strobe-phase sampling bias; net flux across a line must vanish)
    wts = np.nansum(f["cnt"][:, ysel], axis=1)
    prof = prof - np.nansum(prof * wts) / np.nansum(wts)
    xc = f["xc"]
    centre = np.abs(xc - W / 2) < max(1.0, 0.1 * W)
    u_c = float(np.nanmean(prof[centre]))
    # wall-layer width: first zero crossing from each wall
    def zero_from(pr, xs):
        for k in range(1, len(pr)):
            if pr[k - 1] < 0 <= pr[k]:
                # linear interp
                return xs[k - 1] + (0 - pr[k - 1]) * (xs[k] - xs[k - 1]) / (pr[k] - pr[k - 1])
        return np.nan
    dl = zero_from(prof, xc)
    dr = zero_from(prof[::-1], W - xc[::-1])
    out = dict(name=os.path.basename(p), Gamma=m["Gamma"], omega=m["omega"], muw=m["muw"], mu=m["mu"],
               e=m["e"], ew=m["ew"], W=W, N=m["N"], periodic=m["periodic"], wph1=m.get("wph1", -1),
               wph2=m.get("wph2", -1), D=m.get("D", 0), Psi=float(rf["Psi"]), Psi_err=float(rf["Psi_err"]),
               com=com, u_centre=u_c, delta=float(np.nanmean([dl, dr])), u_wall=float(np.nanmin(prof)),
               wd=wall_drift(p)[0], wd_err=wall_drift(p)[1],
               profile=[None if np.isnan(v) else float(v) for v in prof], xc=xc.tolist())
    if not m["periodic"] and os.path.exists(p + ".phase"):
        ph = load_phase(p, m)
        cnt = ph["cnt"][:, :1]
        F = ((ph["FtL"] + ph["FtR"]) / cnt).mean(0)
        out["tau_profile"] = F[: int(h) + 4].tolist()
        out["tau_down_upper"] = float(F[int(0.4 * h): int(h) + 2].sum())
        out["tau_up_lower"] = float(F[: int(0.4 * h)].sum())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rundir")
    ap.add_argument("--json")
    ap.add_argument("--glob", default="*")
    a = ap.parse_args()
    rows = []
    for meta in sorted(glob.glob(os.path.join(a.rundir, a.glob + ".meta"))):
        p = meta[:-5]
        if not os.path.exists(p + ".phase"):
            continue
        try:
            rows.append(run_summary(p))
        except Exception as ex:  # noqa
            print("fail", p, ex)
    print(f"{'name':18s} {'Γ':>4s} {'ω':>4s} {'μw':>5s} {'e':>4s} {'W':>4s} {'Ψ':>7s} {'±':>5s} {'u_c':>7s} {'u_w':>7s} {'δ':>5s} {'τ↓up':>7s} {'τ↑lo':>7s} {'u_wall1':>8s} {'±':>5s}")
    for r in rows:
        print(f"{r['name']:18s} {r['Gamma']:4.1f} {r['omega']:4.1f} {r['muw']:5.2f} {r['e']:4.2f} {r['W']:4.0f} "
              f"{r['Psi']:7.2f} {r['Psi_err']:5.2f} {r['u_centre']:7.3f} {r['u_wall']:7.3f} {r['delta']:5.1f} "
              f"{r.get('tau_down_upper', np.nan):7.2f} {r.get('tau_up_lower', np.nan):7.2f} {r['wd']:8.3f} {r['wd_err']:5.3f}")
    if a.json:
        with open(a.json, "w") as f:
            json.dump(rows, f, indent=1)


if __name__ == "__main__":
    main()
