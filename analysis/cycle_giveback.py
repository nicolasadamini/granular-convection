#!/usr/bin/env python3
"""Note 41: is the lost give-back spread over every landing, or concentrated in some cycles?
Scores results/cycle_giveback_predictions.json.

Per recorded cycle (consecutive cycles only): D_L of the wall grains as lagrangian.one; lag_c = largest drop
of D_L within the cycle (not periodic); E_c = (drift_c - lag_c)/(-lag_c); the cycle's rise and skipped flag
from skips.cycles. Per run: E/E_loc (run-level budget, local law of note 34), the sd of E_c, and the
correlation of E_c with the rise of the same and of the previous cycle. Also E_agg = 1 - sum(drift_c)/sum(lag_c),
the give-back with each cycle's lag measured on its own, and lag_ratio = mean(lag_c)/(lag of the averaged curve).
usage: cycle_giveback.py SET [SET...]   (writes results/cycle_giveback.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian, skips
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def E_loc(H, Aw, l0=13.5):
    x = H * Aw / l0
    return float(np.log((1 + 0.8 * x) / (1 + 0.2 * x)) / (0.6 * x))


def per_cycle(r):
    m = load_meta(r); F = lagrangian.frames(r, m); W = m["W"]; dim = int(m.get("dim", 2))
    out = []
    for f in F:
        x0, y0 = f[0, :, 0], f[0, :, 1]
        h = 2 * y0.mean(); hs = (y0 > 0.2 * h) & (y0 < 0.8 * h)
        wall = hs & ((x0 < 1.0) | (W - x0 < 1.0))
        dy = f[:, :, 1] - y0
        D = dy[:, wall].mean(1) - dy[:, hs].mean(1)
        lag = min(D[j] - D[i] for i in range(len(D)) for j in range(i, len(D)))
        out.append((float(lag), float(D[-1])))
    return m, np.array(out)


def corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() >= 8 and a[ok].std() > 0 and b[ok].std() > 0 else None


def one(r):
    m, lc = per_cycle(r)
    _, cs, F = skips.cycles(r)
    ids = skips.cycle_ids(r, m)
    o = lagrangian.one(r)
    A = m["Gamma"] / m["omega"] ** 2
    el = E_loc(o["H"], A * m["omega"])
    lag, dr = lc[:, 0], lc[:, 1]
    ok = lag < 0.25 * np.median(lag)                       # cycles with a measurable lag (lag is negative)
    Ec = np.where(ok, (dr - lag) / np.where(ok, -lag, 1), np.nan)
    rise = np.array([c["rise"] for c in cs]); sk = np.array([c["skipped"] for c in cs])
    pos = {c: i for i, c in enumerate(ids)}
    prev = np.array([rise[pos[c - 1]] if c - 1 in pos else np.nan for c in ids])
    E_agg = float(1 - dr.sum() / lag.sum())                 # ratio of sums: cycle lags kept apart, then summed
    return dict(E_agg=E_agg, lag_ratio=float(lag.mean() / o["lag_L"]), name=o["name"], G=m["Gamma"], dim=int(m.get("dim", 2)), om=m["omega"], kn=m["kn"], muw=m["muw"],
                mu=m.get("mu", 0.5), H=o["H"], E=o["E_L"], E_loc=el, ratio=o["E_L"] / el, n=int(np.isfinite(Ec).sum()),
                Ec_mean=float(np.nanmean(Ec)), Ec_sd=float(np.nanstd(Ec)), Ec_med=float(np.nanmedian(Ec)),
                r_rise=corr(Ec, rise), r_prev=corr(Ec, prev), skip=float(sk.mean()),
                Ec_flown=float(np.nanmean(Ec[~sk])) if (~sk).any() else None,
                Ec_after_skip=float(np.nanmean(Ec[np.r_[False, sk[:-1]]])) if sk[:-1].any() else None,
                Ec=[None if not np.isfinite(v) else float(v) for v in Ec], rise=rise.tolist())


def main():
    runs = []
    for a in sys.argv[1:]:
        runs += sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs", a, "*.pstrobe")))
    out = []
    for r in runs:
        try:
            d = one(r)
        except Exception as e:
            print("skip", os.path.relpath(r, ROOT), e); continue
        out.append(d)
        print("%-32s G%.1f %dD E/Eloc %5.2f  n%3d  Ec mean %+.2f sd %.2f  r(rise) %s r(prev) %s skip %.2f" % (
            d["name"], d["G"], d["dim"], d["ratio"], d["n"], d["Ec_mean"], d["Ec_sd"],
            "%+.2f" % d["r_rise"] if d["r_rise"] is not None else "  - ", "%+.2f" % d["r_prev"] if d["r_prev"] is not None else "  - ", d["skip"]))
    ref = [d for d in out if d["ratio"] >= 0.8]; low = [d for d in out if d["ratio"] < 0.5]
    sd_ref = float(np.median([d["Ec_sd"] for d in ref]))
    n_sd = sum(d["Ec_sd"] >= 1.5 * sd_ref for d in low)
    n_r = sum(max(abs(d["r_rise"] or 0), abs(d["r_prev"] or 0)) >= 0.4 for d in low)
    n_r_ref = sum(max(abs(d["r_rise"] or 0), abs(d["r_prev"] or 0)) >= 0.4 for d in ref)
    print("sd_ref %.2f; low runs %d: sd >= 1.5 sd_ref in %d, |r| >= 0.4 in %d; reference runs with |r| >= 0.4: %d of %d" % (
        sd_ref, len(low), n_sd, n_r, n_r_ref, len(ref)))
    print("%-32s %6s %6s %6s %8s" % ("low run", "E_run", "E_agg", "E_loc", "lag_c/lag"))
    for d in low + [x for x in ref if x["name"].startswith(("quick", "v36/q3d_mu05"))]:
        print("%-32s %6.2f %6.2f %6.2f %8.2f" % (d["name"], d["E"], d["E_agg"], d["E_loc"], d["lag_ratio"]))
    for grp, L in (("reference", ref), ("low", low)):
        print("%s: median E_agg/E_loc %.2f (E_run/E_loc %.2f), median lag_c/lag %.2f" % (grp, np.median([d["E_agg"] / d["E_loc"] for d in L]),
              np.median([d["ratio"] for d in L]), np.median([d["lag_ratio"] for d in L])))
    score = dict(sd_ref=sd_ref, low_runs=len(low), low_sd_high=n_sd, low_r_high=n_r, ref_r_high=n_r_ref, ref_runs=len(ref),
                 H_cycles_pass=bool(n_sd >= len(low) / 2 and n_r >= len(low) / 2),
                 H_every_landing_pass=bool(n_sd < len(low) / 2 and n_r < len(low) / 2))
    print(score)
    json.dump(dict(score=score, runs=out), open(os.path.join(ROOT, "results", "cycle_giveback.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
