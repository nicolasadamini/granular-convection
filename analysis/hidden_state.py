#!/usr/bin/env python3
"""Note 45: which state of the bed goes with seed-to-seed differences? Scores results/hidden_state_predictions.json.

Groups of 2D runs with identical settings and different seeds (see the predictions file). Per run:
- outcomes: lag, E, tracked drift (lagrangian.one) and the band's excursion (early_lag.one, as note 43);
- state at phase 0 of the recorded cycles (at most 40, evenly spaced), box frame:
  phi (area fraction), Z (grain-grain contacts per grain, centre distance < r_i + r_j), psi6 (mean |psi6|,
  neighbours with gap < 0.1 d), in the core (2 d from each wall inward) and the wall bands (2 d each side),
  20-80% of the bed height; H_rest = 2 x mean height; U_c = mean net rise per cycle of the core grains.
Scores use within-group values (each group's mean removed; log for lag and excursion).
usage: hidden_state.py   (writes results/hidden_state.json)
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian, early_lag, skips
from cycle_giveback import per_cycle
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ORIG = {"blind5_b5_3": "lagr_k5/blind5_b5_3", "b6_1": "blind6/b6_1", "stiff_k_3e6": "lagr_k5/stiff_k_3e6",
        "depth_w3_g_N400": "lagr_k5/depth_w3_g_N400", "sweep_s_ref": "lagr2d/sweep_s_ref",
        "depth_h_N750": "lagr2d/depth_h_N750", "sweep_s_G2.5": "lagr2d/sweep_s_G2.5"}
GROUPS = {k: [o, "seeds2d/%s_s101" % k, "seeds2d/%s_s102" % k] for k, o in ORIG.items()}
GROUPS["G2_X0.20"] = ["gx40/g2_k2e5_X0.20", "ex43/e7_G2_k2e5_H44_s2"]
GROUPS["lt_muw1_H58"] = ["lt37/lt_2d_muw1_H58_s1", "lt37/lt_2d_muw1_H58_s2"]
GROUPS["lt_muw03_H45"] = ["lt37/lt_2d_muw03_H45_s%d" % s for s in (1, 2)] + ["bi37/bi_2d_muw03_H45_s%d" % s for s in range(3, 9)]


def frame_state(xy, rad, W):
    x, y = xy[:, 0], xy[:, 1]
    h = 2 * y.mean(); band = (y > 0.2 * h) & (y < 0.8 * h)
    core = band & (x > 2) & (x < W - 2); wall = band & ((x < 2) | (x > W - 2))
    dx = x[:, None] - x[None, :]; dy = y[:, None] - y[None, :]
    d = np.sqrt(dx * dx + dy * dy); s = rad[:, None] + rad[None, :]
    np.fill_diagonal(d, np.inf)
    con = d < s; nb = d < s + 0.1
    Z = con.sum(1); Z3 = (d < s + 1e-3).sum(1)
    th = np.arctan2(dy, dx); e6 = np.where(nb, np.exp(6j * th), 0)
    n = nb.sum(1); psi = np.abs(e6.sum(1)) / np.maximum(n, 1)
    ok = n >= 2
    out = dict(H=h)
    for lab, sel, width in (("c", core, W - 4), ("w", wall, 4.0)):
        area = width * 0.6 * h
        out["phi_" + lab] = float(np.sum(np.pi * rad[sel] ** 2) / area)
        out["Z_" + lab] = float(Z[sel].mean())
        out["Z3_" + lab] = float(Z3[sel].mean())     # exploratory: gap < 0.001 d counts as contact
        out["psi6_" + lab] = float(psi[sel & ok].mean())
    return out, core


def one(r):
    m = load_meta(r); W = m["W"]; rad = m["radii"]
    F = lagrangian.frames(r, m)
    idx = np.unique(np.linspace(0, len(F) - 1, min(40, len(F))).astype(int))
    S, U = [], []
    for i in idx:
        st, core = frame_state(F[i, 0].astype(float), rad, W)
        S.append(st); U.append(float((F[i, -1, core, 1] - F[i, 0, core, 1]).mean()))
    st = {k: float(np.mean([s[k] for s in S])) for k in S[0]}
    st["H_rest"] = st.pop("H"); st["U_c"] = float(np.mean(U))
    e = early_lag.one(r); o = lagrangian.one(r)
    b = np.array(e["b"])
    # exploratory, added after P0-P3: the flight. rise_c = largest rise of the centre of mass in the box frame (skips.cycles)
    _, cs, _ = skips.cycles(r); _, lc = per_cycle(r)
    rise = np.array([c["rise"] for c in cs]); lag_c, dr_c = -lc[:, 0], lc[:, 1]
    k = np.polyfit(rise, lag_c, 1)
    Hm = 2 * F[:, :48, :, 1].mean(2).min(1)
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), lag=e["lag"], lag_sd=o["lag_L_sd"], E=o["E_L"],
                drift=o["drift_tracked"], excursion=float(b.max() - b.min()), **st,
                Hmin=float(np.median(Hm)), rise=float(rise.mean()), rise_sd=float(rise.std()),
                c_rise_lag=float(np.corrcoef(rise, lag_c)[0, 1]), c_rise_drift=float(np.corrcoef(rise, dr_c)[0, 1]),
                lag_per_rise=float(np.sum(lag_c * rise) / np.sum(rise * rise)), lag_rise_fit=[float(k[0]), float(k[1])])


def within(rows, key, log=False):
    v = np.array([np.log(d[key]) if log else d[key] for d in rows], float)
    g = np.array([d["group"] for d in rows]); out = v.copy()
    for k in set(g):
        out[g == k] -= v[g == k].mean()
    return out


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def main():
    rows = []
    for g, rs in GROUPS.items():
        for r in rs:
            d = one(os.path.join(ROOT, "runs", r)); d["group"] = g; rows.append(d)
            print("%-14s %-34s lag %.3f±%.3f exc %.2f E %.2f drift %+.3f | phi c %.4f w %.4f  Z c %.2f w %.2f  psi6 c %.3f w %.3f  H %.2f  U_c %+.4f" % (
                g, d["name"], d["lag"], d["lag_sd"], d["excursion"], d["E"], d["drift"], d["phi_c"], d["phi_w"],
                d["Z_c"], d["Z_w"], d["psi6_c"], d["psi6_w"], d["H_rest"], d["U_c"]))
    # P0: is the seed spread of the lag real?
    ratios = []
    for g in GROUPS:
        G = [d for d in rows if d["group"] == g]
        ratios.append(np.std([d["lag"] for d in G], ddof=1) / np.median([d["lag_sd"] for d in G]))
    P0 = float(np.median(ratios))
    L = within(rows, "lag", True); X = within(rows, "excursion", True)
    keys = ["phi_c", "phi_w", "Z_c", "Z_w", "Z3_c", "Z3_w", "psi6_c", "psi6_w", "H_rest", "U_c", "Hmin", "rise"]
    C = {}
    print("\nwithin-group correlations (n = %d runs, %d groups)" % (len(rows), len(GROUPS)))
    print("%-8s  log lag  log exc     E   drift" % "")
    for k in keys:
        v = within(rows, k)
        C[k] = dict(lag=corr(v, L), exc=corr(v, X), E=corr(v, within(rows, "E")), drift=corr(v, within(rows, "drift")))
        print("%-8s  %+6.2f  %+6.2f  %+6.2f  %+6.2f" % (k, C[k]["lag"], C[k]["exc"], C[k]["E"], C[k]["drift"]))
    dl = corr(within(rows, "drift"), -within(rows, "lag"))
    dE = corr(within(rows, "drift"), within(rows, "E"))
    print("drift vs -lag %+.2f, drift vs E %+.2f, log lag vs log exc %+.2f" % (dl, dE, corr(L, X)))
    print("\nper cycle, inside each run: corr(rise, lag) median %.2f [%.2f, %.2f]; corr(rise, drift) median %.2f; lag/rise %.2f-%.2f" % (
        np.median([d["c_rise_lag"] for d in rows]), min(d["c_rise_lag"] for d in rows), max(d["c_rise_lag"] for d in rows),
        np.median([d["c_rise_drift"] for d in rows]), min(d["lag_per_rise"] for d in rows), max(d["lag_per_rise"] for d in rows)))
    for d in rows:
        print("   %-36s rise %.2f±%.2f  corr(rise,lag) %+.2f  corr(rise,drift) %+.2f  lag/rise %.2f  lag = %.2f·rise %+.3f" % (
            d["name"], d["rise"], d["rise_sd"], d["c_rise_lag"], d["c_rise_drift"], d["lag_per_rise"], *d["lag_rise_fit"]))
    rr = within(rows, "rise")
    def resid(y, x):
        return y - np.polyval(np.polyfit(x, y, 1), x)
    partial = dict(Hmin_E_given_rise=corr(resid(within(rows, "Hmin"), rr), resid(within(rows, "E"), rr)),
                   phi_c_E_given_rise=corr(resid(within(rows, "phi_c"), rr), resid(within(rows, "E"), rr)))
    print("partial (rise removed): Hmin vs E %+.2f, phi_c vs E %+.2f" % (partial["Hmin_E_given_rise"], partial["phi_c_E_given_rise"]))
    pair = {d["name"]: d for d in rows if d["group"] == "G2_X0.20"}
    a, b = pair["gx40/g2_k2e5_X0.20"], pair["ex43/e7_G2_k2e5_H44_s2"]
    big, small = (a, b) if a["excursion"] > b["excursion"] else (b, a)
    score = dict(P0_ratio=P0, P0_pass=bool(P0 >= 1.5), seed_ratio_by_group=dict(zip(GROUPS, map(float, ratios))),
                 P1_pass=bool(C["phi_c"]["lag"] <= -0.5 and C["Z_c"]["lag"] <= -0.5 and C["phi_c"]["exc"] <= -0.4 and C["Z_c"]["exc"] <= -0.4),
                 P1_pair_pass=bool(big["phi_c"] < small["phi_c"] and big["Z_c"] < small["Z_c"]),
                 P2_pass=bool(C["psi6_c"]["lag"] <= -0.4), P3_pass=bool(dl >= 0.6),
                 corr=C, partial=partial, drift_vs_minus_lag=dl, drift_vs_E=dE, lag_vs_exc=corr(L, X))
    print("P0 %.2f (%s), P1 %s, P1 pair %s, P2 %s, P3 %s" % (P0, *("pass" if score[k] else "FAIL" for k in ("P0_pass", "P1_pass", "P1_pair_pass", "P2_pass", "P3_pass"))))
    json.dump(dict(score=score, runs=rows), open(os.path.join(ROOT, "results", "hidden_state.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
