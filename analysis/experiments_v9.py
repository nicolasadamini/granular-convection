#!/usr/bin/env python3
"""Note 71: Zero-tuning comparison of frozen Law v9 vs Law v8 against two published
3D granular-convection experiments (extending Note 32 / analysis/experiments_v8.py):

  1. Yamada & Katsuragi (2014), arXiv:1404.0136
     - Glass beads d = 0.8 mm (and 0.4 mm), plexiglass cylinders R = 16.5, 37.5, 75 mm
     - Bed heights H = 20, 50, 80, 110 mm, f = 50-300 Hz, Gamma = 2-6
     - Empirical fit: v / sqrt(g d) = 3.6e-3 * S^0.47 * L^0.82,
       S = (2*pi*A*f)^2 / (g*d), L = sqrt(R*H) / d
     - Stated point: Gamma = 4, f = 200 Hz, d = 0.8 mm, H = 50 mm, R = 37.5 mm
       -> measured v = 4.9 +/- 0.6 mm/s (their fit: 7.3 mm/s)
     - Note: they measure peak downward wall speed over depth (v_zmax). Law v9 provides
       both the mid-depth (z = 0.5 H) prediction and the upper-bed (z = 0.80 H) prediction
       from Piece 4 E(z) with zero new parameters.

  2. Garcimartin et al. (2002), arXiv:cond-mat/0102015
     - Glass beads d = 0.5 mm, polycarbonate cylinder D = 52 mm (R = 26 mm, W = 104 d)
     - f = 110 Hz, H = 20, 30, 40, 47, 70 d, Gamma = 2.0, 2.5, 3.0, 3.5
     - Wall speed measured in the upper third of the bed; v / (A*omega*H) collapses
       all depths onto a single rising curve in Gamma.

  3. Existing 3D cylindrical DEM runs (runs/cyl/*, Note 17) as a direct DEM cross-check.

Usage:
  python3 analysis/experiments_v9.py   (writes results/experiments_v9.json)
"""
import glob, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import law_v9 as v9
import giveback_overburden as g50
import low_gamma_elastic_slip as lg53
from flight_lag import law_v8

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
G_SI = 9.81
MU_G = 0.5


def gm_stats(vals):
    arr = np.asarray(vals, float)
    l = np.log(arr)
    med = float(np.exp(np.median(l)))
    spread = float(np.exp(np.sqrt(np.mean((l - np.median(l)) ** 2))))
    rms = float(np.exp(np.sqrt(np.mean(l ** 2))))
    return dict(median=med, spread=spread, rms=rms, n=int(len(arr)))


def yamada_fit(G, f, H_mm, R_mm, d_mm):
    d = d_mm * 1e-3
    om_si = 2.0 * math.pi * f
    A_si = G * G_SI / (om_si * om_si)
    S = (A_si * om_si) ** 2 / (G_SI * d)
    L = math.sqrt(R_mm * H_mm) / d_mm
    v_mm_s = 3.6e-3 * math.sqrt(G_SI * d) * (S ** 0.47) * (L ** 0.82) * 1e3
    return float(v_mm_s), float(S), float(L)


_V9_CACHE = {}
_V8_CACHE = {}


def eval_v9_lab(G, f_hz, H_mm, R_mm, d_mm, muw, landing="sharp", z_frac=0.5):
    """Evaluate frozen Law v9 in 3D at laboratory conditions.

    For 'sharp', kn = 1e12 forces w_spread = 0 and dL_el = 0 (stiff glass beads).
    For 'spread', we evaluate Piece 5B f_spread(dim=3, W=2R/d, muw, v_imp, H)
    at w_spread = 1 with dL_el = 0 so we isolate the spread give-back & Janssen
    container-radius clamping without injecting an artificial kn=1 soft spring.
    z_frac sets the height z = z_frac * H in Piece 4 E(z) (0.5 = mid-depth,
    0.80 = upper-bed peak proxy, 0.83 = upper-third midpoint).
    """
    d = d_mm * 1e-3
    om = 2.0 * math.pi * f_hz * math.sqrt(d / G_SI)
    H = H_mm / d_mm
    W = 2.0 * R_mm / d_mm
    A = G / (om * om)
    ck = (round(G, 6), round(om, 6), round(muw, 6), round(H, 6))
    if ck not in _V9_CACHE:
        L_fl = float(g50.lag_ode_49(3, G, om, muw, MU_G, H, True))
        v_imp = float(lg53.v_imp_norm(G) * A * om)
        _V9_CACHE[ck] = (L_fl, v_imp)
    L, v_imp = _V9_CACHE[ck]
    dil = v9.dil_J4(3, W, muw, v_imp, H)
    f_spread = math.exp(-v9.B_DIL * dil)
    E_z = g50.E_n50(z_frac * H, H, L, muw, MU_G)
    f_eff = 1.0 if landing == "sharp" else f_spread
    drift = L * (1.0 - f_eff * E_z)
    v_mm_s = abs(drift) * d_mm * f_hz
    return dict(
        v_mm_s=float(v_mm_s), drift=float(drift), lag=float(L),
        E_z=float(E_z), dil=float(dil), f_spread=float(f_spread),
        om=float(om), A=float(A), H=float(H), W=float(W),
    )


def eval_v8_lab(G, f_hz, H_mm, d_mm, muw, landing="sharp"):
    ck = (round(G, 6), round(f_hz, 6), round(H_mm, 6), round(d_mm, 6), round(muw, 6), landing)
    if ck not in _V8_CACHE:
        d = d_mm * 1e-3
        om = 2.0 * math.pi * f_hz * math.sqrt(d / G_SI)
        H = H_mm / d_mm
        kn = 1e12 if landing == "sharp" else 1.0
        drift = law_v8(G, om, muw, H, kn, 3, None, 0.75)
        _V8_CACHE[ck] = float(abs(drift) * d_mm * f_hz)
    return _V8_CACHE[ck]


def fit_power_law(rows, key_v):
    y = np.log([r[key_v] / (math.sqrt(G_SI * r["d"] * 1e-3) * 1e3) for r in rows])
    X = np.column_stack([
        np.ones(len(rows)),
        np.log([r["S"] for r in rows]),
        np.log([r["L"] for r in rows]),
    ])
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    return dict(pref=float(math.exp(b[0])), exp_S=float(b[1]), exp_L=float(b[2]))


def hertz_glass_regime_check():
    """Order-of-magnitude wave-phase check for 0.8 mm soda-lime glass beads
    (E = 70 GPa, nu = 0.22, rho = 2500 kg/m^3) under mid-bed overburden
    P = rho * phi * g * H / 2 (phi = 0.60), using Goddard/Digby Hertzian
    effective-medium sound speed c ~ (E_eff / rho_b)^(1/2) ~ c_0 * P^(1/6).
    """
    E = 70e9
    nu = 0.22
    rho = 2500.0
    phi = 0.60
    Z = 6.0  # coordination number
    E_star = E / (2.0 * (1.0 - nu * nu))
    out = []
    for H_mm in (20.0, 50.0, 110.0):
        P = rho * phi * G_SI * (H_mm * 1e-3) * 0.5
        # Digby/Walton bulk modulus K_eff = (phi*Z/(12*pi))^(2/3) * (2*E_star)^(2/3) * P^(1/3) * ...
        # Standard granular acoustics (Liu & Nagel, Jia et al. 1999): c_p ~ 120-250 m/s at P ~ 100-1000 Pa
        K_walton = ((phi * Z) ** 2 * (E_star ** 2) * P / (18.0 * math.pi * math.pi)) ** (1.0 / 3.0)
        c_p = math.sqrt((K_walton * 1.8) / (rho * phi))  # P-wave modulus ~ 1.8 K
        for f_hz in (50.0, 100.0, 200.0, 300.0):
            pw_deg = math.degrees(2.0 * (H_mm * 1e-3) * (2.0 * math.pi * f_hz) / c_p)
            out.append(dict(H_mm=H_mm, f_hz=f_hz, P_Pa=round(P, 1), c_m_s=round(c_p, 1), phi_w_deg=round(pw_deg, 1)))
    return out


def main():
    # 1. Yamada & Katsuragi (2014) stated point
    vy_st, S_st, L_st = yamada_fit(4.0, 200.0, 50.0, 37.5, 0.8)
    stated = dict(
        measured_mm_s=4.9, measured_err_mm_s=0.6,
        yamada_fit_mm_s=vy_st, S=S_st, L=L_st,
        predictions=[],
    )
    print("=== 1. Yamada & Katsuragi (2014) stated point (G=4, f=200 Hz, d=0.8 mm, H=50 mm, R=37.5 mm) ===")
    print(f"Measured: 4.9 +/- 0.6 mm/s   |   Their fit: {vy_st:.2f} mm/s")
    for mw in (0.3, 0.5):
        for land in ("sharp", "spread"):
            r_mid = eval_v9_lab(4.0, 200.0, 50.0, 37.5, 0.8, mw, land, 0.50)
            r_top = eval_v9_lab(4.0, 200.0, 50.0, 37.5, 0.8, mw, land, 0.80)
            v8 = eval_v8_lab(4.0, 200.0, 50.0, 0.8, mw, land)
            rec = dict(
                muw=mw, landing=land,
                v8_mm_s=v8, v9_mid_mm_s=r_mid["v_mm_s"], v9_top80_mm_s=r_top["v_mm_s"],
                dil=r_mid["dil"], f_spread=r_mid["f_spread"],
            )
            stated["predictions"].append(rec)
            print(f"  muw={mw:.1f} {land:<6}: v8={v8:.2f}  v9(mid)={r_mid['v_mm_s']:.2f}  v9(z=0.8H)={r_top['v_mm_s']:.2f} mm/s")

    # 2. Full Yamada & Katsuragi grid (exact Note 32 grid: G=2..3.5, f=50..300, H=20..110, R=16.5..75, d=0.8 & 0.4)
    grid = []
    for d_mm in (0.8, 0.4):
        for G in (2.0, 2.5, 3.0, 3.5):
            for f_hz in (50, 70, 100, 150, 200, 300):
                for H_mm in (20, 50, 80, 110):
                    for R_mm in (16.5, 37.5, 75.0):
                        vy, S, L = yamada_fit(G, f_hz, H_mm, R_mm, d_mm)
                        for mw in (0.3, 0.5):
                            for land in ("sharp", "spread"):
                                r_mid = eval_v9_lab(G, f_hz, H_mm, R_mm, d_mm, mw, land, 0.50)
                                r_top = eval_v9_lab(G, f_hz, H_mm, R_mm, d_mm, mw, land, 0.80)
                                v8 = eval_v8_lab(G, f_hz, H_mm, d_mm, mw, land)
                                grid.append(dict(
                                    d=d_mm, G=G, f=f_hz, H=H_mm, R=R_mm, muw=mw, landing=land,
                                    om=r_mid["om"], A=r_mid["A"], S=S, L=L,
                                    v_fit=vy, v_v8=v8,
                                    v_v9_mid=r_mid["v_mm_s"], v_v9_top80=r_top["v_mm_s"],
                                    ratio_v8=v8 / vy,
                                    ratio_v9_mid=r_mid["v_mm_s"] / vy,
                                    ratio_v9_top80=r_top["v_mm_s"] / vy,
                                    dil=r_mid["dil"], f_spread=r_mid["f_spread"],
                                ))

    print("\n=== 2. Yamada & Katsuragi full grid (G=2-3.5, f=50-300 Hz, H=20-110 mm, R=16.5-75 mm) ===")
    print(f"{'d':>4} {'mw':>4} {'land':<6} | {'v8 med(spr,rms)':>20} | {'v9_mid med(spr,rms)':>20} | {'v9_top80 med(spr,rms)':>22}")
    grid_summary = {}
    for d_mm in (0.8, 0.4):
        for mw in (0.3, 0.5):
            for land in ("sharp", "spread"):
                s = [q for q in grid if q["d"] == d_mm and q["muw"] == mw and q["landing"] == land]
                s8 = gm_stats([q["ratio_v8"] for q in s])
                s9m = gm_stats([q["ratio_v9_mid"] for q in s])
                s9t = gm_stats([q["ratio_v9_top80"] for q in s])
                key = f"d{d_mm}_mw{mw}_{land}"
                grid_summary[key] = dict(v8=s8, v9_mid=s9m, v9_top80=s9t)
                print(f"{d_mm:>4.1f} {mw:>4.1f} {land:<6} | "
                      f"x{s8['median']:.2f} (x{s8['spread']:.2f}, x{s8['rms']:.2f}) | "
                      f"x{s9m['median']:.2f} (x{s9m['spread']:.2f}, x{s9m['rms']:.2f}) | "
                      f"x{s9t['median']:.2f} (x{s9t['spread']:.2f}, x{s9t['rms']:.2f})")

    # A >= 0.05 d subset (Note 32 tested-amplitude range)
    grid_summary_A05 = {}
    print("\n=== 2b. Yamada & Katsuragi A >= 0.05 d subset ===")
    for mw in (0.3, 0.5):
        for land in ("sharp", "spread"):
            s = [q for q in grid if q["muw"] == mw and q["landing"] == land and q["A"] >= 0.05]
            s8 = gm_stats([q["ratio_v8"] for q in s])
            s9m = gm_stats([q["ratio_v9_mid"] for q in s])
            s9t = gm_stats([q["ratio_v9_top80"] for q in s])
            key = f"mw{mw}_{land}"
            grid_summary_A05[key] = dict(v8=s8, v9_mid=s9m, v9_top80=s9t)
            print(f"  mw={mw:.1f} {land:<6} (n={len(s):3d}): v8 med=x{s8['median']:.2f} rms=x{s8['rms']:.2f} | "
                  f"v9_mid med=x{s9m['median']:.2f} rms=x{s9m['rms']:.2f} | "
                  f"v9_top80 med=x{s9t['median']:.2f} rms=x{s9t['rms']:.2f}")

    # Per-variable median ratios (d=0.8 mm, mw=0.5, sharp & spread)
    trends = {}
    for land in ("sharp", "spread"):
        s = [q for q in grid if q["d"] == 0.8 and q["muw"] == 0.5 and q["landing"] == land]
        trends[land] = {}
        for k in ("G", "f", "H", "R"):
            vals = sorted({q[k] for q in s})
            trends[land][k] = {
                str(v): dict(
                    v8=float(np.median([q["ratio_v8"] for q in s if q[k] == v])),
                    v9_mid=float(np.median([q["ratio_v9_mid"] for q in s if q[k] == v])),
                    v9_top80=float(np.median([q["ratio_v9_top80"] for q in s if q[k] == v])),
                )
                for v in vals
            }

    # Power-law exponents (d=0.8 mm, mw=0.5)
    power_laws = {}
    print("\n=== 2c. Power-law exponents (d=0.8 mm, mw=0.5; Yamada: 3.6e-3 * S^0.47 * L^0.82) ===")
    for land in ("sharp", "spread"):
        s = [q for q in grid if q["d"] == 0.8 and q["muw"] == 0.5 and q["landing"] == land]
        pl8 = fit_power_law(s, "v_v8")
        pl9m = fit_power_law(s, "v_v9_mid")
        pl9t = fit_power_law(s, "v_v9_top80")
        power_laws[land] = dict(v8=pl8, v9_mid=pl9m, v9_top80=pl9t)
        print(f"  {land:<6} v8      : {pl8['pref']:.2e} * S^{pl8['exp_S']:.2f} * L^{pl8['exp_L']:.2f}")
        print(f"  {land:<6} v9(mid) : {pl9m['pref']:.2e} * S^{pl9m['exp_S']:.2f} * L^{pl9m['exp_L']:.2f}")
        print(f"  {land:<6} v9(0.8H): {pl9t['pref']:.2e} * S^{pl9t['exp_S']:.2f} * L^{pl9t['exp_L']:.2f}")

    # 3. Garcimartin et al. (2002) depth collapse
    # d = 0.5 mm, R = 26 mm (D = 52 mm -> W = 104 d), f = 110 Hz, H = 20, 30, 40, 47, 70 d
    print("\n=== 3. Garcimartin et al. (2002) depth collapse (d=0.5 mm, f=110 Hz, R=26 mm, H=20-70 d) ===")
    garc = {}
    Hs = (20.0, 30.0, 40.0, 47.0, 70.0)
    d_g = 0.5
    f_g = 110.0
    om_g = 2.0 * math.pi * f_g * math.sqrt((d_g * 1e-3) / G_SI)
    for mw in (0.3, 0.5):
        garc[f"mw{mw}"] = {}
        for land in ("sharp", "spread"):
            rows_g = []
            for G in (2.0, 2.5, 3.0, 3.5):
                A_g = G / (om_g * om_g)
                vw_mm_s = A_g * om_g * math.sqrt(G_SI * d_g * 1e-3) * 1e3
                vals_v8, vals_v9m, vals_v9u = [], [], []
                for H_d in Hs:
                    H_mm = H_d * d_g
                    v8 = eval_v8_lab(G, f_g, H_mm, d_g, mw, land)
                    r9m = eval_v9_lab(G, f_g, H_mm, 26.0, d_g, mw, land, 0.50)
                    r9u = eval_v9_lab(G, f_g, H_mm, 26.0, d_g, mw, land, 0.83)
                    # Dimensionless v / (A*omega*H) in the same units as Note 32:
                    # Note 32: v / (A*om*H) = (|drift|*d*f) / (A*om*sqrt(gd)*H) = |drift| / (2*pi*A*H)
                    vals_v8.append(v8 / (vw_mm_s * H_d))
                    vals_v9m.append(r9m["v_mm_s"] / (vw_mm_s * H_d))
                    vals_v9u.append(r9u["v_mm_s"] / (vw_mm_s * H_d))
                rows_g.append(dict(
                    G=G, Hs=list(Hs),
                    v8=[round(x * 1e3, 4) for x in vals_v8],
                    v8_ratio=float(max(vals_v8) / min(vals_v8)),
                    v9_mid=[round(x * 1e3, 4) for x in vals_v9m],
                    v9_mid_ratio=float(max(vals_v9m) / min(vals_v9m)),
                    v9_top83=[round(x * 1e3, 4) for x in vals_v9u],
                    v9_top83_ratio=float(max(vals_v9u) / min(vals_v9u)),
                ))
            garc[f"mw{mw}"][land] = rows_g
            if mw == 0.5:
                print(f"  muw=0.5, {land}:")
                for rg in rows_g:
                    print(f"    G={rg['G']:.1f}: v8 max/min={rg['v8_ratio']:.2f} | v9(mid) max/min={rg['v9_mid_ratio']:.2f} | v9(upper 1/3) max/min={rg['v9_top83_ratio']:.2f}  vals={rg['v9_top83']}")

    # 4. Existing 3D cylinder DEM runs (runs/cyl/*, Note 17)
    with open(os.path.join(ROOT, "results/law_v7_check.json")) as f:
        v7_rows = json.load(f)
    cyl_rows = []
    for r in v7_rows:
        if r.get("src") != "cyl":
            continue
        p = v9.predict_v9(3, r["G"], r["om"], r["mw"], MU_G, r["H"], r["W"], r["kn"])
        d_obs = abs(r["drift"])
        d_v8 = abs(r["v8"])
        cyl_rows.append(dict(
            name=r["name"], G=r["G"], om=r["om"], mw=r["mw"], H=r["H"], W=r["W"],
            D_obs=d_obs, D_v8=d_v8, D_v9=p["drift"],
            ratio_v8=d_v8 / d_obs, ratio_v9=p["drift"] / d_obs,
            w_spread=p["w_spread"], dil=p["dil"], f_eff=p["f_eff"],
        ))
    cyl_summary = dict(
        v8=gm_stats([c["ratio_v8"] for c in cyl_rows]),
        v9=gm_stats([c["ratio_v9"] for c in cyl_rows]),
        rows=cyl_rows,
    )
    print("\n=== 4. Existing 3D cylinder DEM runs (runs/cyl/*, n=%d) ===" % len(cyl_rows))
    print(f"  v8: med=x{cyl_summary['v8']['median']:.3f}, rms=x{cyl_summary['v8']['rms']:.3f}")
    print(f"  v9: med=x{cyl_summary['v9']['median']:.3f}, rms=x{cyl_summary['v9']['rms']:.3f}")

    # 5. Glass-bead Hertzian sound-speed estimate
    glass_check = hertz_glass_regime_check()

    out = dict(
        yamada_stated=stated,
        yamada_grid_summary=grid_summary,
        yamada_grid_A05=grid_summary_A05,
        yamada_trends_d08_mw05=trends,
        yamada_power_laws_d08_mw05=power_laws,
        garcimartin=garc,
        cyl_dem_3d=cyl_summary,
        glass_bead_wave_phase=glass_check,
    )
    out_path = os.path.join(ROOT, "results/experiments_v9.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
