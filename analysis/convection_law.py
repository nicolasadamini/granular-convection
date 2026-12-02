#!/usr/bin/env python3
"""Standalone unified physical model for wall-driven granular convection in 2D and 3D.

Self-contained implementation requiring only standard-library ``math`` and ``numpy``.
No raw simulation files or repository-internal scripts are required.

Physical pieces (dimensionless units: grain diameter d = 1, gravity g = 1,
grain mass m = 1, time sqrt(d / g)):
  1. Bouncing-ball flight kinematics: gap_ratio(Gamma), v_imp(Gamma), j_qs(Gamma)
     (Notes 06, 18, 53).
  2. Rolling-wedge wall-layer traction kappa(muw, mu, dim) with 2D ceiling 1/2
     and 3D out-of-plane hemisphere ceiling 2 - pi/2 = 0.4292 (Notes 46, 49).
  3. Wall-layer momentum ODE for flight lag L_fl(H, Gamma, omega, muw, mu, dim)
     plus zero-parameter low-Gamma on-plate elastic decompression slip dL_el
     (Notes 47, 49, 53) and, for linear springs in the spread regime, the
     clamped elastic lag boost dL_sp (Notes 71, 72; disabled for Hertz contact
     per Note 73).
  4. Overburden-weighted Janssen wall clamping + frictional cage-breaking
     give-back E_sharp(z, H, D_h, L, muw, mu) (Notes 48, 50, 74, 75), including
     finite-width silo overburden (zero new parameters) and low-mu frictional
     cage-locking (zero new parameters).
  5. Landing regime crossover X*(Gamma, gap, dim) from the delayed-takeoff
     ballistic fixed point colliding with the round-trip elastic wave phase
     (2.1 * phi_w = Delta_phi_clear_FP; Notes 47, 66, 68, 73), and Janssen-
     clamped spread dilation with exponential give-back collapse
     f = exp(-20.44 * dil) and 2D/3D packing-fraction scaling (Notes 62-67, 74, 75).

For Hertz-Mindlin nonlinear contact (hertz=True), the linear stiffness kn is
replaced by the effective mid-bed overburden tangent stiffness
    k_ov = 0.75 * kn^(2/3) * H^(1/3)
(analytical kn^(2/3) * H^(1/3) scaling with its 0.75 prefactor calibrated on
four diagnostic soft-Hertz runs in Note 72 before blind testing in Note 73).

Usage:
  python3 analysis/convection_law.py --dim 3 --Gamma 3.0 --omega 2.0 --H 25 --W 15 --muw 0.5 --kn 5e5
  python3 analysis/convection_law.py --verify
"""
from __future__ import annotations

import argparse
import json
import math
from typing import Dict

import numpy as np

# Frozen physical constants
EMT_RATIO = math.sqrt(69.0 / 40.0)     # 1.31339255... (2D/3D EMT wave-speed ratio, Note 47)
C_RAT_2D = 0.629                       # 2D drop-test elastic wave speed c_2D / sqrt(kn) (Note 39)
C_RAT_3D = C_RAT_2D / EMT_RATIO        # 3D wave speed c_3D / sqrt(kn) (Note 47)
BULK_SHARE = 0.82                      # bulk speed share in momentum ODE (Note 47)
LAM_WALL = 2.0                         # wall-layer width in grain diameters d (Note 48)
MU_S_MAX = 0.35                        # internal friction saturation ceiling (Note 50)

# Piece 5A: wave-collision ballistic fixed-point constants (Notes 66, 68)
DSTOP_0 = 57.0                         # deg
DSTOP_C = 55.0                         # deg
DSTOP_G0 = 2.0                         # d
COLLISION_FACTOR = 2.1
W_TRANS = 0.05

# Piece 5B: spread dilation and give-back collapse constants (Notes 62, 67, 74, 75)
B_DIL = 20.44
PHI_2D = 0.82
PHI_3D = 0.60
A_FREE_2D = 0.2174
A_FREE_3D_SHARED = 0.2174              # frozen Law v9 (Note 67)
A_FREE_3D_POROS = A_FREE_2D * (PHI_2D / PHI_3D)  # 0.29711... (Notes 74, 75)
L_2D = 62.0
L_3D_SHARED = 36.5                     # frozen Law v9 (Note 67)
L_3D_POROS = 44.0                      # porosity-scaled 3D clamping length (Notes 74, 75)
C_SP_LIN = 67.0                        # linear soft-bed spread lag boost (Notes 71, 72)

# Precomputed 3D hemisphere grid for rolling-wedge integral (Note 49)
_US = np.linspace(0.0, 0.9999, 250)
_THS = np.linspace(0.0, 0.5 * math.pi, 250)
_U, _TH = np.meshgrid(_US, _THS)
_CP = np.sqrt(1.0 - _U * _U)
_VR = _CP / (1.0 + _CP)
_MC3 = (_CP * np.sin(_TH)) / (1.0 + _CP * np.cos(_TH))

# Caches for bouncing-ball kinematics
_GAP_CACHE: Dict[float, float] = {}
_JQS_CACHE: Dict[float, float] = {}
_BALL_CACHE: Dict[float, tuple] = {}
_FP_CACHE: Dict[tuple, tuple] = {}


def _single_flight(G: float, t0: float) -> tuple[float, float]:
    """Free flight of an inelastic bed leaving z = sin(t) at phase t0."""
    g = 1.0 / G
    z0, v0 = math.sin(t0), math.cos(t0)
    taus = np.linspace(1e-3, 30.0, 60000)
    fv = z0 + v0 * taus - 0.5 * g * taus * taus - np.sin(t0 + taus)
    k = int(np.where(fv < 0.0)[0][0])
    lo, hi = float(taus[k - 1]), float(taus[k])
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        val = z0 + v0 * mid - 0.5 * g * mid * mid - math.sin(t0 + mid)
        if val > 0.0:
            lo = mid
        else:
            hi = mid
    return lo, float(np.max(fv[:k]))


def gap_ratio(G: float, cycles: int = 60) -> float:
    """Steady-state maximum bed-plate gap per cycle divided by amplitude A."""
    if G <= 1.0:
        return 0.0
    key = round(float(G), 4)
    if key not in _GAP_CACHE:
        a = math.asin(1.0 / key)
        b = math.pi - a
        t = a
        gaps = []
        for _ in range(cycles):
            tl, gm = _single_flight(key, t)
            gaps.append(gm)
            t_end = t + tl
            ph = t_end % (2.0 * math.pi)
            t = t_end if a < ph < b else t_end + ((a - ph) % (2.0 * math.pi))
        _GAP_CACHE[key] = float(np.mean(gaps[-6:]))
    return _GAP_CACHE[key]


def j_qs(G: float) -> float:
    """Quasi-static on-plate impulse fraction j_qs(Gamma) (Note 06)."""
    if G <= 1.0:
        return 1.0
    key = round(float(G), 4)
    if key not in _JQS_CACHE:
        a = math.asin(1.0 / key)
        b = math.pi - a
        t = a
        ulands = []
        for _ in range(40):
            tl, _ = _single_flight(key, t)
            ulands.append(key * abs(math.cos(t + tl) - (math.cos(t) - tl / key)))
            t_end = t + tl
            ph = t_end % (2.0 * math.pi)
            t = t_end if a < ph < b else t_end + ((a - ph) % (2.0 * math.pi))
        _JQS_CACHE[key] = max(0.0, 1.0 - float(np.mean(ulands[-6:])) / (2.0 * math.pi))
    return _JQS_CACHE[key]


def v_imp_norm(G: float) -> float:
    """Dimensionless landing impact speed |v_bed - v_plate| / (A * omega)."""
    if G <= 1.0:
        return 0.0
    phi0 = math.asin(1.0 / G)
    tl, _ = _single_flight(G, phi0)
    return abs(math.cos(phi0 + tl) - (math.cos(phi0) - tl / G))


def _ball_ascent(G: float) -> tuple[np.ndarray, np.ndarray, float]:
    key = round(float(G), 4)
    if key not in _BALL_CACHE:
        phi0 = math.asin(1.0 / key)
        dps = np.linspace(0.0, 7.0, 4000)
        v = key * (math.cos(phi0) - dps / key - np.cos(phi0 + dps))
        pos = np.where(v > 0.0)[0]
        i_end = int(pos[-1])
        _BALL_CACHE[key] = (dps[: i_end + 1], v[: i_end + 1], gap_ratio(key))
    return _BALL_CACHE[key]


def kappa_wall(dim: int, muw: float, mu: float = 0.5) -> float:
    """Rolling-wedge wall-layer traction coefficient kappa(muw, mu, dim) (Notes 46, 49)."""
    if muw <= 0.0 or mu <= 0.0:
        return 0.0
    if int(dim) == 2:
        return float(min(0.5, (2.0 / math.pi) * math.atan(min(muw, 3.0 * mu))))
    return float(np.mean(_VR * (_MC3 <= np.minimum(muw, 3.0 * mu * _CP))))


def z_janssen(muw: float, mu: float = 0.5) -> float:
    """Wall-layer Janssen length z_J = lambda / (K_0 * min(muw, mu, mu_s)) (Note 50)."""
    sinp = MU_S_MAX / math.sqrt(1.0 + MU_S_MAX * MU_S_MAX)
    K0 = (1.0 - sinp) / (1.0 + sinp)
    me = min(float(muw), float(mu), MU_S_MAX)
    return 1e9 if me <= 1e-6 else LAM_WALL / (K0 * me)


def f_clamp_mid(H: float, muw: float, mu: float = 0.5) -> float:
    """Mid-bed Janssen clamping probability R_hold / (1 + R_hold) (Notes 50, 53)."""
    zJ = z_janssen(muw, mu)
    rh = (H * H) / (6.0 * zJ * zJ)
    return rh / (1.0 + rh)


def _rb_gap_over_A(G: float) -> float:
    phi0 = math.asin(1.0 / G)
    phis = np.linspace(phi0, phi0 + 2.35 * math.pi, 400)
    dts = phis - phi0
    gaps = np.sin(phi0) + np.cos(phi0) * dts - 0.5 * dts * dts / G - np.sin(phis)
    pos = np.where(gaps[1:] <= 0.0)[0]
    end = int(pos[0]) + 1 if len(pos) else len(phis) - 1
    return float(np.max(gaps[:end]))


def _solve_ballistic_fp(G: float, gap_rb: float) -> tuple[float, float, float, float]:
    key = (round(float(G), 4), round(float(gap_rb), 4))
    if key not in _FP_CACHE:
        Gk, gk = key
        phi0 = math.asin(1.0 / Gk)
        dstop_deg = DSTOP_0 + DSTOP_C / (1.0 + max(gk, 0.0) / DSTOP_G0)
        ds_rad = math.radians(dstop_deg)
        phiT = phi0
        phiL = phi0 + math.pi
        for _ in range(40):
            phis = np.linspace(phiT, phiT + 2.35 * math.pi, 400)
            dts = phis - phiT
            gaps = np.sin(phiT) + np.cos(phiT) * dts - 0.5 * dts * dts / Gk - np.sin(phis)
            pos = np.where(gaps[1:] <= 0.0)[0]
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
        _FP_CACHE[key] = (float(math.degrees(phiL)), float(math.degrees(phiT)), cl_deg, pw_star)
    return _FP_CACHE[key]


def giveback_sharp(
    z: float,
    H: float,
    L: float,
    muw: float,
    mu: float = 0.5,
    D_h: float | None = None,
    use_silo: bool = True,
    use_mu_cage: bool = True,
) -> float:
    """Sharp-landing give-back share E_sharp(z) at height z above the floor (Notes 50, 74, 75)."""
    zJ = z_janssen(muw, mu)
    f_mu = (min(float(mu) / MU_S_MAX, 1.0) ** 2) if use_mu_cage else 1.0
    r_cage = f_mu * (z / H) * L / 0.5
    if (not use_silo) or D_h is None or D_h <= 0.0:
        r_hold = z * (H - (2.0 / 3.0) * z) / (2.0 * zJ * zJ)
    else:
        sinp = MU_S_MAX / math.sqrt(1.0 + MU_S_MAX * MU_S_MAX)
        K0 = (1.0 - sinp) / (1.0 + sinp)
        me = min(float(muw), float(mu), MU_S_MAX)
        z_silo = 1e9 if me <= 1e-6 else (D_h / (2.0 * K0 * me))
        ys = np.linspace(0.0, z, 40)
        sig = z_silo * (1.0 - np.exp(-(H - ys) / z_silo))
        integ = float(np.trapezoid(sig * (ys / max(z, 1e-9)), ys))
        r_hold = integ / (zJ * zJ)
    return float(1.0 / (1.0 + r_cage + r_hold))


def k_overburden_hertz(kn_hertz: float, H: float) -> float:
    """Effective mid-bed Hertz overburden tangent stiffness 0.75 * kn^(2/3) * H^(1/3) (Notes 72-73)."""
    return float(0.75 * (float(kn_hertz) ** (2.0 / 3.0)) * (float(H) ** (1.0 / 3.0)))


def predict(
    dim: int,
    Gamma: float,
    omega: float,
    muw: float,
    mu: float,
    H: float,
    W: float,
    kn: float,
    *,
    is_cyl: bool = False,
    hertz: bool = False,
    variant: str = "refined",
) -> Dict[str, float]:
    """Predict wall-layer flight lag, landing give-back, regime, and net drift per cycle.

    Parameters
    ----------
    dim     : 2 or 3
    Gamma   : dimensionless peak plate acceleration A * omega^2 / g
    omega   : angular frequency in sqrt(g / d)
    muw     : wall-grain friction coefficient
    mu      : grain-grain friction coefficient
    H       : settled bed height in grain diameters d
    W       : container width between side walls in d (for cylinders: diameter 2*R)
    kn      : normal stiffness in m*g/d (linear kn, or Hertz coefficient when hertz=True)
    is_cyl  : True for a 3D vertical cylinder (hydraulic diameter D_h = R = W/2)
    hertz   : True for Hertz-Mindlin nonlinear contact (uses k_ov and disables linear dL_sp)
    variant : "refined" (default, Notes 46-75) or "v9" (frozen Note 69 baseline)
    """
    dim = int(dim)
    G, om, mw, mu_g, H, W, kn = (
        float(Gamma), float(omega), float(muw), float(mu), float(H), float(W), float(kn)
    )
    if variant not in ("refined", "v9"):
        raise ValueError(f"Unknown variant {variant!r}; expected 'refined' or 'v9'")
    if G <= 1.0:
        return dict(
            L_fl=0.0, dL_el=0.0, dL_sp=0.0, lag=0.0,
            E_sharp=1.0, E_eff=1.0, dil=0.0, f_spread=1.0, f_eff=1.0,
            phi_w=0.0, pw_star_fp=10.0, xr_fp=0.0, w_spread=0.0,
            drift=0.0, k_eff=kn,
        )

    use_silo = (variant == "refined")
    use_poros = (variant == "refined")
    use_mu_cage = (variant == "refined")
    use_dLsp = (variant == "refined") and (not hertz)

    A = G / (om * om)
    k_eff = k_overburden_hertz(kn, H) if hertz else kn
    D_h = (0.5 * W) if is_cyl else W

    # Piece 2 & 3: rolling-wedge kappa + depth ODE flight lag
    kr = kappa_wall(dim, mw, mu_g)
    j0 = j_qs(G)
    Kfl = 0.080 * math.exp(-j0 / 0.25)
    if kr <= 0.0 or mw <= 0.0:
        L_fl = 0.0
    else:
        H0 = 2.0 * kr / (mw * Kfl)
        dps, vs, gr = _ball_ascent(G)
        dphi = float(dps[1] - dps[0])
        U = 0.0
        intU = 0.0
        intV = 0.0
        for v in vs * BULK_SHARE:
            vf = float(v)
            if vf > 1e-4:
                r = (H / H0) * dphi
                U = (U + r) / (1.0 + r / vf)
            intU += U * dphi
            intV += vf * dphi
        f_ode = intU / max(1e-9, intV)
        L_fl = float(kr * f_ode * gr * A)

    # Low-Gamma on-plate elastic decompression slip (Note 53)
    c_rat = C_RAT_2D if dim == 2 else C_RAT_3D
    phi_w = 2.0 * (H * om / math.sqrt(k_eff)) / c_rat
    v_n = v_imp_norm(G)
    v_imp = v_n * A * om
    if j0 <= 0.0:
        dL_el = 0.0
    else:
        phi_eff = phi_w / (1.0 + phi_w / (2.0 * math.pi * j0))
        dL_el = f_clamp_mid(H, mw, mu_g) * j0 * v_n * A * phi_eff
    L_base = L_fl + dL_el

    # Piece 5A: wave-collision ballistic fixed-point crossover X* (Note 68)
    gap_rb = _rb_gap_over_A(G) * A
    _, _, cl_fp_deg, pw_star_fp = _solve_ballistic_fp(G, gap_rb)
    xr_fp = phi_w / max(pw_star_fp, 1e-9)
    w_spread = 1.0 / (1.0 + math.exp(min(50.0, -(xr_fp - 1.0) / W_TRANS)))

    # Piece 5B: Janssen-clamped spread dilation & give-back collapse (Notes 62, 67, 74, 75)
    if use_poros:
        A_D = A_FREE_2D if dim == 2 else A_FREE_3D_POROS
        L_D = L_2D if dim == 2 else L_3D_POROS
        W_eff = D_h
    else:
        A_D = A_FREE_2D if dim == 2 else A_FREE_3D_SHARED
        L_D = L_2D if dim == 2 else L_3D_SHARED
        W_eff = W
    dil = float(A_D * (v_imp * v_imp / H) / (1.0 + (L_D * mw / max(W_eff, 1e-6)) ** 2))
    f_spread = math.exp(-B_DIL * dil)
    f_eff = (1.0 - w_spread) + w_spread * f_spread

    # Optional linear soft-bed spread lag boost (Notes 71, 72; disabled for Hertz per Note 73)
    dL_sp = 0.0
    if use_dLsp:
        dH_el = H * v_imp / (c_rat * math.sqrt(k_eff))
        dL_sp = C_SP_LIN * w_spread * f_clamp_mid(H, mw, mu_g) * dH_el * dil * math.sqrt(max(0.0, j0))
    L_tot = L_base + dL_sp

    # Piece 4: sharp give-back at mid-bed z = H/2 (Notes 50, 74, 75)
    E_sharp = giveback_sharp(
        0.5 * H, H, L_tot, mw, mu_g,
        D_h=D_h if use_silo else None,
        use_silo=use_silo,
        use_mu_cage=use_mu_cage,
    )
    E_eff = f_eff * E_sharp
    drift = L_tot * (1.0 - E_eff)

    return dict(
        L_fl=float(L_fl),
        dL_el=float(dL_el),
        dL_sp=float(dL_sp),
        lag=float(L_tot),
        E_sharp=float(E_sharp),
        E_eff=float(E_eff),
        v_imp=float(v_imp),
        gap_rb=float(gap_rb),
        phi_w=float(phi_w),
        pw_star_fp=float(pw_star_fp),
        cl_fp_deg=float(cl_fp_deg),
        xr_fp=float(xr_fp),
        w_spread=float(w_spread),
        dil=float(dil),
        f_spread=float(f_spread),
        f_eff=float(f_eff),
        drift=float(drift),
        k_eff=float(k_eff),
    )


def predict_si(
    dim: int,
    f_Hz: float,
    Gamma: float,
    d_m: float,
    H_m: float,
    W_m: float,
    muw: float,
    mu: float = 0.5,
    *,
    kn_N_per_m: float | None = None,
    E_Pa: float = 65e9,
    nu: float = 0.22,
    rho_kg_m3: float = 2500.0,
    g: float = 9.81,
    is_cyl: bool = True,
    hertz: bool = True,
    variant: str = "refined",
) -> Dict[str, float]:
    """Convenience wrapper in SI units returning downward wall speed v_wall in m/s and mm/s.

    If ``kn_N_per_m`` is omitted and ``hertz=True``, computes the dimensionless
    Hertz-Mindlin contact stiffness from Young's modulus ``E_Pa``, Poisson ratio ``nu``,
    and solid density ``rho_kg_m3``.
    """
    m = rho_kg_m3 * (math.pi / 6.0) * (d_m ** 3)
    omega = 2.0 * math.pi * f_Hz * math.sqrt(d_m / g)
    H = H_m / d_m
    W = W_m / d_m
    if kn_N_per_m is not None:
        kn = kn_N_per_m * d_m / (m * g)
    else:
        E_star = E_Pa / (2.0 * (1.0 - nu * nu))
        kn_hertz_si = (4.0 / 3.0) * E_star * math.sqrt(0.5 * d_m)
        kn = kn_hertz_si * (d_m ** 1.5) / (m * g)
    out = predict(dim, Gamma, omega, muw, mu, H, W, kn, is_cyl=is_cyl, hertz=hertz, variant=variant)
    v_wall_m_s = out["drift"] * d_m * f_Hz
    out["v_wall_m_s"] = float(v_wall_m_s)
    out["v_wall_mm_s"] = float(1e3 * v_wall_m_s)
    out["omega_dimless"] = float(omega)
    out["H_d"] = float(H)
    out["W_d"] = float(W)
    out["kn_dimless"] = float(kn)
    return out


def _verify_parity() -> None:
    """Verify machine-precision agreement with law_v9.py and four_gaps_diag.py."""
    import os
    import sys

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import law_v9 as v9
    import four_gaps_diag as fg74

    cases = [
        (2, 3.0, 2.0, 0.50, 0.50, 29.0, 20.0, 5e5, False),
        (2, 2.8, 2.0, 0.50, 0.15, 26.0, 20.0, 5e5, False),
        (2, 2.6, 2.0, 0.30, 0.50, 25.0, 24.0, 3e4, False),
        (3, 3.0, 4.0, 0.50, 0.50, 26.0, 16.0, 5e5, True),
        (3, 2.6, 1.8, 0.30, 0.50, 17.5, 20.0, 3.5e4, False),
        (3, 1.9, 2.0, 0.50, 0.50, 20.0, 12.0, 2e6, False),
    ]
    max_err_v9 = 0.0
    max_err_ref = 0.0
    for dim, G, om, mw, mu, H, W, kn, is_cyl in cases:
        a = predict(dim, G, om, mw, mu, H, W, kn, is_cyl=False, hertz=False, variant="v9")
        b = v9.predict_v9(dim, G, om, mw, mu, H, W, kn)
        max_err_v9 = max(max_err_v9, abs(a["drift"] - b["drift"]), abs(a["lag"] - b["lag"]))

        c = predict(dim, G, om, mw, mu, H, W, kn, is_cyl=is_cyl, hertz=False, variant="refined")
        d = fg74.predict_v9_refined(dim, G, om, mw, mu, H, W, kn, is_cyl=is_cyl)
        max_err_ref = max(max_err_ref, abs(c["drift"] - d["drift"]), abs(c["lag"] - d["lag"]))

    assert max_err_v9 < 1e-12, f"v9 parity mismatch: {max_err_v9}"
    assert max_err_ref < 1e-12, f"refined parity mismatch: {max_err_ref}"
    print(f"Parity verified: max |v9 diff| = {max_err_v9:.2e}, max |refined diff| = {max_err_ref:.2e}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Unified physical law for granular convection (2D/3D).")
    ap.add_argument("--verify", action="store_true", help="Verify parity against law_v9.py and four_gaps_diag.py")
    ap.add_argument("--dim", type=int, default=3)
    ap.add_argument("--Gamma", type=float, default=3.0)
    ap.add_argument("--omega", type=float, default=2.0)
    ap.add_argument("--muw", type=float, default=0.5)
    ap.add_argument("--mu", type=float, default=0.5)
    ap.add_argument("--H", type=float, default=25.0)
    ap.add_argument("--W", type=float, default=15.0)
    ap.add_argument("--kn", type=float, default=5e5)
    ap.add_argument("--cyl", action="store_true")
    ap.add_argument("--hertz", action="store_true")
    ap.add_argument("--variant", choices=("refined", "v9"), default="refined")
    args = ap.parse_args()

    if args.verify:
        _verify_parity()
        return

    res = predict(
        args.dim, args.Gamma, args.omega, args.muw, args.mu, args.H, args.W, args.kn,
        is_cyl=args.cyl, hertz=args.hertz, variant=args.variant,
    )
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
