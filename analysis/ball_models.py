#!/usr/bin/env python3
"""Note 38: two one-parameter ball models of the bed on the plate, at Γ, A (units: d, g).

Plate z = A sin(phi), phi = ω t. In units of A the ball falls with z'' = -1/Γ (per rad²).
- restitution: after impact the ball leaves with e times its speed relative to the plate (plus a small
  Gaussian kick, to see the response near the edge); if that is below 1e-3 it sticks until sin(phi) > 1/Γ.
- settle: inelastic, but after landing it cannot leave before a settle time tau (rad) has passed (jittered by
  ±10%); it then leaves at the first phase with sin(phi) >= 1/Γ, with the plate's speed.
Per model and parameter: share of cycles in which no flight starts (skipped), the correlation of the flight
height between consecutive cycles (rho), and the median flight height in d.
usage: ball_models.py [GAMMA A]   (default 3 0.75)
"""
import sys
import numpy as np


def _land(G, p0, z0, u0, dphi=2e-3):
    P = p0 + np.arange(1, int(6 * np.pi / dphi)) * dphi
    gap = z0 + u0 * (P - p0) - (P - p0) ** 2 / (2 * G) - np.sin(P)
    i = int(np.argmax(gap < 0))
    if i == 0: return None, None
    a, b = P[i - 1], P[i]
    for _ in range(40):
        c = .5 * (a + b); g = z0 + u0 * (c - p0) - (c - p0) ** 2 / (2 * G) - np.sin(c)
        a, b = (c, b) if g > 0 else (a, c)
    return .5 * (a + b), float(gap[:i].max())


def _next_takeoff(G, t):
    p0 = np.arcsin(1 / G); k = np.floor(t / (2 * np.pi)); x = t - 2 * np.pi * k
    if p0 <= x <= np.pi - p0: return t
    return 2 * np.pi * (k + (1 if x > np.pi - p0 else 0)) + p0


def restitution(G, e, n=1500, kick=0.05, seed=0):
    rng = np.random.default_rng(seed); phi = np.arcsin(1 / G) + 1e-6; z, u = np.sin(phi), np.cos(phi); fl = []
    for _ in range(n):
        ph, h = _land(G, phi, z, u)
        if ph is None: break
        fl.append((phi, h))
        up = np.cos(ph); ub = u - (ph - phi) / G
        uo = up - e * (ub - up) + kick * rng.standard_normal()
        if uo - up <= 1e-3:
            phi = _next_takeoff(G, ph) + 1e-6; z, u = np.sin(phi), np.cos(phi)
        else:
            phi = ph + 1e-9; z, u = np.sin(phi), uo
    return np.array(fl)


def settle(G, tau, n=1500, jit=0.1, seed=0):
    rng = np.random.default_rng(seed); phi = np.arcsin(1 / G); fl = []
    for _ in range(n):
        ph, h = _land(G, phi, np.sin(phi), np.cos(phi)); fl.append((phi, h))
        phi = _next_takeoff(G, ph + tau * (1 + jit * rng.standard_normal()))
    return np.array(fl)


def stats(fl, A, skip_from=200):
    fl = fl[skip_from:]
    c = np.floor(fl[:, 0] / (2 * np.pi)).astype(int); c -= c.min()
    rise = np.zeros(c.max() + 1)
    for ci, f in zip(c, fl): rise[ci] = max(rise[ci], A * f[1])
    sk = rise < 0.3
    return float(sk.mean()), float(np.corrcoef(rise[:-1], rise[1:])[0, 1]), float(np.median(rise[~sk]))


def main():
    G, A = (float(sys.argv[1]), float(sys.argv[2])) if len(sys.argv) > 2 else (3.0, 0.75)
    print("restitution model, Γ = %g, A = %g d" % (G, A))
    for e in [0, .05, .1, .15, .2, .25, .3]:
        print("  e %.2f   skipped %.2f  rho %+.2f  height %.2f d" % ((e,) + stats(restitution(G, e), A)))
    print("settle-time model")
    for td in [10, 20, 30, 40, 60, 80, 90, 100, 120]:
        print("  tau %3d°  skipped %.2f  rho %+.2f  height %.2f d" % ((td,) + stats(settle(G, np.radians(td)), A)))


if __name__ == "__main__":
    main()
