"""Completely inelastic bouncing ball on a sinusoidal plate (the rigid-bed limit).

Plate: y_p = A sin(phi), phi = omega t, Gamma = A omega^2 / g. Units g = omega = 1 inside
(times in radians of phase, lengths in g/omega^2). The ball sticks on landing and leaves when
the plate's downward acceleration exceeds g (sin phi = 1/Gamma).

flight(Gamma) returns take-off and landing phases, the gap z(phi) and relative velocity, and the
memory integrals used by the wall-slip model:
  I_C  = integral over flight of (phi_L - phi) * sign(u) dphi   (Coulomb drag, constant normal force)
  I_V  = integral over flight of (phi_L - phi) * u dphi = integral z dphi  (linear drag)
"""
import numpy as np


def flight(Gamma, n=20000, max_periods=3):
    if Gamma <= 1:
        return None
    G = Gamma
    phi0 = np.arcsin(1.0 / G)
    y0 = G * np.sin(phi0)          # plate position at take-off (units g/omega^2)
    v0 = G * np.cos(phi0)          # take-off velocity
    phis = np.linspace(phi0, phi0 + 2 * np.pi * max_periods, n * max_periods)
    s = phis - phi0
    yb = y0 + v0 * s - 0.5 * s ** 2
    yp = G * np.sin(phis)
    z = yb - yp
    k = np.argmax(z[1:] < 0) + 1    # first landing
    if k <= 1:
        return None
    phiL = phis[k]
    ph = phis[:k]
    u = (v0 - s[:k]) - G * np.cos(ph)  # relative velocity ball - plate
    zf = z[:k]
    dphi = ph[1] - ph[0]
    mem = phiL - ph
    I_C = np.sum(mem * np.sign(u)) * dphi
    I_V = np.sum(zf) * dphi
    u_land = (v0 - (phiL - phi0)) - G * np.cos(phiL)
    return dict(phi0=phi0, phiL=phiL, tf=phiL - phi0, I_C=I_C, I_V=I_V, zmax=zf.max(),
                u_land=u_land, ph=ph, z=zf, u=u, period1=(phiL - phi0) < 2 * np.pi)


if __name__ == "__main__":
    for G in [1.2, 1.5, 2, 2.5, 3, 3.5, 4, 5]:
        f = flight(G)
        print(f"Gamma={G:4.1f}: take-off {np.degrees(f['phi0']):6.1f} deg, flight {f['tf']:5.2f} rad, "
              f"landing at {np.degrees(f['phiL'])%360:6.1f} deg, I_C={f['I_C']:6.2f}, I_V={f['I_V']:6.2f}, "
              f"u_land={f['u_land']:+.2f}, zmax={f['zmax']:.2f}")
