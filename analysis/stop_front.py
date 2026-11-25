#!/usr/bin/env python3
"""Note 35: how the stop travels up the bed at landing, and how far each height slides past the walls first.

Runs with pstrobe_every=K and pnph=480 (sim/dem, 480 frames per recorded cycle; runs/finestop). For each recorded
cycle the grains are split into 2-d slabs by their height at phase 0. For each slab:
- v(t): mean vertical velocity in the box frame (finite differences of the frames);
- the stop time t_s: the first time after the bed's descent starts (v < −0.5·v_max) when v rises above
  −0.2·v_max, with v_max the slab's largest downward speed in that descent;
- the slide s(z): how far the slab falls (box frame) between the first stop of the bottom slab and its own stop;
- the wall-layer lag D(t) of the slab (wall grains minus all grains), its lowest point, and the give-back E.
The stop's speed c is the slope of z against t_s. Results are averaged over the recorded cycles.
usage: stop_front.py [RUN ...]   (default runs/finestop/*; writes results/stop_front.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def frames(r, m):
    nph = int(m.get("pnph", 48)); N = int(m["N"])
    a = np.fromfile(r + ".pstrobe", np.float32).reshape(-1, 2 * N + 1)
    t = a[:, 0].astype(float); xy = a[:, 1:].reshape(len(a), N, 2)
    cyc = []
    for c in np.unique(np.floor(t + 1e-6)):
        k = np.where((t >= c - 1e-6) & (t <= c + 1 + 1e-6))[0]
        if len(k) == nph + 1 and abs(t[k[-1]] - (c + 1)) < 1e-6:
            cyc.append(xy[k])
    return np.array(cyc), nph


def analyse(r, dz=2.0):
    m = load_meta(r); F, nph = frames(r, m); W = m["W"]; om = m["omega"]; T = 2 * np.pi / om
    G = m["Gamma"]; A = G / om ** 2; dt = T / nph
    per = []
    for f in F:
        x0, y0 = f[0, :, 0], f[0, :, 1]; H = 2 * y0.mean()
        near = (x0 < 1) | (W - x0 < 1)
        edges = np.arange(0, 0.85 * H, dz)
        rows = []
        for lo in edges:
            s = (y0 >= lo) & (y0 < lo + dz)
            w = s & near
            if s.sum() < 5 or w.sum() < 2:
                continue
            y = f[:, s, 1].mean(1); v = np.gradient(y, dt)
            D = (f[:, w, 1] - y0[w]).mean(1) - (f[:, s, 1] - y0[s]).mean(1)
            rows.append((y0[s].mean(), y, v, D))
        out = []
        for z, y, v, D in rows:
            kd = nph // 3 + int(np.argmin(v[nph // 3:])); vmax = -v[kd]
            ks = kd + int(np.argmax(v[kd:] > -0.2 * vmax)) if np.any(v[kd:] > -0.2 * vmax) else nph
            kmin = int(np.argmin(D[:nph]))
            out.append(dict(z=float(z), v_imp=float(vmax), k_peak=kd, k_stop=ks, k_Dmin=kmin, lag=float(D[kmin]), drift=float(D[-1])))
        per.append(out)
    nb = min(len(p) for p in per)
    res = []
    for i in range(nb):
        q = [p[i] for p in per]
        avg = {k: float(np.mean([qq[k] for qq in q])) for k in q[0]}
        avg["E"] = (avg["drift"] - avg["lag"]) / -avg["lag"] if avg["lag"] < 0 else None
        res.append(avg)
    # stop speed: z against the stop time (in time units), slabs whose stop is after the bottom's
    ts = np.array([q["k_stop"] for q in res]) * dt; zz = np.array([q["z"] for q in res])
    c = float(np.polyfit(ts, zz, 1)[0]) if np.ptp(ts) > 0 else float("nan")
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), G=G, om=om, A=A, Aom=A * om, kn=m["kn"], H=2 * float(F[:, 0, :, 1].mean()),
                cycles=len(F), dt=dt, c=c, slabs=res)


def slides(r):
    """Slide of each slab past the wall (box frame) from the bottom slab's stop to its own stop, cycle-averaged."""
    m = load_meta(r); F, nph = frames(r, m); W = m["W"]; om = m["omega"]; dt = 2 * np.pi / om / nph
    S = []
    for f in F:
        y0 = f[0, :, 1]; H = 2 * y0.mean(); edges = np.arange(0, 0.85 * H, 2.0); ys = []
        for lo in edges:
            s = (y0 >= lo) & (y0 < lo + 2.0)
            if s.sum() >= 5:
                ys.append(f[:, s, 1].mean(1))
        ks = []
        for y in ys:
            v = np.gradient(y, dt); kd = nph // 3 + int(np.argmin(v[nph // 3:])); vmax = -v[kd]
            ks.append(kd + int(np.argmax(v[kd:] > -0.2 * vmax)))
        S.append([y[ks[0]] - y[k] for y, k in zip(ys, ks)])
    n = min(len(s) for s in S)
    return [float(np.mean([s[i] for s in S])) for i in range(n)]


def main():
    rs = sys.argv[1:] or sorted(q[:-8] for q in glob.glob(os.path.join(ROOT, "runs/finestop/*.pstrobe")))
    out = []
    for r in rs:
        o = analyse(r); sl = slides(r)
        for q, s in zip(o["slabs"], sl):
            q["slide"] = s
        out.append(o)
        print("%s  Γ %.1f ω %.1f Aω %.2f kn %.0e H %.1f  (%d cycles, %d bins)  stop speed c = %.0f d/√(d/g), c/v_imp(bottom) = %.0f" % (
            o["name"], o["G"], o["om"], o["Aom"], o["kn"], o["H"], o["cycles"], int(round(2 * np.pi / o["om"] / o["dt"])), o["c"],
            o["c"] / o["slabs"][0]["v_imp"]))
        for q in o["slabs"]:
            print("   z %5.1f  v_imp %.2f  stop at bin %3d  give-back starts bin %3d  slide %.3f  E %s" % (
                q["z"], q["v_imp"], q["k_stop"], q["k_Dmin"], q["slide"], "%.2f" % q["E"] if q["E"] is not None else "--"))
    json.dump(out, open(os.path.join(ROOT, "results/stop_front.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
