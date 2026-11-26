#!/usr/bin/env python3
"""Note 38: the bed's flight cycle by cycle. Which cycles are skipped, and what the flights look like.

From the .pstrobe frames (grain positions in the box frame at the 48 phase bins of each recorded cycle;
plate position A·sin(2π·bin/48)), for every recorded cycle:
- skipped: at bin 28 (late flight) more than half the grains that sat in the bottom 1 d at bin 0 are
  still there (note 37 §4b);
- rise: the largest rise of the bed's centre of mass above the box floor over the cycle, in d;
- stretch: rise of the centre of mass minus rise of the bed's bottom (5th percentile of heights);
- airborne: share of the 48 bins where the bottom is more than 0.3 d above its rest value;
- delay: phase (deg) at which the bed's bottom (5th percentile) is 0.3 d above its rest height, minus the
  same for an inelastic ball leaving the plate at sin(phi) = 1/Γ (run value: median over all cycles);
- g_eff: free-fall rate of the centre of mass in the lab frame, from a parabola fitted over the airborne bins
  (units of g; 1 for a free body, less if the walls hold the bed back).
Per run: rho_all and rho_flown, the correlation of the rise between consecutive cycles (all cycles; flown
pairs only), which tends to −1 as the bed nears period doubling; the skipped share, the longest run of skipped cycles, and the pattern string (F flown, s skipped).

usage: skips.py [--out NAME.json] SET|RUN [...]   (writes results/NAME.json, default results/skips_<args>.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lagrangian
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NPH = 48


def cycle_ids(r, m):
    """Cycle numbers of the frames lagrangian.frames returns (same selection rule)."""
    N = int(m["N"]) + (1 if m.get("D", 0) > 0 else 0)
    t = np.fromfile(r + ".pstrobe", np.float32).reshape(-1, 2 * N + 1)[:, 0].astype(float)
    ids = []
    for c in np.unique(np.floor(t + 1e-6)):
        k = np.where((t >= c - 1e-6) & (t < c + 1 - 1e-6))[0]
        if len(np.unique(t[k])) == NPH and np.any(np.abs(t - (c + 1)) < 1e-6):
            ids.append(int(c))
    return np.array(ids)


def lag1(x, ids):
    """Correlation of x between consecutive recorded cycles (None if fewer than 8 pairs)."""
    x = np.asarray(x, float); pos = {c: i for i, c in enumerate(ids)}
    pr = [(x[pos[c]], x[pos[c + 1]]) for c in ids if c + 1 in pos and np.isfinite(x[pos[c]]) and np.isfinite(x[pos[c + 1]])]
    if len(pr) < 8: return None
    a = np.array(pr); return float(np.corrcoef(a[:, 0], a[:, 1])[0, 1]) if a.std(0).min() > 0 else None


def ideal_gap_phase(G, A, thr=0.3):
    """Phase (deg) at which an inelastic ball leaving the plate at sin(phi) = 1/Γ is thr d above it."""
    p0 = np.arcsin(1 / G); D = np.linspace(0, 2 * np.pi, 200001)
    gap = A * (np.sin(p0) + np.cos(p0) * D - D ** 2 / (2 * G) - np.sin(p0 + D))
    return float(np.degrees(p0 + D[np.argmax(gap > thr)]))


def cycles(r):
    m = load_meta(r); F = lagrangian.frames(r, m)
    A = m["Gamma"] / m["omega"] ** 2; T = 2 * np.pi / m["omega"]
    ph = np.arange(NPH + 1) / NPH
    plate = A * np.sin(2 * np.pi * ph)
    out = []
    bot_all = np.percentile(F[..., 1], 5, axis=2); rest_bot = float(np.median(bot_all.min(1)))
    ideal = ideal_gap_phase(m["Gamma"], A)
    for f in F:
        y = f[:, :, 1]
        bot0 = y[0] < 1.0
        skipped = bool((y[28][bot0] < 1.0).mean() > 0.5) if bot0.any() else False
        com = y.mean(1); bot = np.percentile(y, 5, axis=1)
        rise = com - com[0]; brise = bot - bot[0]
        k = int(np.argmax(rise))
        air = brise > 0.3
        g_eff = np.nan
        idx = np.where(air)[0]
        if len(idx) >= 6:
            # the longest contiguous airborne stretch
            runs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1); a = max(runs, key=len)
            if len(a) >= 6:
                t = ph[a] * T; z = com[a] + plate[a]
                c = np.polyfit(t, z, 2); g_eff = float(-2 * c[0])
        b = bot - rest_bot; i = int(np.argmax(b > 0.3))
        delay = 7.5 * (i - 1 + (0.3 - b[i - 1]) / (b[i] - b[i - 1])) - ideal if i > 0 and b[i] > 0.3 else np.nan
        out.append(dict(skipped=skipped, delay=float(delay), rise=float(rise[k]), stretch=float(rise[k] - brise[k]),
                        airborne=float(air[:NPH].mean()), g_eff=g_eff))
    return m, out, F


def summary(r):
    m, cs, F = cycles(r)
    ids = cycle_ids(r, m)
    assert len(ids) == len(cs)
    rise = [c["rise"] for c in cs]
    rise_fl = [c["rise"] if not c["skipped"] else np.nan for c in cs]
    s = np.array([c["skipped"] for c in cs])
    longest, cur = 0, 0
    for v in s:
        cur = cur + 1 if v else 0; longest = max(longest, cur)
    fl = [c for c in cs if not c["skipped"]]
    med = lambda k, L: float(np.nanmedian([c[k] for c in L])) if L else None
    H = float(2 * F[0, 0, :, 1].mean()) if len(F) else None
    return dict(name=os.path.relpath(r, os.path.join(ROOT, "runs")), dim=int(m.get("dim", 2)),
                G=m["Gamma"], om=m["omega"], mu=m.get("mu", 0.5), muw=m["muw"], kn=m["kn"], N=m["N"], H=H,
                cycles=len(cs), skip_share=float(s.mean()) if len(s) else None, longest_skip=longest,
                pattern="".join("s" if v else "F" for v in s),
                rise_flown=med("rise", fl), stretch_flown=med("stretch", fl), airborne_flown=med("airborne", fl),
                g_eff=med("g_eff", fl), rise_max=float(max(rise)) if cs else None,
                takeoff_delay=float(np.nanmedian([c["delay"] for c in cs])),
                rho_all=lag1(rise, ids), rho_flown=lag1(rise_fl, ids), rise_sd_flown=float(np.nanstd(rise_fl)) if fl else None)


def main():
    args = sys.argv[1:]; out_name = None
    if "--out" in args:
        i = args.index("--out"); out_name = args[i + 1]; del args[i:i + 2]
    runs = []
    for a in args:
        d = os.path.join(ROOT, "runs", a)
        if os.path.isdir(d):
            runs += sorted(q[:-8] for q in glob.glob(os.path.join(d, "*.pstrobe")))
        else:
            runs.append(os.path.join(ROOT, a) if not os.path.isabs(a) else a)
    out = []
    for r in runs:
        try:
            s = summary(r)
        except Exception as e:
            print("skip", r, e); continue
        out.append(s)
        print("%-34s %dD G%.1f mu%.2f muw%.2f kn%.0e H%5.1f  n%3d skip %.2f (max %d)  rise %.2f stretch %.2f air %.2f g_eff %.2f rho %s/%s  %s" % (
            s["name"], s["dim"], s["G"], s["mu"], s["muw"], s["kn"], s["H"] or 0, s["cycles"], s["skip_share"] or 0,
            s["longest_skip"], s["rise_flown"] or 0, s["stretch_flown"] or 0, s["airborne_flown"] or 0,
            s["g_eff"] or np.nan, *["%+.2f" % s[k] if s[k] is not None else "-" for k in ("rho_all", "rho_flown")], s["pattern"][-40:]))
    fn = out_name or "skips_%s.json" % "_".join(os.path.basename(a) for a in args)[:80]
    json.dump(out, open(os.path.join(ROOT, "results", fn), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
