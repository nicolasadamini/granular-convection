#!/usr/bin/env python3
"""Note 38: drop test. The settled bed is lifted by h and dropped onto the fixed floor (sim/dem or dem3d with
Gamma=0 drop=h, omega=8 so that the 48 frames per "cycle" are 0.016 √(d/g) apart, pstrobe_every=1). h is set so
that the impact speed is that of an inelastic ball landing on the plate at the run's Γ, A (≈ 2.04·Aω at Γ = 3).

Per run: vin, the COM speed at first contact (bottom within 0.2 d of its final height); e_eff, the largest
upward COM speed after contact over |vin|; e_low, the same for the bottom half of the grains; rebound, the
COM's highest rise after contact; t_decel, the time from contact until the COM's downward speed is below
5% of |vin|.
usage: drop_test.py [DIR]   (default runs/drop38; writes results/drop_test.json)
"""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import load_meta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def com_series(r):
    m = load_meta(r); N = int(m["N"])
    a = np.fromfile(r + ".pstrobe", np.float32).reshape(-1, 2 * N + 1)
    t = a[:, 0].astype(float); keep = np.r_[True, np.diff(t) > 1e-7]
    return m, t[keep] * 2 * np.pi / m["omega"], a[keep, 2::2].astype(float)


def one(r):
    m, t, y = com_series(r)
    com = y.mean(1); bot = np.percentile(y, 5, axis=1); v = np.gradient(com, t)
    ic = int(np.argmax(bot - bot[-1] < 0.2)); vin = v[max(ic - 1, 0)]
    clo = np.array([q[q < np.median(q)].mean() for q in y]); vlo = np.gradient(clo, t)
    up = v[ic:] > 0
    rebound = float((com[ic:] - com[-1])[np.argmax(up):].max()) if up.any() else 0.0
    i0 = ic + int(np.argmax(v[ic:] > -0.05 * abs(vin)))
    H = 2 * com[-1]
    return dict(name=os.path.basename(r), dim=int(m.get("dim", 2)), H=float(H), mu=m["mu"], muw=m["muw"], kn=m["kn"],
                drop=m.get("drop"), vin=float(vin), e_eff=float(v[ic:].max() / abs(vin)), e_low=float(vlo[ic:].max() / abs(vin)),
                rebound=rebound, t_decel=float(t[i0] - t[ic]))


def main():
    d = os.path.join(ROOT, sys.argv[1] if len(sys.argv) > 1 else "runs/drop38")
    out = []
    for r in sorted(set(f[:-8] for f in glob.glob(os.path.join(d, "*.pstrobe")))):
        x = one(r); out.append(x)
        print("%-26s %dD H%5.1f mu%.2f muw%.2f kn%.0e  vin %+.2f  e_eff %.2f  e_low %.2f  rebound %.2f  t_decel %.2f" % (
            x["name"], x["dim"], x["H"], x["mu"], x["muw"], x["kn"], x["vin"], x["e_eff"], x["e_low"], x["rebound"], x["t_decel"]))
    json.dump(out, open(os.path.join(ROOT, "results", "drop_test.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
