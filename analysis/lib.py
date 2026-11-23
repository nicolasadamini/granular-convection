"""Loaders and coarse-graining for dem.c outputs."""
import numpy as np


def load_meta(prefix):
    meta = {}
    with open(prefix + ".meta") as f:
        for line in f:
            k, *v = line.split()
            if k == "radii":
                meta["radii"] = np.array(v, float)
            else:
                try:
                    meta[k] = float(v[0])
                except ValueError:
                    meta[k] = v[0]
    for k in ("N", "Nsmall", "spc", "cycles", "avg_from", "NPH", "NYB", "periodic"):
        if k in meta:
            meta[k] = int(meta[k])
    if "mass" not in meta and "radii" in meta:   # 2D disks (dem.c): m = 4 r^2; dem3d.c writes its own
        meta["mass"] = float(np.sum(meta["radii"] ** 2 * 4))
    return meta


def load_strobe(prefix, meta=None):
    meta = meta or load_meta(prefix)
    N = meta["N"]
    a = np.fromfile(prefix + ".strobe", dtype=np.float32)
    a = a[: (a.size // (2 * N + 1)) * (2 * N + 1)].reshape(-1, 2 * N + 1)
    cyc = a[:, 0].astype(int)
    xy = a[:, 1:].reshape(-1, N, 2).astype(float)
    return cyc, xy


def load_log(prefix):
    return np.loadtxt(prefix + ".log")


def load_phase(prefix, meta=None):
    meta = meta or load_meta(prefix)
    d = np.loadtxt(prefix + ".phase")
    NPH, NYB = meta["NPH"], meta["NYB"]
    cols = "ph hb cnt FtL FtR FnW VW NW VW1 NW1 VC NC slip slipcnt floor com KE".split()
    out = {}
    for i, c in enumerate(cols):
        out[c] = d[:, i].reshape(NPH, NYB)
    return out


def surface_height(xy_frame, W, r, nbins=None):
    """Free-surface height: per column, highest grain top among those in contact-dense region.
    Uses the 98th percentile of y in each column of width 2."""
    x, y = xy_frame[:, 0], xy_frame[:, 1]
    nb = nbins or max(1, int(W // 2))
    edges = np.linspace(0, W, nb + 1)
    h = np.zeros(nb)
    for k in range(nb):
        s = (x >= edges[k]) & (x < edges[k + 1])
        h[k] = np.percentile(y[s], 98) if s.sum() > 3 else np.nan
    return 0.5 * (edges[1:] + edges[:-1]), h


def displacement_field(prefix, lag=1, first=None, dx=2.0, dy=2.0, skip_intruder=True, periodic=None):
    """Stroboscopic Lagrangian velocity field (d per cycle) binned by starting position."""
    meta = load_meta(prefix)
    cyc, xy = load_strobe(prefix, meta)
    W = meta["W"]
    per = meta["periodic"] if periodic is None else periodic
    first = meta["avg_from"] if first is None else first
    i0 = 1 if (meta.get("D", 0) > 0 and skip_intruder) else 0
    sel = np.where(cyc >= first)[0]
    sel = sel[sel + lag < len(cyc)]
    X = xy[sel, i0:, 0].ravel()
    Y = xy[sel, i0:, 1].ravel()
    DX = (xy[sel + lag, i0:, 0] - xy[sel, i0:, 0]).ravel()
    DY = (xy[sel + lag, i0:, 1] - xy[sel, i0:, 1]).ravel()
    if per:
        DX = (DX + W / 2) % W - W / 2
    ymax = np.percentile(xy[sel, i0:, 1], 99.5) + dy
    xe = np.arange(0, W + 1e-9, dx)
    ye = np.arange(0, ymax + dy, dy)
    cnt, _, _ = np.histogram2d(X, Y, [xe, ye])
    sx, _, _ = np.histogram2d(X, Y, [xe, ye], weights=DX)
    sy, _, _ = np.histogram2d(X, Y, [xe, ye], weights=DY)
    sy2, _, _ = np.histogram2d(X, Y, [xe, ye], weights=DY ** 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        ux = sx / cnt / lag
        uy = sy / cnt / lag
        # standard error (naive: frames correlated, so this underestimates)
        se = np.sqrt(np.maximum(sy2 / cnt - (sy / cnt) ** 2, 0) / cnt) / lag
    ux[cnt < 20] = np.nan
    uy[cnt < 20] = np.nan
    nframes = len(sel)
    return dict(xc=0.5 * (xe[1:] + xe[:-1]), yc=0.5 * (ye[1:] + ye[:-1]), ux=ux, uy=uy, cnt=cnt,
                se=se, meta=meta, nframes=nframes, xy=xy, cyc=cyc)


def roll_flux(prefix, lag=1, first=None, heights=None, nbx=None):
    """Convection strength from net crossings of horizontal lines.

    Returns dict with Psi (grains/cycle carried down the left+right wall layers / 2, i.e. the
    flux in one roll), per-height values, J(x) profiles and a bootstrap error over time blocks.
    """
    meta = load_meta(prefix)
    cyc, xy = load_strobe(prefix, meta)
    W = meta["W"]
    first = meta["avg_from"] if first is None else first
    i0 = 1 if meta.get("D", 0) > 0 else 0
    sel = np.where(cyc >= first)[0]
    sel = sel[sel + lag < len(cyc)]
    Y0 = xy[sel, i0:, 1]
    Y1 = xy[sel + lag, i0:, 1]
    X0 = xy[sel, i0:, 0]
    X1 = xy[sel + lag, i0:, 0]
    com = float(np.mean(Y0))
    if heights is None:
        heights = [0.5 * com, com, 1.4 * com]
    nbx = nbx or int(W // 2)
    xe = np.linspace(0, W, nbx + 1)
    res = {}
    for h in heights:
        up = (Y0 < h) & (Y1 >= h)
        dn = (Y0 >= h) & (Y1 < h)
        xm = 0.5 * (X0 + X1)
        s = up.astype(float) - dn.astype(float)
        # per-frame J(x)
        Jf = np.stack([np.histogram(xm[k], xe, weights=s[k])[0] for k in range(len(sel))]) / lag
        J = Jf.mean(0)
        cs = np.cumsum(J)
        left = -cs[: nbx // 2].min()
        right = -(np.cumsum(J[::-1])[: nbx // 2]).min()
        psi = 0.5 * (left + right)
        # block bootstrap
        nb = 10
        blocks = np.array_split(np.arange(len(sel)), nb)
        ps = []
        for b in blocks:
            Jb = Jf[b].mean(0)
            l = -np.cumsum(Jb)[: nbx // 2].min(); r = -np.cumsum(Jb[::-1])[: nbx // 2].min()
            ps.append(0.5 * (l + r))
        res[h] = dict(psi=psi, err=np.std(ps) / np.sqrt(nb), J=J, xc=0.5 * (xe[1:] + xe[:-1]))
    hmid = heights[1] if len(heights) > 1 else heights[0]
    return dict(Psi=res[hmid]["psi"], Psi_err=res[hmid]["err"], per_h=res, com=com, meta=meta)


def wall_drift(prefix, first=None, lag=1, band=1.0, hlo=0.2, hhi=0.8):
    """Mean vertical displacement per cycle of grains starting within `band` of a side wall
    (heights hlo..hhi of the bed), minus the same for all grains at those heights
    (removes the strobe-phase bias). Returns (drift, error from 10 blocks)."""
    meta = load_meta(prefix)
    cyc, xy = load_strobe(prefix, meta)
    W = meta["W"]
    first = meta["avg_from"] if first is None else first
    i0 = 1 if meta.get("D", 0) > 0 else 0
    sel = np.where(cyc >= first)[0]
    sel = sel[sel + lag < len(cyc)]
    X = xy[sel, i0:, 0]; Y = xy[sel, i0:, 1]
    DY = (xy[sel + lag, i0:, 1] - Y) / lag
    h = 2 * Y.mean()
    hs = (Y > hlo * h) & (Y < hhi * h)
    tilt = meta.get("tilt", 0.0) or 0.0
    ct, st = np.cos(tilt), np.sin(tilt)
    dl = X * ct + Y * st            # distance to left wall (as in dem.c)
    dr = (W - X) * ct + Y * st      # distance to right wall
    wall = hs & ((dl < band) | (dr < band))
    per = []
    for b in np.array_split(np.arange(len(sel)), 10):
        per.append(DY[b][wall[b]].mean() - DY[b][hs[b]].mean())
    per = np.array(per)
    return float(per.mean()), float(per.std() / np.sqrt(len(per)))
