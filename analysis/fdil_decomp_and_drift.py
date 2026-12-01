#!/usr/bin/env python3
"""Verify the lag vs give-back decomposition of f(dil) across Notes 51-63 and its drift impact on the 139-run corpus."""
import glob, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import giveback_slow as gs
import return_map as rm
import low_gamma_elastic_slip as lg53
import depth_and_xstar as dx
import giveback_l0 as gb
from gamma_threshold import rise as gt_rise

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "runs")
if not os.path.isdir(os.path.join(RUNS, "n62")):
    RUNS = "/Users/nicolasadamini/Dev/granular-convection/runs"

GROUPS = [
    ("fit_51_61", ("xstar51", "xstar51_3d", "spread52", "spread52_3d", "n58", "n58_3d", "n61", "n61_3d")),
    ("blind_62", ("n62", "n62_3d", "n62m")),
    ("blind_63", ("n63", "n63_3d")),
]


def load_group(sets):
    paths = sorted(p[:-8] for d in sets for p in glob.glob(os.path.join(RUNS, d, "*.pstrobe")))
    R = {}
    for r in paths:
        m, fl = gs.flights(r)
        if not fl:
            continue
        L_tot = -sum(f["lag"] for f in fl)
        D_tot = -sum(f["drift"] for f in fl)
        G_tot = L_tot - D_tot
        nc_tot = sum(f["n_cyc"] for f in fl)
        E = G_tot / L_tot if L_tot > 0 else float("nan")
        h = float(np.mean([f["h"] for f in fl]))
        rs = gt_rise(r)[0]
        k = os.path.relpath(r, RUNS)
        R[k] = dict(
            m=m, L_fl=L_tot / len(fl), G_fl=G_tot / len(fl),
            L_cy=L_tot / nc_tot, G_cy=G_tot / nc_tot, D_cy=D_tot / nc_tot,
            E=E, h=h, rise=int(rs), cls=rm.landing_class(rs),
        )
    P = []
    for k, sp in R.items():
        sh = None
        for a, b in (("_spread_", "_sharp_"), ("_soft_", "_stiff_")):
            if a in k and k.replace(a, b) in R:
                sh = R[k.replace(a, b)]
                break
        if not sh:
            continue
        valid = (
            sh["cls"] in ("sharp", "between")
            and sp["cls"] in ("spread", "between")
            and sh["E"] > 0 and sp["E"] > 0
        )
        if not valid:
            continue
        dil = sp["h"] / sh["h"] - 1.0
        P.append(dict(
            k=k, sp=sp, sh=sh, dil=dil,
            f=sp["E"] / sh["E"],
            L_cy_r=sp["L_cy"] / sh["L_cy"],
            G_cy_r=sp["G_cy"] / sh["G_cy"],
            L_fl_r=sp["L_fl"] / sh["L_fl"],
            G_fl_r=sp["G_fl"] / sh["G_fl"],
            D_cy_r=sp["D_cy"] / sh["D_cy"] if sh["D_cy"] > 1e-4 and sp["D_cy"] > 1e-4 else None,
        ))
    return P


def summarize_decomp(P):
    dils = np.array([p["dil"] for p in P])
    out = dict(n=len(P))
    for key in ("f", "L_cy_r", "G_cy_r", "L_fl_r", "G_fl_r", "D_cy_r"):
        vals = [(p["dil"], p[key]) for p in P if p[key] is not None and p[key] > 0]
        dd = np.array([x[0] for x in vals])
        lv = np.log([x[1] for x in vals])
        slope_fit, intercept = np.polyfit(dd, lv, 1)
        slope0 = float(np.sum(dd * lv) / np.sum(dd * dd))
        out[key] = dict(
            n=len(vals),
            geo_mean=float(math.exp(np.mean(lv))),
            spearman=float(rm.spearman(dd, lv)),
            slope_fit=float(slope_fit),
            intercept=float(intercept),
            slope0=slope0,
        )
    return out


def score_blind_drift(P):
    errs = {t: [] for t in ("sh_n53", "sp_n53_075", "sp_n53_fdil", "sp_n53_fv", "sp_pair_075", "sp_pair_fdil", "sp_pair_fdil_lag")}
    for p in P:
        sp, sh = p["sp"], p["sh"]
        if sp["D_cy"] <= 1e-4 or sh["D_cy"] <= 1e-4:
            continue
        m = sp["m"]
        dim, G, om, mw, mu, H, kn = int(m.get("dim", 2)), m["Gamma"], m["omega"], m["muw"], m["mu"], sh["h"], m["kn"]
        A = G / (om * om)
        v_imp = lg53.v_imp_norm(G) * A * om
        f_dil = math.exp(-20.44 * p["dil"])
        f_v = math.exp(-20.44 * 0.0627 * v_imp * v_imp / H)
        psh = lg53.predict_n53(dim, G, om, mw, mu, H, sh["m"]["kn"])
        psp = lg53.predict_n53(dim, G, om, mw, mu, H, kn)
        errs["sh_n53"].append(psh["L53"] * (1.0 - psh["E53"]) / sh["D_cy"])
        errs["sp_n53_075"].append(psp["L53"] * (1.0 - 0.75 * psp["E53"]) / sp["D_cy"])
        errs["sp_n53_fdil"].append(psp["L53"] * (1.0 - f_dil * psp["E53"]) / sp["D_cy"])
        errs["sp_n53_fv"].append(psp["L53"] * (1.0 - f_v * psp["E53"]) / sp["D_cy"])
        errs["sp_pair_075"].append(sh["L_cy"] * (1.0 - 0.75 * sh["E"]) / sp["D_cy"])
        errs["sp_pair_fdil"].append(sh["L_cy"] * (1.0 - f_dil * sh["E"]) / sp["D_cy"])
        errs["sp_pair_fdil_lag"].append(sp["L_cy"] * (1.0 - f_dil * sh["E"]) / sp["D_cy"])
    return {k: lg53.gm_stats(v) for k, v in errs.items()}


def score_corpus_139():
    runs139 = json.load(open(os.path.join(ROOT, "results/law_v7_check.json")))
    all_e = {k: [] for k in ("n53_075", "n53_fv", "n53_f62", "n53_f1", "v8_075", "v8_fv")}
    sp_e = {k: [] for k in all_e}
    for r in runs139:
        dim, G, om, mw = int(r["dim"]), float(r["G"]), float(r["om"]), float(r["mw"])
        mu, H, kn = float(r.get("mu", 0.5)), float(r["H"]), float(r["kn"])
        dr_obs = abs(float(r["drift"]))
        X = H * om / math.sqrt(kn)
        Xs = dx.xstar_law(G, dim)
        w = 1.0 / (1.0 + math.exp(min(50.0, -(X / Xs - 1.0) / 0.05)))
        A = G / (om * om)
        v_imp = lg53.v_imp_norm(G) * A * om
        gap = rm.ideal_gap_max(G, A)
        f_v = math.exp(-20.44 * 0.0627 * v_imp * v_imp / H)
        dil_62 = max(0.0, 0.1296 - 0.1764 * math.log(A) - 0.2408 * math.log(G) + 0.1907 * math.log(max(gap, 1e-3)))
        f_62 = math.exp(-20.44 * dil_62)
        p = lg53.predict_n53(dim, G, om, mw, mu, H, kn)
        L53, E53 = p["L53"], p["E53"]
        lv8, Ev8 = p["lv8"], gb.E_note34(0.5 * H, G, om)
        for tag, L, E, fv in (
            ("n53_075", L53, E53, 0.75),
            ("n53_fv", L53, E53, f_v),
            ("n53_f62", L53, E53, f_62),
            ("n53_f1", L53, E53, 1.00),
            ("v8_075", lv8, Ev8, 0.75),
            ("v8_fv", lv8, Ev8, f_v),
        ):
            fe = (1.0 - w) + fv * w
            ratio = L * (1.0 - fe * E) / dr_obs
            all_e[tag].append(ratio)
            if X > Xs:
                sp_e[tag].append(ratio)
    return dict(
        all139={k: lg53.gm_stats(v) for k, v in all_e.items()},
        spread39={k: lg53.gm_stats(v) for k, v in sp_e.items()},
    )


def main():
    decomp = {}
    blind_drift = {}
    for gname, sets in GROUPS:
        P = load_group(sets)
        decomp[gname] = summarize_decomp(P)
        if gname.startswith("blind_"):
            blind_drift[gname] = score_blind_drift(P)
    out = dict(decomposition=decomp, blind_drift=blind_drift, corpus_139=score_corpus_139())
    out_path = os.path.join(ROOT, "results/fdil_decomp_and_drift.json")
    json.dump(out, open(out_path, "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
