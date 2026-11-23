#!/usr/bin/env python3
"""Run DEM configurations in parallel.

usage: batch.py OUTDIR "name key=val key=val" "name2 key=val" ... [-j 8] [--sim dem3d]
Each config's first word is the run name. Common args can be given with --common "k=v k=v".
Skips runs whose .phase file already exists (resumable).
"""
import argparse, os, shlex, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
DEM = os.path.join(HERE, "dem")


def run_one(outdir, spec, common, exe=DEM):
    parts = shlex.split(spec)
    name, args = parts[0], parts[1:]
    if os.path.exists(os.path.join(outdir, name + ".phase")):
        return name, 0.0, "skip"
    cmd = [exe] + shlex.split(common) + args + [f"out={os.path.join(outdir, name)}"]
    t0 = time.time()
    with open(os.path.join(outdir, name + ".out"), "w") as fo:
        rc = subprocess.call(cmd, stdout=fo, stderr=subprocess.STDOUT)
    return name, time.time() - t0, rc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("specs", nargs="+")
    ap.add_argument("-j", type=int, default=8)
    ap.add_argument("--common", default="")
    ap.add_argument("--sim", default="dem", help="simulator in sim/: dem (2D) or dem3d")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    with ThreadPoolExecutor(a.j) as ex:
        for name, dt, rc in ex.map(lambda s: run_one(a.outdir, s, a.common, os.path.join(HERE, a.sim)), a.specs):
            print(f"{name}: rc={rc} {dt:.0f}s", flush=True)


if __name__ == "__main__":
    main()
