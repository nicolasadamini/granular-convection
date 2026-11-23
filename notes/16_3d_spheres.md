# 16 — 3D spheres

Everything up to note 15 used 2D disks. `sim/dem3d.c` is the 3D check:
- soft spheres with the same contact law (spring–dashpot normal force, Cundall–Strack tangential
  spring as a 3-vector, full rotation, I = 0.4 m r²), and the same kn = 5×10⁵, e = 0.8, μ = 0.5 and
  polydispersity;
- side walls at x = 0 and W with friction μw, a floor shaken as A sin ωt, and a **periodic depth**
  Ly = 5 d;
- Verlet neighbour lists. At 3200 spheres, 200 cycles take ~17 min of CPU.

So the grains pack, roll and slide in 3D, while the rolls stay 2D (x–z), as in the 2D runs. It writes
the same `.phase`/`.strobe` files (positions projected on x–z), so every analysis script runs
unchanged.

Checks:
- A settled bed packs at 0.55, as expected for frictional spheres.
- A shaken cycle agrees with a version without neighbour lists.
- The bed's motion over the cycle is like the 2D one: period 1, with occasional higher bounces in
  both.

`runs/d3`: W = 20, Ly = 5, N = 3200 (H ≈ 28, like the 2D N = 600 runs), ω = 2 unless stated, 200 cycles
averaged from cycle 40. Comparison: `analysis/compare3d.py` → `results/compare3d.json`.

## 1. Results
| run | Γ | μw | ω | H | 3D drift [d/cycle] | 2D twin | 2D drift | 3D/2D | 3D lag / 2D lag | E 3D / 2D | law v2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| d_ref | 3 | 0.5 | 2 | 28 | **−0.240** ± 0.008 | s_ref | −0.262 | 0.92 | −0.41 / −0.47 | 0.35 / 0.42 | −0.251 |
| d_mw1.0 | 3 | 1.0 | 2 | 28 | −0.329 | s_mw1.0 | −0.374 | 0.88 | −0.51 / −0.65 | 0.30 / 0.39 | −0.251 |
| d_N1600 | 3 | 0.5 | 2 | 14 | −0.129 | s_N300 | −0.127 | 1.02 | −0.34 / −0.38 | 0.84 / 0.76 | −0.127 |
| d_G1.5 | 1.5 | 0.5 | 2 | 28 | −0.024 | s_G1.5 | −0.032 | 0.76 | −0.06 / −0.06 | 0.46 / 0.42 | −0.006 |
| d_G2 | 2 | 0.5 | 2 | 28 | −0.116 | s_G2 | −0.070 | 1.66 | −0.17 / −0.17 | **0.22 / 0.52** | −0.036 |
| d_G4 | 4 | 0.5 | 2 | 31 | −0.511 | s_G4 | −0.416 | 1.23 | −0.57 / −0.53 | 0.00 / 0.15 | −0.378 |
| d_w4 | 3 | 0.5 | 4 | 28 | −0.077 | s_w4 | −0.040 | 1.89 | −0.09 / −0.10 | **0.02 / 0.60** | −0.063 |
| d_mw0.15 | 3 | 0.15 | 2 | 30 | **−0.138** ± 0.023 | m_0.15 | −0.026 | 5.4 | −0.18 / −0.12 | **0.00 / 0.41** | −0.267 |
| d_mw0 | 3 | 0 | 2 | 29 | +0.002 ± 0.008 | q_mw0 | +0.067 | | −0.03 / −0.04 | | |
| d_N6400 | 3 | 0.5 | 2 | 57 | −0.429 ± 0.005 | s_N1200 | −0.446 | 0.96 | −0.47 / −0.51 | 0.00 / 0.05 | −0.507 |
| d_Ly10 (Ly = 10, N = 6400) | 3 | 0.5 | 2 | 28 | −0.232 ± 0.004 | s_ref | −0.262 | 0.89 | −0.40 / −0.47 | 0.35 / 0.42 | −0.250 |

- **The periodic depth does not matter.** Doubling it (Ly = 5 → 10) changes the drift from −0.240 to
  −0.232, and the give-back profile by height is the same within 0.02.
- **Deep beds agree too.** At H = 57, 3D gives ×0.96 of 2D and the give-back by height is nearly
  identical (0.70 / 0.25 / 0.01 at z = 4 / 14 / 23 d, against 0.59 / 0.24 / 0.08). Law v2: ×1.18.

- **The mechanism and the law carry over.** At the reference, with high friction, in a shallow bed
  and in a deep one, 3D spheres move at 0.88–1.02 of the 2D disks. Law v2 (2D constants, no refit)
  gives 0.98–1.18 for d_ref, d_N1600, d_N6400 and d_Ly10.
- **The flight is the same.** The lag built in flight matches 2D within ~15% in every run. So do the
  wall pressure per wall grain in flight and the share of the friction used:

  | | d_ref / s_ref | d_mw1.0 / s_mw1.0 | d_G2 / s_G2 |
  |---|---|---|---|
  | wall pressure per wall grain in flight | 1.59 / 1.79 | 1.86 / 1.97 | 0.66 / 0.59 |
  | friction used, \|F_t\|/F_n | 0.30 / 0.30 | 0.37 / 0.38 | 0.36 / 0.36 |

  Frictionless walls give no rolls in 3D (+0.002; 2D +0.07, slightly reversed).
- **The landing is where 3D differs.** Spheres give back less of the lag than disks, and often
  nothing:
  - E = 0.00–0.02 at Γ = 4, at ω = 4 and at μw = 0.15;
  - E = 0.22 against 0.52 at Γ = 2.

  The 3D beds land more spread out: the floor carries the bed for a larger share of the cycle (`rest`
  0.44–0.52 against 0.35–0.46 for the same runs in 2D). By height (note 15), the give-back is again
  anchored at the floor (0.6–0.8 at z ≈ 2–6 d). For these spread landings it dies within ~6–10 d.
- So 3D rolls are as fast as or faster than 2D ones (×0.8–1.9), and **the friction onset is not
  there**: μw = 0.15 already gives −0.14, 5× the 2D value. The 2D onset (note 08) came from disks
  giving back nearly all of a small lag. FINDINGS' "onset near μw ≈ 0.1–0.2" is a 2D result.
- **Two-length rule (note 15) on the 3D runs** (measured lag and `rest`, ℓ = 23 or 10 d): median
  ×0.79, rms ×1.38, range ×0.66–1.63. It is somewhat low because spheres give back less than the
  rule's ℓ allows. Law v2: ×0.74–1.05 for Γ ≥ 3 and μw ≥ 0.5. It misses low Γ (×0.25–0.31) and low
  friction (×1.9), and does so more than in 2D.

## 2. What this changes
- The main 2D limitation is partly lifted. In flight, wall friction holds the wall layer back by the
  same amount in 3D spheres as in 2D disks. The law v2 magnitude holds in 3D where it held in 2D
  (Γ ≥ 3, μw ≥ 0.5).
- The part that depends on the grains is the landing give-back. It is the same open quantity as in
  note 15 (ℓ), and the 2D-vs-3D comparison shows it is not a detail: it decides whether low wall
  friction convects at all.
- Not tested here: a full 3D box (four walls, or a cylinder as in experiments: see note 17); the periodic depth keeps
  the rolls 2D.
