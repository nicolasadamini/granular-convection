# 14 — Rough walls

All runs until now had flat walls. Real containers are often rough, or are roughened on purpose
(sandpaper, glued beads). `sim/dem.c` now takes `rwall=r_b`: each wall carries fixed disks of radius
r_b, centred on the wall line, touching each other and moving with the box. Contacts with them use
the wall friction μw and wall restitution. With `rwall=0` the output is identical to before (checked
byte for byte on the `.phase` file).

`runs/rough`: Γ = 3, ω = 2, W = 20, 600 grains, kn = 5e5, 200 cycles. Bumps of radius 0.5
(grain-sized) at μw = 0, 0.15, 0.5 and 1, and bumps of radius 0.25 at μw = 0.5.

## 1. Results
| walls | μw | drift [d/cycle] | lag built in flight | give-back E | wall pressure in flight | vertical/horizontal wall force in flight |
|---|---|---|---|---|---|---|
| flat (q_mw0) | 0 | **+0.067** ± 0.012 | −0.04 | | 1.6 | 0 |
| flat (m_0.15) | 0.15 | −0.026 ± 0.027 | −0.12 | 0.41 | 1.4 | 0.09 |
| flat (s_ref) | 0.5 | −0.26 ± 0.02 | −0.47 | 0.42 | 1.8 | 0.30 |
| flat (s_mw1.0) | 1 | −0.37 ± 0.01 | −0.65 | 0.39 | 2.0 | 0.38 |
| bumps r = 0.5 | 0 | **−0.054** ± 0.014 | −0.49 | **1.26** | 4.5 | 0.34 |
| bumps r = 0.5 | 0.15 | **−0.28** ± 0.04 | −0.75 | 0.85 | 5.6 | 0.43 |
| bumps r = 0.5 | 0.5 | −0.45 ± 0.02 | −0.96 | 0.72 | 6.3 | 0.52 |
| bumps r = 0.5 | 1 | −0.59 ± 0.02 | −1.09 | 0.56 | 5.9 | 0.58 |
| bumps r = 0.25 | 0.5 | −0.32 ± 0.02 | −0.66 | 0.49 | 2.4 | 0.42 |

(Drift from tracked wall grains; lag and E from `drift_budget.py`; forces per wall grain, mid band.)

- **Rough walls strengthen the rolls,** ×1.7 at μw = 0.5 and ×1.6 at μw = 1. Finer bumps (r = 0.25)
  give less (×1.2).
- **They remove the friction onset.** At μw = 0.15, flat walls give almost no drift (−0.03) and
  grain-sized bumps give −0.28, more than flat walls at μw = 0.5. The bumps interlock with the wall
  grains: the wall pressure in flight is ~3× higher than with flat walls, and the vertical force the
  wall can pass on is 0.43–0.58 of the horizontal one.
- **Bumps alone do not drive the rolls.** With frictionless bumps the walls still hold the wall layer
  back in flight, as much as real friction does (0.34 × the wall pressure, lag −0.49). But **the
  landing gives all of it back and more** (E = 1.26), leaving −0.05. Flat frictionless walls give
  +0.07.
  - A frictionless bump pushes along its normal, so its vertical push depends only on where the grain
    sits on the bump's flank, not on which way it slides. The grain is pushed back as it moves over
    the bump.
  - Friction always opposes the sliding, so the ratchet keeps what it takes.
  - So **the ratchet needs dissipative wall friction, not roughness alone.** Roughness only amplifies
    a ratchet that friction provides.

## 2. Against the models
- **Law v2** has no wall property at all. It predicts −0.27 for every one of these runs. It is right
  for flat walls at μw = 0.5 and wrong by ×1.1–2.2 for rough walls, and ×5 for frictionless bumps.
- **Wall-layer model fed the measured flight friction ratio** (landing cap of note 10, the ratio
  measured in flight in place of μ_eff(μw)):

| run | DEM | model | ratio |
|---|---|---|---|
| bumps, μw = 0.15 | −0.28 | −0.26 | 0.94 |
| bumps r = 0.25, μw = 0.5 | −0.32 | −0.36 | 1.11 |
| bumps, μw = 0.5 | −0.45 | −0.26 | 0.57 |
| bumps, μw = 1 | −0.59 | −0.26 | 0.44 |
| frictionless bumps | −0.05 | −0.22 | ×4 |

  - It follows roughness where the friction used is moderate. It saturates where the wall pressure is
    high (its drag ∝ √F_n grows with the ×3 pressure).
  - It cannot tell frictionless bumps from friction. It treats every vertical wall force as a sliding
    friction that opposes the motion.
- A model of rough walls needs to split the wall force into a dissipative part (friction) and a
  geometric part (normal forces on the bumps' flanks), which the landing undoes.

## 3. What this changes
- The flat-wall limitation is partly lifted. The mechanism carries over to rough walls and gets
  stronger. Roughness removes the friction onset, so for rough containers the prediction "no rolls
  below μw ≈ 0.1–0.2" does not apply.
- A sharper statement of the mechanism: **dissipative wall friction is necessary.** Geometric
  roughness without friction gives almost nothing. Friction without roughness is enough.
