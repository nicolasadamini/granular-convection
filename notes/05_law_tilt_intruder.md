# 05 — Stiff-regime sweep, scaling law, tilted walls, intruders

All runs: kn = 5e5 (converged stiff regime), 600 grains, W = 20, bed ≈ 29 d deep unless noted,
Γ = 3, ω = 2, μ = μw = 0.5, e = 0.8, 200 cycles (`runs/sweep`, `results/sweep_slip.json`).
Metric: wall-layer drift u_wall (d/cycle, negative = down), error from 10 time blocks.

## Sweep
| change | u_wall | locked flight stress N_f (mg per wall grain) |
|---|---|---|
| reference | −0.262 ± 0.016 | 1.79 |
| Γ = 1.5 / 2 / 2.5 / 4 / 5 | −0.032 / −0.070 / −0.161 / −0.416 / −0.393 | 0.08 / 0.59 / 1.15 / 2.63 / 2.47 |
| ω = 1.4 / 3 / 4 (Γ = 3) | −0.534 / −0.089 / −0.040 | 1.34 / 2.07 / 2.08 |
| depth 15 d / 59 d | −0.127 / −0.446 | 0.93 / 3.89 |
| e = 0.6 / 0.95 | −0.217 / −0.236 | 1.52 / 1.78 |
| μw = 0.1 / 0.25 / 1.0 | −0.016 / −0.199 / −0.374 | 1.24 / 1.15 / 1.97 |
| grain μ = 0.2 / 0.9 | −0.137 / −0.189 | 1.74 / 1.96 |

Wider box (W = 40, 1200 grains) gives the same drift (−0.25), so it is a wall-local quantity.

## The law
> Superseded in part by note 06: the straight line N_f ∝ (Γ − 1.31) is replaced by a derived
> form that saturates above Γ ≈ 3.3 and has no threshold (law v2, `analysis/scaling2.py`).

Locked lateral stress during flight: **N_f ≈ k·H·(Γ − Γ₀)** with k = 0.036, Γ₀ = 1.31 (fit on the
Γ and depth runs; matches 7 runs within ~15%, worse at Γ = 1.5 where N_f → 0).

Drift: **u_wall ≈ −c·N_f·I_C(Γ)·g/ω²**, c = 0.042 from the reference run, I_C(Γ) the memory
integral of a rigid, perfectly inelastic bouncing ball (`analysis/bball.py`, no parameters).
Combined: u_wall ≈ −1.5×10⁻³ · (H/d) · (Γ − 1.31) · I_C(Γ) · g/(ω² d) per cycle.

Result (`analysis/scaling.py`, `results/scaling_law.png`): Γ = 2, 2.5, ω = 1.4, depth ×4, e, μw =
0.25–1 all within a factor 1.44 (most within 20%) with two constants. Fails:
- Γ = 1.5 (near onset; measured −0.03 vs −0.01),
- Γ ≥ 4 (period doubling: the bed no longer flies once per cycle; −0.39 vs −1.06 at Γ = 5),
- small amplitude A ≲ 0.4 d (ω = 3, 4): measured falls faster than 1/ω² (ω^−2.7). The flight
  gap is then below a grain size and the bed does not leave the floor as a block. The memory
  integral of the *measured* friction still predicts these two runs to 2% (−0.091 vs −0.089,
  −0.041 vs −0.040): the mechanism holds, only the rigid-block kinematics fail;
- μw = 0.1 (below threshold, see below), grain friction μ ≠ 0.5 (non-monotonic, not in the law).

## Wall-friction threshold
μw = 0.1 gives no drift although the wall still rubs (N_f = 1.2). Below a threshold near the
packing's own effective friction (~0.2 for 2D frictional disks), the friction is transmitted
through the jammed block as elastic shear and decelerates it as a whole: no shear band, no
relative motion, no rolls. Above it, slip localises in the 1–3 grain wall layer.

## Tilted walls (`runs/tilt`)
| tilt | −3° (inward) | 0° | +5° | +10° | +20° | +30° |
|---|---|---|---|---|---|---|
| u_wall | −0.40 | −0.26 | −0.07 | −0.08 | **+0.09** | **+0.03** |

Outward-sloping walls reverse the rolls (wall layer goes up, centre goes down) above ~15°. This
matches the reversal reported in experiments (my recollection of the literature, not
re-checked here) and follows from the mechanism: outward walls let the rising bed pull away
from them (little squeeze while the wall drags down) and wedge the falling bed against them
(strong squeeze while the wall drags up). −10° made a closed triangle with W = 20 and jammed
completely: not informative.

## Intruders (`runs/intruder_stiff`, 800 cycles)
- D = 4 d, frictional walls: rises steadily and reaches 80% of its final height at cycle 689.
  The "rides the convection" prediction from the measured centre upflow (no intruder) gives 694.
  This reproduces the classic result that intruders move with the rolls.
- D = 6 d: faster than the rolls (521 vs 834), and it also rises without walls (periodic box,
  550). So a second, size-dependent mechanism (inertia / void filling, with visible jumps at
  each impact) adds to convection for big intruders.
- D = 6 d, frictionless walls: stuck at y ≈ 7.5 for 800 cycles. One run only; may be a jammed
  configuration rather than a rule.
- Soft grains (kn = 2e4, `runs/intruder`): intruders rise 2–3× faster than the rolls and end
  up circling in the roll centres, not at the top. Another sign the soft regime is unphysical.
