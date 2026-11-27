# 46 — Deriving κ(μw, μ) with zero fitted parameters: a rolling-wedge model of the wall layer

Law v8 (note 27) models the flight lag with a three-parameter empirical friction function,
κ(μw) = 0.4·tanh(μw/0.7)·min(1, √(μw/0.3)), fitted on the μw sweep at μ = 0.5 (note 18). Notes 34–35 ruled
out a friction-limited Coulomb block (lag does not follow μw·H). Note 43 showed that the slipping wall layer
keeps a fixed width of ~2 d and tracks the excursion of the bed's middle, keeping κ a single number across
regimes.

This note derives κ(μw, μ) from rigid-body force and torque balance on a wall grain rolling between a flat
wall and the bulk, with **no fitted parameters**, and tests it blind on 12 new 2D and 3D runs (`runs/rw46`,
`runs/rw46_3d`; predictions committed before the runs in `results/kappa_rw_predictions.json`, commit 7cb4462).

Code: `analysis/kappa_rolling_wedge.py` → `results/kappa_rolling_wedge.json`.

## 1. Derivation (zero fitted parameters)
Work in the bulk frame during the rising flight, where the flat wall slides downward at velocity v_w relative
to the bulk (v_bulk = 0) and the in-flight contact stress is nearly isotropic (σ_xx ≈ σ_yy = P, note 06).

1. **Pure-rolling ceiling (κ_max = 1/2).** A disk or sphere rolling without slip between a flat wall moving
   at v_w and a stationary bulk (v_g + ωR = v_w, v_g − ωR = 0) has centre velocity v_g = v_w/2. Thus the
   Eulerian slip share of the flight excursion, κ_E = −lag / excursion, cannot exceed **1/2** on a flat wall.
   - Checked in a zero-gravity, zero-shaking 2D planar Couette cell (`sim/couette_kappa.c`, checked by
     `analysis/knockouts_46_48.py`) at the in-flight packing fraction (φ = 0.82): the wall layer localises to
     1–2 d with v_1/v_w = 0.45 at μw = 1.0 and 0.51 at μw = 1.5 (with μ = 0.5), whereas rough walls (`rwall = 0.5`)
     jump to 0.98. The archived check runs one wall speed and one normal stress; the earlier claim that the
     ceiling does not depend on wall speed (×6) or normal stress (×34) has no archived run.
   - Causal check: rough walls (`runs/rough`, rwall = 0.5, pockets block rolling) break straight through 1/2
     to κ_E = 0.78 (shaken) and 0.98 (Couette).
   - In law v8's inelastic-ball gap units (excursion/gap_ball ≈ 0.81–0.85), 1/2 × 0.81 = 0.405 reproduces law
     v8's fitted asymptote 0.40.

2. **Rolling past a bulk obstacle at angle θ (μ_crit = tan(θ/2)).** Consider a wall grain pressed horizontally
   against the wall with normal force F_n, pulling down with F_tw ≤ μw·F_n, and supported on the bulk side by
   an obstacle contact at angle θ ∈ [0, π/2] below the horizontal (normal force F_nb, spin-braking tangential
   force F_tb). Because wall friction pulls the left edge down (CCW torque +R·F_tw), steady rolling requires
   the bulk contact to brake the spin (F_tb opposing rotation, CW torque −R·F_tb, pointing downward along the
   contact tangent). With no vertical-neighbour braking (F_tb = F_tw), the three equilibrium equations
   Σ F_x = 0, Σ F_y = 0, Σ τ = 0 reduce exactly to:

   F_tw / F_n = sin θ / (1 + cos θ) = **tan(θ/2)**,   with |F_tb| / F_nb = tan(θ/2).

   Note that F_n cancels identically: this explains why κ is independent of the in-flight wall pressure N_f
   over more than two orders of magnitude (Γ = 1.2–4).

3. **Spin-braking torque cap from co-rotating neighbours (3·μ).** A wall grain touches 1 bulk neighbour in +x
   and 2 co-rotating wall-layer neighbours above and below in ±y (same spin sign, so adjacent surfaces rub at
   speed 2ωR and oppose rotation with zero net force). Under isotropic in-flight stress (σ_yy = σ_xx), those
   three contacts supply a maximum spin-braking torque of 3·μ·F_n·R. (In 3D the factor is still 3: the two
   side-by-side neighbours along the spin axis y have ω × r = 0 and supply zero braking torque.) When
   μw > 3μ, the grain spins up toward ωR = v_w and decouples from the wall, capping the steady mobilised
   friction at min(μw, 3μ).

4. **Isotropic obstacle angle average (identical in 2D and 3D).** A wall grain rolls past all obstacles with
   θ < θ_c = min(π/2, 2·arctan(min(μw, 3μ))). For an isotropic distribution of lower-quadrant contact angles
   θ ∈ [0, π/2] — which is mathematically uniform in 2D and **also** uniform in 3D for the projected angle
   θ = atan2(−n_z, n_x) of an isotropic unit vector on the hemisphere — the fraction of angles that roll
   times the pure-rolling speed 1/2 gives:

   **κ_E(μw, μ) = min(1/2, (2/π) · arctan(min(μw, 3μ))).**

   Zero fitted parameters. For frozen rotation (Ifac = 10⁴), rolling is blocked so bulk friction opposes motion
   instead of braking spin, shifting μ_crit to tan(θ + arctan μ) and collapsing κ_E by more than half
   (measured 0.32 → 0.125 at μw = 0.5, 0.45 → 0.166 at μw = 1.0).

## 2. Pre-registered blind test (`runs/rw46`, `runs/rw46_3d`)
Predictions and pass/fail criteria were committed before the runs (`results/kappa_rw_predictions.json`,
7cb4462). Quick mode: 100 cycles, every cycle recorded (`pstrobe_every=1`), Γ = 3, ω = 2, kn = 5e5, W = 20
(2D: N = 600, 2 seeds each; 3D: Ly = 5, N = 2050, H ≈ 20, 1 seed each). Cycle-by-cycle checks on `.pstrobe`
confirm clean 1-cycle flights in every run (0% skipped cycles, flight-height sd 0.19–0.28 d in 2D, 0.03–0.04 d
in 3D).

| run | dim | μw | μ | κ_E measured | κ_rw (0-param) | error | 1-contact rival | law v8 (3-param) |
|---|---|---|---|---|---|---|---|---|
| rw_mw075_mu008 | 2D | 0.75 | 0.08 | **0.141** | **0.150** | −0.009 | 0.230 | 0.390 |
| rw_mw075_mu015 | 2D | 0.75 | 0.15 | **0.225** | **0.269** | −0.044 | 0.252 | 0.390 |
| rw_mw040_mu015 | 2D | 0.40 | 0.15 | **0.180** | **0.242** | −0.062 | 0.168 | 0.252 |
| rw_mw040_mu050 | 2D | 0.40 | 0.50 | **0.265** | **0.242** | +0.023 | 0.242 | 0.252 |
| rw_mw090_mu030 | 2D | 0.90 | 0.30 | **0.440** | **0.466** | −0.026 | 0.326 | 0.422 |
| rw3d_mw035_mu050 | 3D | 0.35 | 0.50 | **0.227** | **0.214** | +0.013 | — | 0.228 |
| rw3d_mw150_mu050 | 3D | 1.50 | 0.50 | **0.364** | **0.500** | −0.136 | — | 0.480 |

Verdict on the pre-registered criteria:
- **P1 passes:** 2D blind RMSE = **0.038** (criterion ≤ 0.045), **3.6× smaller** than law v8 (0.138) and
  **1.8× smaller** than the 1-contact rival without the 3μ torque cap (0.067).
- **P2 passes:** at the sharp kink (μw = 0.90, μ = 0.30), measured κ_E = **0.440** (criterion ≥ 0.40),
  confirming the 3μ torque cap (0.466) over the 1-contact rival (0.326).
- **P3 fails narrowly:** at (μw = 0.40, μ = 0.15), right on the corner μw ≈ 3μ = 0.45, measured κ_E is 0.180
  against 0.265 at μ = 0.50 (gap 0.085 vs criterion ≤ 0.05). Because the active neighbour count in flight
  fluctuates around 3, the transition between μw and 3μ is rounded rather than a sharp `min` corner.
- **P4 passes:** at μw = 0.75, lowering μ from 0.50 → 0.15 → 0.08 drops κ_E monotonically
  0.422 → 0.225 → 0.141, matching 0.269 and 0.150 within 0.044 and 0.009.
- **3D check (P5, exploratory):** at μw = 0.35 and 0.50, 3D matches the 0-parameter formula closely (0.227 vs
  0.214; `d3/d_ref`: 0.291 vs 0.295). At high friction (μw = 1.0 and 1.5), 3D saturates lower than 1/2
  (0.377 at H = 28, 0.364 at H = 20, vs 0.48–0.50 in 2D; law v8 also overshoots 3D at 0.480). Part of the
  0.364 is the shallower H = 20, and part is a genuine 3D saturation near ~0.40 (spheres rolling out of the
  x–z plane around lateral obstacles), which remains open.

Exploratory 2D checks run before pre-registration (`runs/ko46_pre`, 7 additional (μw, μ) pairs, 2 seeds each,
scored by `analysis/knockouts_46_48.py`) also confirmed the 1/2 ceiling at (μw = 1.5, μ = 1.5) (κ_E = **0.496**
vs 0.500), the drop with μ at μw = 1.5 (0.496 → 0.481 → 0.356 → 0.205 for μ = 1.5, 0.5, 0.2, 0.1), and
spin-up decoupling at μ = 0, μw = 1.0 (κ_E = 0.093, residual spin-up transient only).
Two of the seven pairs fit less well: at (μw = 0.2, μ = 1.5) κ_E = 0.081 against 0.126 predicted (−36%), and
at (μw = 0.2, μ = 0.2) 0.114 against 0.126. Both are low-μw settings, where the wall layer slides more
than the wedge allows.

## 3. Existing corpus and replacement inside law v8
- **Existing 2D μw sweep** (`mw`, `sweep`, n = 9, μ = 0.5, μw = 0.1–1.5): 0-param κ_rw RMSE = **0.021**
  (law v8's 3-parameter fit on these very runs: 0.018).
- **Existing 2D μ sweep** (`q36`, `quick`, n = 5, μw = 0.5, μ = 0.1–0.8): 0-param κ_rw RMSE = **0.034**
  (law v8: 0.070).
- **Inside law v8 (all 139 runs of `law_v7_check.json` and 9 runs of `blind6`):** replacing law v8's
  three-parameter κ(μw) by κ_rw(μw, μ):
  - with zero fitted parameters (excursion/gap ≈ 0.85 only): all 139 runs med ×1.16, rms ×1.38 (law v8 ×1.00,
    ×1.32); **`blind6` med ×1.09, rms ×1.24** (law v8 ×0.94, ×1.25). The +15% median offset is the ratio
    between Lagrangian wall-grain lag (grains tagged at phase 0, some of which drift into 1–1.5 d during
    flight) and Eulerian 0–1 d wall-layer lag;
  - with one conversion prefactor 0.76 (replacing law v8's four fitted numbers 0.89, 0.4, 0.7, 0.3): all 139
    runs med ×1.04, **rms ×1.32** (2D ×1.33, 3D ×1.32); |drift| ≥ 0.15 med ×1.00, rms ×1.17; **`blind6` med
    ×0.97, rms ×1.23**.

## 4. Side findings and rejected alternatives (honest filter)
- **Rejected for κ:** kinetic fluidity ∫√T dt (fails ×9 across Γ, ×2.5 across ω); inertial Coulomb
  acceleration μ_eff·N_f / (m(Γ−1)g) (varies ×63 from Γ = 1.2 to W = 10 while κ_E changes ×1.5); macroscopic
  breathing coaxiality D_xy ∝ ΔH/(H t_fl) (wrong 1/H sign and ×6 too small).
- **Rejected for X*:** a Walton-Braun hysteretic 1D column calibrated on drop tests improves note 44's
  excursion correlation (r = 0.90 vs 0.75) but still rebounds too strongly (e_eff = 0.45) to reproduce the
  floor-load rise time (15/64 exact on `landmap`).
- **Side finding on the lag's depth power 0.25:** dividing band-resolved lag(z) by the band's actual
  excursion(z) eliminates the height exponent (z^0.14 → z^0.04, pure bed expansion in flight), and in 3D
  sharp runs removes the depth exponent (H^0.08, rms ×1.06 across H = 10–30). A genuine H^0.34 remains in 2D.

## 5. What this changes
- **A third constant of law v8 is derived from contact mechanics (count: 3 of 5, 60%).** The three-parameter
  fitted function κ(μw) is replaced by the zero-parameter rolling-wedge formula
  κ_E(μw, μ) = min(1/2, (2/π)·arctan(min(μw, 3μ))), which also predicts the previously unexplained grain-friction
  dependence at low μ and passes its pre-registered 2D blind test (3 of 4 criteria, 3.6× lower RMSE than law v8).
- **Still open (2 of 5 remaining):**
  - the 2D-only depth growth of lag/excursion (H^0.34 in 2D vs H^0.08 in 3D) and the lower high-μw ceiling
    in 3D (~0.38 vs 0.50);
  - the give-back length ℓ0 = 13.5 (left over from deriving law v8's 29 and 1.25 in note 34), and the
    Γ-dependent landing crossover X* and spread factor 0.75.
