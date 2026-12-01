# 63 — What sets the spread bed's dilation: the inertial-number graft fails; in 2D the extra height is depth-free, `Δh ≈ 0.06 v²/g`

Note 62 found that the spread give-back factor follows the spread bed's dilation over its sharp partner,
`f = exp(−20.4 dil)`. Its settings law for `dil` was a 3-variable fit that missed its precision bar. This note
looks for what sets `dil`.

**Candidates.** A descriptive scan of 53 valid pairs from notes 51–62 ranked the candidates by Spearman `ρ` with
`dil`:
- strongest: the ideal impact speed `v` of an inelastic ball on the plate, `+0.75`;
- next: `A` `+0.66`, `ω` `−0.66`, gap `+0.56`, `v/√kn` `+0.57`;
- weak, `|ρ| ≤ 0.25`: bed height `H`, dim, `X/X*`, `μ`, `μw`, `e`, landing and takeoff scatter, `w2`.

**Graft tested.** Dense granular flows dilate with the inertial number. At a spread landing the bed's velocity
changes by `v` over its height under a pressure `ρgH`, which gives `I = v d/(H √(gH))` and, at small `I`,
`dil = k I² = 49.1 v²/H³`. In-sample it matched note 62's 3-variable law with one parameter and no 2D/3D factor:
CV RMS `0.0073`.

It predicts a steep depth dependence, `dil ∝ H⁻³` at fixed `v`, which the in-sample runs barely constrain since
their depths are `20–36 d`. The test therefore varied depth 2.5× at fixed `v`.

Two competitors were frozen alongside it:
- `M_v`: `dil = 0.0627 v²/H`. The extra height `Δh` is independent of depth.
- `M_62`: note 62's law.

Code and data:
- Predictions, committed at `4e24a97` before any run started: `results/note63_predictions.json`. In-sample fit:
  `results/dil_inertial_fit.json`.
- 32 fresh runs, 16 sharp/spread pairs, seeds 41 and 42:
  - `runs/n63`, 2D at `Γ = 2.6`: `v = 2.0` and `3.2`, depths `18, 29, 45 d`, 240 recorded cycles;
  - `runs/n63_3d`, 3D at `Γ = 3.0`: `v = 2.6`, depths `18` and `35 d`, 120 recorded cycles.
- Script: `analysis/dil_inertial.py score` → `results/dil_inertial_blind.json`.
- The 3D runs at depth 18 and 35 for seed 42 were slowed by overnight machine sleep. The results are unaffected.

## 1. Scores (16 valid pairs of 16)

| prediction | result |
|---|---|
| G1: `M_I` predicts `dil` better than both competitors | **fail**: RMS `0.0230`, against `M_v` `0.0063` and `M_62` `0.0108` |
| G2: 2D, `dil(H18)/dil(H45) ≥ 6` at equal `v` (`M_I` ≈ 15.6, `M_v` ≈ 2.5) | **fail**: `2.2` at `v = 2.0`, `2.9` at `v = 3.2` |
| G3: settings-only `f = exp(−20.44 dil_I)` beats 0.75 and `M_62` | **fail**: `0.469` vs `0.295` and `0.283` |
| G4: note 62's `f(dil measured)` holds at new depths (RMS `≤ 0.20`) | **pass**: `0.122` |
| G5: 3D, same `k` (`|mean log(dil/dil_I)| ≤ 0.35`) | **fail**: `−0.40` |

The consequence rule fixed beforehand applies: G2 lands near 2.5, so the extra height does not shrink with depth
in 2D, and the inertial-number graft is wrong.

## 2. What the runs show

**2D: the extra height is set by the impact speed, not by depth.** The spread bed's absolute extra height
`Δh = h_spread − h_sharp`:

| `v` | `H = 18` | `H = 29` | `H = 45` |
|---|---|---|---|
| `2.0` | `0.20–0.25 d` | `0.38 d` | `0.25–0.26 d` |
| `3.2` | `0.49–0.52 d` | `0.64–0.71 d` | `0.42–0.46 d` |

- `Δh/v²` has a geometric mean of `0.060` over the 12 blind 2D pairs (range `0.041–0.096`). The in-sample
  value was `0.0627`.
- So `Δh ≈ 0.06 v²/g`: about 12% of the height `v²/2g` that a grain leaving the plate at speed `v` would reach.
  It does not depend on depth.
- The dilation `dil = Δh/H` therefore falls only as `1/H`, and deep beds give back almost as much as sharp ones.

**3D is steeper.** At `v = 2.6`, `Δh` is `0.65–0.67 d` at `H = 18` but `0.13–0.27 d` at `H = 35`.
- `dil` falls `6.4×` for `1.9×` the depth. That is close to the `H⁻³` scaling of `M_I` (`7.3×`), but `M_I`'s level
  is about `1.5×` too high at both depths. `M_v` predicts only `1.9×`.
- So the inertial-number scaling may hold in 3D and not in 2D. With two depths in a `W = 16 d` slab (`y` of
  thickness `5 d` is periodic in `sim/dem3d.c`, so only the `x` side walls exist), this is a lead, not a law;
  side-wall aspect ratio `H/W` (`1.13 → 2.19`) or 3D dissipation may enter.

**`f(dil)` holds again.** Note 62's law, with `dil` measured, predicts `f` on all 16 pairs to log RMS `0.122`. It
does so at depths from `18` to `45 d` and over `f = 0.48–1.18`.

Post hoc only: `M_v` was frozen in the predictions file, but it was not the registered hypothesis. Its blind
scores are:
- `dil` RMS `0.0063`, the best of the three laws;
- settings-only `f = exp(−20.44 · 0.0627 v²/H)`: log RMS `0.177`, against `0.294` for the best constant of
  this set (`0.74`).

## 3. Consequences

- The inertial-number graft is ruled out. It is not the depth that sets how much the spread bed dilates.
- In 2D, the frozen depth-free law `Δh = 0.0627 v²/g` did best on fresh runs. With note 62, it gives a
  settings-only spread factor `f = exp(−1.28 v²/(g H))`, which beats any constant here. Because it was not the
  registered hypothesis, it needs its own blind test, in 2D and with more 3D depths, before it enters law v8.
- In 3D, the depth dependence is steeper and unexplained.
- Progress stays at about 85%: 4 pieces of law v8 explained out of 5. Piece #5's give-back half has a blind law
  in `dil` (notes 62 and 63). Its settings form has a strong 2D candidate but is not yet tested as a hypothesis.
