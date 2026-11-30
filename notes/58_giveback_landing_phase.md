# 58 — The spread give-back factor from the landing phase: the test fails, and per-cycle give-back is mis-attributed

Law v8 and the coherent model multiply give-back by a constant `f` (fitted at 0.75) when the landing is spread.
Note 52 left `f` between 0.50 and 0.75, within the seed scatter.

An exploration on `runs/spread52` and `runs/xstar51` suggested a mechanism. Those runs are in-sample, already
seen.
- **Observation 1.** Per-cycle give-back `G_c = drift_c − lag_c` falls with the absolute landing phase `ℓ`, to
  near zero after about 340°.
- **Observation 2.** Spread runs land later (median `ℓ` 320–363° vs 300–310° for their sharp partners).
- **Reading.** The wall layer gives back only while the plate still accelerates upward after landing. The push
  left is `∝ 1 − cos ℓ`, which ends at 360°.

The model built on that reading has no free parameters:

`f_pred = H(spread)/H(sharp)`, where `H = Σ L_c h(ℓ_c) / Σ L_c` and `h = 1 − cos ℓ`.

Code and data:
- Predictions, committed at `adbe495` before any run: `results/note58_predictions.json`.
- Runs: 20 fresh runs, sharp and spread pairs with 2 seeds, flights visible (ideal gap 1.2 d).
  - `runs/n58`: 2D at `Γ = 2.0, 2.5, 3.0`.
  - `runs/n58_3d`: 3D at `Γ = 2.5, 3.0`.
- Script: `analysis/giveback_landing.py` → `results/giveback_landing.json`.

## 1. Scores (9 valid pairs)

The pair `3D Γ = 2.5, s11` is invalid: its intended-sharp run came out spread (`rise = 42`).

| prediction | result |
|---|---|
| F1: the `h`-model beats `f = 0.75` and `f = 0.50` on RMS of `log(f_pred/f_obs)` | **fail**: `0.61` vs `0.36` (`f = 0.75`) and `0.47` (`f = 0.50`) |
| F2: within `×1.3` on `≥ 70%` of pairs | **fail**: `4/9` |
| F3: pooled per-cycle `E` falls monotonically over the 290–305, 305–320, 320–335 and 335–350° bins, with the last bin `< 0.15` | **fail by 0.004**: `0.307, 0.311, 0.094, 0.050` |

**Per pair**, `f_obs` against `f_pred`:

| setting | seed 11 | seed 12 |
|---|---|---|
| 2D `Γ = 2.0` | `0.83` vs `0.92` | `0.77` vs `0.81` |
| 2D `Γ = 2.5` | `0.78` vs `0.48` | `0.37` vs `0.42` |
| 2D `Γ = 3.0` | `1.11` vs `0.45` | `0.59` vs `0.27` |
| 3D `Γ = 2.5` | invalid | `0.39` vs `0.31` |
| 3D `Γ = 3.0` | `0.89` vs `0.34` | `0.74` vs `0.33` |

The model predicts far too little give-back for spread runs at `Γ = 3`.

## 2. Why: late landings' give-back is credited to the next cycle

The per-cycle measure (`cycle_giveback.per_cycle`) cuts the motion at the plate phase 0/360°. When a flight
lands near or after 360°, the slip that gives the lag back happens after the cut. It is then credited to the
next cycle's frame. That frame often has no detectable takeoff of its own, so it shows give-back without lag.

I checked this after scoring, on all 10 spread runs:
- 10–20 of 60 cycles have no takeoff of their own;
- those cycles carry **20–72% of the run's total give-back** (2D `Γ = 3`: 29–36%; 3D: 61–72%);
- their apparent `E` is 4–5, because the give-back has almost no lag in front of it.

Leaving them out, the remaining cycles look nearly give-back-free (3D spread: `E = 0.06–0.11`). The run total
does not (`E_agg = 0.15–0.34`). The sharp partners have no such cycles: every cycle has its own takeoff.

**Consequences for earlier claims:**
- **The exploration's "give-back ends at 360°" is a bookkeeping artifact,** not physics. The give-back still
  happens. It falls on the other side of the frame cut.
- **Note 51's and note 52's "the high flight gives back almost nothing" (`E_high = 0.04–0.08`) used the same
  per-cycle frames.** It is very likely the same artifact.
  - A high flight lands late, and its give-back is booked into the following low cycle.
  - That also explains why the low cycles looked like they give back more than a regular bed.
  - The run total `E_agg` (ratio of sums over all cycles) is unaffected, and it is what f is scored on.
- Note 54's period-doubling and landing-scatter results do not use give-back, so they are not affected.

## 3. What the blind runs say about f itself

Measured on the run totals, `f_obs` over the 9 valid pairs:
- mean `0.72`, geometric mean `0.68`;
- range `0.37–1.11`, with seed pairs differing by up to `×2` (2D `Γ = 2.5`: `0.78` and `0.37`).

A constant `f ≈ 0.7` is as good as anything tested: `f = 0.75` has RMS `×1.43`. This is the first blind
confirmation that `f` is well below 1 and well above 0 in 3D with 2 seeds and at `Γ ≤ 2.5` (3D `Γ = 2.5`:
`0.39`; 3D `Γ = 3`: `0.89`, `0.74`). The seed scatter is as large as the gap between 0.5 and 0.75, so a single
pair cannot pin `f` any closer.

## 4. Consequences

- Piece #5 stays partial. Progress stays at about 80%: 4 pieces of law v8 explained out of 5.
  - `f` remains an empirical constant, now blind-checked at about 0.7 ± a factor 1.4 per pair.
  - The landing-phase mechanism is ruled out in its `1 − cos ℓ` form, and its premise was an artifact.
- **Per-cycle give-back must be cut at takeoff, not at plate phase 0.** Each flight should be booked from one
  takeoff to the next. Any future per-flight analysis of give-back needs this. Note 51/52's `E_high/E_low`
  should be redone with it before it is cited again.
