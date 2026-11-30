# 59 — Give-back booked per flight: the high-flight collapse was an artifact, and f = 0.75 holds on the run totals

Note 58 found that per-cycle give-back is cut at plate phase 0. A late landing's give-back then falls into the
next cycle's frame. This note books give-back per flight instead and redoes notes 51–52's high/low split.

**The new booking.** Each flight owns the window that starts on the plate before its takeoff and ends on the
plate before the next takeoff. The cut is at the on-plate midpoint, halfway between the previous landing and
the takeoff, using note 54's 0.3 d bottom crossings.
- Cutting at the takeoff itself was tried first, on one run outside the scored sets (`n55_G16_X150_s11`). It
  split the on-plate slip just before takeoff (note 53) from its flight: `E_agg` read `0.235` against `0.317`
  per cycle. With the midpoint cut the two read `0.321` and `0.317`. Both are disclosed in the predictions file.
- In each window, the wall and band grains are chosen at the window start. `lag` is the largest drop of the
  wall-minus-band displacement, and `drift` is its end value.

Code and data:
- Predictions, committed at `17855e4` before any scored run was measured: `results/note59_predictions.json`.
- No new simulation. The 50 existing runs with per-cycle frames:
  - `runs/xstar51`, `runs/xstar51_3d` (note 51);
  - `runs/spread52`, `runs/spread52_3d` (note 52);
  - `runs/n58`, `runs/n58_3d` (note 58).
- Scripts: `analysis/giveback_flight.py` → `results/giveback_flight.json` (scored); §3's descriptive numbers from
  `analysis/giveback_flight_posthoc.py` → `results/giveback_flight_posthoc.json`.

## 1. Scores

| prediction | result |
|---|---|
| Q1: where per-cycle `E_high ≤ 0.10`, per-flight `E_high ≥ 0.20` on `≥ 75%` | **pass, `24/26`** |
| Q2: same runs, per-flight `E_high/E_low ≥ 0.40` on `≥ 75%` | **pass, `26/26`** |
| Q3: on sharp runs, `E_agg` per flight within 15% of `E_agg` per cycle on `≥ 80%` | **pass, `20/20`** (ratios `0.94–1.08`) |
| Q3b: note 58's blind `f`, re-measured per flight, within `×1.2` on `≥ 7/9` pairs | **pass, `7/9`** |
| Q4: the cage law's Jensen effect over per-flight lags gives `f_J ∈ [0.90, 1.00]` and does worse than `f = 0.75` | **pass**: mean `f_J = 0.96`; RMS `×1.59` against `×1.46` |
| Q5: late landings give back less, `ρ(ℓ, E) ≤ −0.30` over flights of spread runs | **fail** (as I bet): `ρ = −0.10` over 802 flights |

**Q1 and Q2 in numbers.**
- On the 26 runs where the per-cycle `E_high` is `0.03–0.10`, the per-flight `E_high` is `0.13–0.53`.
- The two runs below `0.20` are `n58_3d_G25_spread_s12` (`0.13`) and `gb3_G30_soft_s11` (`0.19`). They are also
  the two runs with the lowest give-back overall (`E_agg = 0.16` and `0.23`).
- Per flight, `E_high/E_low` is `0.44–1.27` (geometric mean `0.73`). Per cycle it was `0.02–0.18`.
- The per-cycle `E_low` values above 1 (up to `2.67`) vanish as well. Those low cycles were carrying the
  previous high flight's give-back.

**Q3b, pair by pair.** Booked per flight, `f` changes by less than 5% on 7 of the 9 pairs. The two `Γ = 2`
pairs move from `0.83` and `0.77` to `1.02` and `1.09`. Their spread runs have the most two-cycle windows that
the phase-0 cut had split.

## 2. What changes

- **Notes 51–52's "Period-2 high-flight give-back collapse" (`E_high = 0.04–0.08`) is withdrawn.**
  - High flights give back a share comparable to low flights: `0.73×` on average (geometric mean). Their lag is
    larger, so note 50's cage law expects them to give back somewhat less, but §3 shows it accounts for only part of the gap.
  - The collapse came from cutting the cycle at phase 0 while high flights land after 360°.
  - Note 51's P3 and note 52's P4 high-flight criteria were therefore scored on an artifact.
  - The other results of notes 51–52 do not use the high/low split: `f = 0` ruled out in the stiff regime,
    `Γ = 1.5` against `1/(Γ − 1)`, and the soft-`kn` lag amplification. They stand.
- **The run-total give-back is robust to the booking.** On sharp runs the two bookings agree within 8%. On
  spread runs they agree within 10%, except the 2D `Γ = 2` runs (`×1.22`, `×1.37`) and one 3D `Γ = 2.5` run (`×1.18`).

## 3. What f is, measured per flight (descriptive, looked at after scoring)

On the 23 sharp-or-between versus spread pairs of the three sets:

| quantity | value |
|---|---|
| pooled `f` (weighted by each pair's bootstrap error over flights) | **`0.754`, 95% interval `[0.716, 0.793]`** |
| unweighted geometric mean | `0.739` |
| 2D (16 pairs) / 3D (7 pairs) | `0.80` / `0.69` |
| pair-to-pair scatter | `×1.45` (SD of `log f` = 0.37) |
| flight-sampling noise per pair (bootstrap over flights) | `×1.15` (SD of `log f` = 0.14) |

- **Law v8's fitted `f = 0.75` is what the corrected booking gives on 23 pairs** (2D and 3D, `Γ = 2–3.8`).
  It stays an empirical constant.
- **The pair-to-pair scatter is real.** It is 2.7× larger than flight-sampling noise (`χ² = 168` on 22 degrees
  of freedom).
  - Most of it is between seeds at the same settings. In 2D at `Γ = 2.5` the two seeds give `0.79` and `0.39`;
    at `Γ = 3` they give `1.10` and `0.59`.
  - So something slower than one flight sets each run's give-back. (Note 60 corrects this: there is no hidden
    per-run state. The give-back wanders within every run on a 10–30-cycle scale, and `f` also depends on the
    settings.)
  - The sharp partners scatter as much as the spread runs (2D `Γ = 2.5`: `E = 0.53` and `0.77`), and `log f`
    correlates with the sharp partner's `E` (`ρ = −0.76`). Part of that correlation is built into the ratio.
- **Where the loss sits.** In a spread run, 25–78% of the lag sits in two-cycle flights, where the bed skips a
  takeoff.
  - Two-cycle flights give back `0.69×` as much as the same run's one-cycle flights.
  - One-cycle flights give back `0.86×` as much as the sharp partner.
  - So the loss is spread over both kinds of flight. It is not concentrated in late or long flights.
  - The share of lag in two-cycle flights correlates with `log f` (`ρ = −0.57`).
- **Mechanisms ruled out (zero parameters, using note 50's law per flight):**
  - Jensen over the per-flight lags: `f ≈ 0.96`.
  - Two-cycle flights booked as one large lag, with note 50's cage law on the flight lag rather than the cycle
    lag: `f = 0.87–0.98`, RMS `×1.51` against `×1.45` for `0.75`.
  - Note 50's cage dependence on lag is too weak to produce `f ≈ 0.75`.

## 4. Consequences

- Piece #5 does not move. Progress stays at about 80%: 4 pieces of law v8 explained out of 5.
  - The `f` half is now cleanly measured: `0.75 [0.72, 0.79]` pooled over 23 pairs with per-flight booking.
    The constant in law v8 is right on average.
  - Its mechanism is still unknown. Ruled out so far: the landing phase (note 58), high-flight collapse (this
    note), the cage law's nonlinearity and flight merging (this note).
  - Per run it scatters `×1.45` around the constant, beyond sampling noise.
- **Use per-flight booking for any future per-flight or per-cycle give-back analysis.** Run-total `E_agg` is
  safe either way on sharp runs.
- **Next lead for `f`.** Find the slow per-run variable behind the seed-to-seed scatter. Candidates: the
  packing fraction of the wall layer, the roll strength, or the wall-contact count. Each run's give-back would
  need to be split into long blocks and correlated with them.
