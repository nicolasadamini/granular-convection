# 60 — No hidden run-level state: the give-back wanders inside a run, and f follows the share of two-cycle flights

> **Update (note 61):** §3's `f(w2)` trend failed its blind test (`ρ = +0.51` on 11 fresh pairs). It was a confound of the in-sample sets.

Note 59 measured the spread give-back factor at `f = 0.75` pooled. It also found that single pairs scatter
`×1.45`, more than flight sampling allows. This note asks what that extra scatter is:
- a slow run-level state, such as a denser wall layer that one seed happens to build;
- a state local to one side wall;
- or a wander inside every run.

Code and data:
- Predictions, committed at `c3f4352` before any scored run was measured: `results/note60_predictions.json`.
  The only earlier output was a format check on two `gb50` runs outside the sets, disclosed in the file.
- No new simulation. 114 existing runs with consecutive per-cycle frames, giving 45 seed pairs (same name
  except `_s11`/`_s12`, same landing class):
  - `runs/xstar51*`, `runs/spread52*`, `runs/n58*`, as in note 59;
  - `runs/n55`, `runs/n55b`, `runs/n56`, never before used for give-back.
- Scripts:
  - `analysis/giveback_slow.py` → `results/giveback_slow.json` (scored). It uses note 59's per-flight booking.
    Give-back is computed for the whole run, per side wall and per half of the run. It also measures the
    wall-layer packing and the wall contacts per side.
  - `analysis/giveback_slow_posthoc.py` → `results/giveback_slow_posthoc.json` (descriptive, §2–3).

## 1. Scores

| prediction | result |
|---|---|
| S1b: seed scatter of `log E` `≥ 2×` flight-sampling noise | **fail**: `0.201` vs `0.122`, ratio `1.65` |
| S1: halves of one run agree better than seeds (`SD ≤ 0.6×` seed SD) | **fail**: halves `0.236`, seeds `0.201` (ratio `1.17`) |
| S2: the two side walls differ beyond noise (`SD(log E_L/E_R) ≥ 1.5×` noise) | **fail**: `0.227` vs `0.161` (`1.41`) |
| S3: the denser wall side gives back less, `ρ ≤ −0.30` (114 runs) | **fail, opposite sign**: `ρ = +0.30` |
| S4: the seed with the denser wall layer gives back less, `ρ ≤ −0.30` (45 pairs) | **fail**: `ρ = +0.16` |

Descriptive (not registered as predictions):
- Wall contacts against the give-back difference: `ρ = +0.25` between sides and `+0.31` between seeds.
- Bed height against the give-back difference between seeds: `ρ = −0.40`. The seed whose bed sits taller
  (looser) gives back less.

## 2. What the scatter is (descriptive)

- **Give-back wanders within a run.** The first and second halves of one 60-cycle run, about 30 flights each,
  differ by `SD(log) = 0.236`. Flight-sampling noise is `0.17`.
  - There is no trend between halves: mean `log(E_h2/E_h1) = +0.016 ± 0.022`, so it is not an unfinished
    transient.
  - Flight-to-flight correlation of the give-back is small (`−0.08, +0.15, −0.02` at lags 1–3).
  - A block bootstrap with blocks of 3–10 flights gives the same noise as single flights.
  - So the wander is slower than about 10 flights but shows up within 30.
- **Seeds differ about as much as halves of one run.** The excess over noise is about `0.16` in `log` in
  both cases.
  - At most about half of the run-to-run excess can be a fixed run-level state: about `±8%` in `E`.
  - The rest is the same wander, averaged over 60 cycles.
- **The side walls do not hold separate states,** beyond a weak excess (`×1.41` of noise).
- **Wall-layer packing does not explain the scatter, and its sign is the opposite of note 50's Janssen
  reading.** The side or seed with the denser wall layer gives back slightly more, not less.

**What this means for f.** One 60-cycle run pins `E` only to about `±15%` (seed-pair SD `0.20` in `log`), so one pair pins `f`
only to about `×1.2–1.3`. Single-pair values of `f` from 0.4 to 1.2 are mostly this noise. At the 9 settings with two seeds, the two
`f` values differ by `0.34` in `log` (RMS).

## 3. What f does follow across settings (descriptive, in-sample)

Note 59's 23 pairs average to 14 settings, using the geometric mean over seeds.

| `ρ` with `log f` across settings | value |
|---|---|
| share of lag in two-cycle flights, `w2` | **`−0.69`** |
| `Γ` | `+0.40` |
| 3D (against 2D) | `−0.43` |
| `X/X*_47` of the spread run | `+0.04` |

- **Settings where more of the lag sits in two-cycle flights give back less.** In those flights the bed skips
  a takeoff.
  - 2D at `Γ = 3.2–3.8` with `w2 ≈ 0.2–0.5` has `f ≈ 0.85–1.2`.
  - 2D at `Γ = 2.5` with `w2 ≈ 0.6–0.7` has `f ≈ 0.5`. The 3D settings have `w2 = 0.54–0.78` and
    `f = 0.32–0.83`.
  - The 3D–2D difference of note 59 (`0.69` against `0.80`) may be the same effect: 3D spread runs have higher
    `w2`.
- **How far past `X*` the spread run sits does not matter** (`ρ = 0.04`).
- This is in-sample, and `w2` is measured in the run itself, so it is not yet a law. Note 59 showed that note
  50's cage law on merged flights predicts only `f ≈ 0.87–0.98`. The real effect of merging is stronger than
  that law gives.

## 4. Consequences

- Piece #5 does not move. Progress stays at about 80%: 4 pieces of law v8 explained out of 5.
- **Correction to note 59.** It said that "something slower than one flight sets each run's give-back".
  - There is no hidden per-run setting of any size. The give-back wanders inside every run on a 10–30-cycle
    scale.
  - Note 59's `×1.45` pair scatter is that wander, plus a real dependence of `f` on the settings (§3).
- **Practical rule.** Testing `f` needs pooled pairs, or runs much longer than 60 cycles. A single pair cannot
  separate `f = 0.5` from `f = 0.75`.
- **Next lead for `f`.**
  - Predict `w2`, the share of lag in two-cycle flights, from the settings. It is a measure of how often the
    spread bed skips a takeoff, so it belongs with the `X*` half of piece #5.
  - Then test `f(w2)` blind.
  - The obvious form is `f = 1 − (1 − r)·w2`, with `r` the give-back ratio of two-cycle to one-cycle flights:
    `0.69` measured, `≈ 0.9` from note 50's law. It needs one more factor: one-cycle flights in spread runs
    also give back less than in sharp runs (`0.86×`).
