# 54 — Piece #5 as a two-stage return map: the test fails; spread landing is scatter, not period doubling

Piece #5 of law v8 (the landing crossover `X*(Γ, D)` and the spread give-back factor `f`) is still empirical
after notes 47–53. Notes 51–52 describe crossing `X*` as a period doubling of the flight. This note tests a
mechanism for that picture, borrowed from impact oscillators with sticking (Budd, Nordmark): split each cycle
into two maps.

- **Ball stage:** takeoff phase `φ_T(k)` → landing `ℓ(k)`. Exact for an inelastic ball.
- **Memory stage:** landing `ℓ(k)` → next takeoff `φ_T(k+1)`. Flat for a rigid ball, which always leaves at
  `sin φ = 1/Γ`; an elastic bed might remember how it landed, more so at larger `X = Hω/√kn`.

The flight should double where the composite slope `λ = s_b · s_m` reaches `−1`.

Code and data:
- Predictions, committed at `01fca43` before any slope was computed: `results/note54_predictions.json`.
- Addendum declaring the quality-cut pass V1, committed at `40e55f4` before any output was read.
- Script: `analysis/return_map.py` → `results/return_map.json` (pre-registered pass) and
  `results/return_map_v1.json` (V1).
- No new simulation. The input is every existing run with `.pstrobe` frames and `Γ > 1`: 373 runs, of which
  251 have at least 30 takeoff → landing → takeoff chains (122 have too few recorded cycles or flights).

## 1. Measures (fixed beforehand)

- `b(t)` is the bed bottom: the 5th percentile of grain heights in the box frame, minus its rest level. It is
  built over consecutive recorded cycles, from 48 bins per cycle, skipping simulation cycles 0–19.
- Takeoff and landing are where `b` crosses 0.3 d upward and then downward. Airborne stretches shorter than
  3 bins are dropped.
- `s_b` is the OLS slope of `ℓ(k)` on `φ_T(k)`. `s_m` is the OLS slope of `φ_T(k+1)` on `ℓ(k)`.
  `λ = s_b s_m`, and `λ_direct` is the OLS slope of `φ_T(k+1)` on `φ_T(k)`.
- The landing class comes from the floor-load rise of note 51: sharp if `≤ 7` bins, spread if `≥ 11`.

**One wording choice made while coding.** The predictions say "after the first 20 cycles". Many run sets only
record cycles 40–79. Skipping 20 *recorded* cycles would have left fewer than 30 chains in most of them, so
the script skips simulation cycles 0–19. This was fixed after a 4-run test that printed slopes, and before the
full pass.

**V1 pass.** Declared before any of the full output was read. An inelastic ball rises at most 0.3–0.9 d in
several sets (`lowg53`, `spread52`, `gb50` at `Γ = 3`, `ex43`), so a 0.3 d threshold is at noise level there.
In `spread52/s2_G32_w32_H36_sharp_s11` the rest level also drifts by +0.3 d over 40 cycles. V1 makes two
changes:
- the rest level is taken locally, as the minimum over the current and previous cycle;
- it keeps only runs whose ideal ball gap reaches `≥ 1.5 d` (245 runs, 177 with enough chains).

V1 is a post-hoc quality cut. The pre-registered pass is the official score.

## 2. Scores

| prediction | mark set beforehand | pre-registered pass | V1 |
|---|---|---|---|
| P1: memory slope grows with `X/X*_47` | `ρ ≥ +0.4`, median `|s_m| < 0.2` at `X/X* < 0.3` | `ρ = +0.15` (n = 226), median `0.09` (n = 57) — **fail** | `ρ = +0.18`, `0.08` — **fail** |
| P2a: `λ` fit reaches `−1` at `X/X*_47 ∈ [0.7, 1.4]` | | at `8.5` (slope `−0.12`) — **fail** | at `7.0` — **fail** |
| P2b: `λ_direct ≤ −0.5` in `≥ 75%` of spread runs, `> −0.5` in `≥ 85%` of sharp runs | | `4%` of 25 spread runs; `99.5%` of 218 sharp runs — **fail** | `6%` of 17; `99%` of 156 — **fail** |
| P3: `s_m` does not depend on `μw` or `e` | `|ρ(res, μw)| < 0.3`, `≥ 80%` of `e ≠ 0.8` runs within 2 SD | `ρ = −0.07`, `8/8` — pass | `ρ = −0.12`, `6/8` — fail |
| P4: ball stage is the exact ball | sign `≥ 80%`, `|s_b − s_b^ball| ≤ 0.3` in `≥ 70%` | sign `99.5%`, within 0.3 in `42%` — **fail** | sign `99%`, `50%` — **fail** |

**What the numbers say.**
- The memory stage is nearly flat everywhere. Median `s_m` is `+0.06` in sharp runs and `+0.14` in spread
  runs. The composite slope never comes near `−1`: the median `λ` is `−0.05` (sharp) and `−0.23` (spread).
  P3 passes in the official pass only because there is almost nothing to explain.
- The ball stage has the right sign in nearly every run. Its size is smaller than the exact ball's.
  - In 2D the median `s_b / s_b^ball` is `0.77` (`0.86` in V1).
  - In 3D it is `0.48`. 3D beds take off over only `±4°`, so phase noise of about 1–2° pulls the OLS slope
    toward zero (errors in the variable).
  - A 3D flight slowed by the walls would also flatten the slope. This note cannot separate the two causes.

**Verdict.** P1 and P2 fail in both passes. As the predictions file states, the two-stage map with `X` as its
only memory variable is not the mechanism of Piece #5. Piece #5 stays on note 47's empirical `X*`.

## 3. What the data show instead (descriptive, looked at after scoring)

These are not tests. They came from looking at the output once P1 and P2 had failed.

1. **Takeoff phase does not alternate. Flight height does, on both sides of `X*`.** Run on the 22
   `spread52`, `spread52_3d` and `xstar51 gb2_G30` runs, `skips.py` gives the lag-1 correlation of the flight
   rise, `ρ_rise`:
   - `−0.42` to `−0.91` in the sharp and between runs;
   - `−0.58` to `−0.81` in the spread runs.

   Over the same runs, `λ_direct` stays between `−0.46` and `+0.88`. The high/low alternation that notes 51–52
   saw is real, but it lives in the height of the flight, not in its timing. It is also already present in
   sharp runs at `Γ ≥ 3`, near the inelastic ball's own period doubling, `Γ_pd ≈ 3.3`. So it cannot be what
   switches landing from sharp to spread.
2. **What switches is the landing becoming irregular.** The cycle-to-cycle spread of the landing phase,
   `SD(ℓ)`, rises with `X/X*_47` (Spearman `+0.64`, n = 251). It exceeds 20° in:
   - `96%` of spread runs and `5.5%` of sharp runs;
   - by `X/X*` bin: `5%` (`< 0.5`), `14%` (`0.5–0.8`), `54%` (`0.8–1.2`) and `100%` (`> 1.2`).

   The switch sits at `X/X*_47 ≈ 1`. So note 47's crossover is real, but it marks a landing that scatters
   by ±35° from one cycle to the next, not a clean 2-cycle. The spread floor-load signature (`rise ≥ 11`
   bins) is what an average over scattered landings looks like.

## 4. Consequences

- Piece #5 stays partial. Progress stays at about 80%: 4 pieces of law v8 are explained out of 5, and this
  note removes one candidate mechanism without adding one.
- The period-doubling wording of notes 51–52 should read "flight height alternates (also below `X*`); above
  `X*` the landing phase scatters".
- The next candidate follows from §3.2: what makes the landing scatter once the column's acoustic round trip
  is long compared with the flight? It must be tested with fresh predictions, because §3 was found by looking.
  It also bears on `f`: if spread landings are scattered rather than alternating, `f` is an average give-back
  over a spread of landing phases, not `E_high` versus `E_low`.
