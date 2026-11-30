# 55 — Above X* the bed's takeoff jitters, and the ball stage amplifies it; the jitter follows X(Γ − 1)

Note 54 found that crossing note 47's `X*` does not double the flight. Instead, the landing phase starts to
scatter from one cycle to the next. That finding was descriptive and came almost entirely from `Γ = 3` runs.
At `ω = 2` and `Γ < 2.5`, an inelastic ball rises less than 1 d, so a 0.3 d takeoff threshold cannot see the
flight.

This note uses fresh 2D runs with `ω` lowered so the flight is visible at every `Γ` from 1.6 to 3.0. The
predictions file aimed for an ideal gap of about 3 d, but its `ω` formula counted `Γ` twice. The real ideal
gaps are `1.86, 1.50, 1.20, 1.00 d` at `Γ = 1.6, 2.0, 2.5, 3.0`. That is still 3–6 times the 0.3 d threshold,
but the gap shrinks as `Γ` grows, so gap size and `Γ` are confounded in these runs (§2 and note 56). Lowering `ω` does not change the cost per cycle at fixed `X = Hω/√kn` and `H`. It asks three questions:
1. Is spread landing the same as landing scatter?
2. Is that scatter the takeoff jitter, amplified by the exact ball?
3. What sets the takeoff jitter?

Code and data:
- Predictions and run list, committed at `2dfdc83` before any run started: `results/note55_predictions.json`.
- Addendum `n55b`, committed at `fe82fa9`.
  - Only the measured bed height of the first finished run had been read when it was written: `H = 28.5 d`
    instead of the 33 d assumed, which put every `X` 14% below its target.
  - It reruns the same targets with `kn` corrected, with seeds 11 and 12.
- Runs: `runs/n55` (14 runs) and `runs/n55b` (28 runs).
  - Settings: 2D, `N = 600`, `W = 20`, `μ = μw = 0.5`, `e = 0.8`, 100 cycles, every cycle recorded.
  - About 1 min each. Batch logs are kept, raw outputs are gitignored.
- Script: `analysis/landing_scatter.py` → `results/landing_scatter.json`.
  - It uses note 54's pre-registered return-map measure, unchanged.
  - Every run is scored at its measured `X`.

## 1. Scores (42 runs)

| prediction | mark set beforehand | result |
|---|---|---|
| A1: Floquet right at `Γ = 1.6`, note 47 right at `Γ = 3.0` (runs where the two disagree) | majority at each `Γ` | **fail, the reverse.** At `Γ = 1.6` note 47 is right `4/4` (sharp at `X = 0.23–0.30`, where Floquet says spread), and also `2/2` at `Γ = 2.0`. Floquet is right at `Γ = 2.5` (`2/2`) and at `Γ = 3.0` (`1/1`). |
| A2: the "better" formula at each `Γ` matches `≥ 10/14` of classed runs | `≥ 0.714` | **fail**, `24/35 = 0.686`. Over all runs note 47 gets `30/35` and Floquet `27/35`. |
| M1: spread ⇔ `SD(ℓ) > 20°` | `≥ 85%` | **pass**, `31/35 = 89%` |
| M2: `SD(ℓ) / (|s_b^ball| · SD(φ_T))` in `[0.75, 1.5]` | `≥ 75%` | **pass**, `41/42 = 98%`, median `1.18` |
| M3: takeoff jitter `SD(φ_T)` set by `φ_w = 2X/0.629` alone, pooled with note 54's V1 runs | `ρ ≥ 0.6` and `|ρ(residual, Γ)| < 0.3` | **fail**, `ρ = 0.50` (n = 219), `ρ(residual, Γ) = +0.28` |

**Reading.**
- **The landing scatter is the takeoff jitter times the exact ball's slope (M2).** That holds at every `Γ`
  from 1.6 to 3.0, with a factor of about 1.2. The ball stage adds no scatter of its own. It amplifies,
  more at high `Γ` (`|s_b^ball| = 0.77` at `Γ = 1.6`, `1.47` at `Γ = 3.0`).
- So the root of the crossover is the takeoff, not the landing.
- **The four M1 misses** are all spread runs whose landing scatter stays under 20°: the three at
  `Γ = 1.6` and `n55_G25_X250_s11` (`16.4°`).
  - At `Γ = 1.6` the ball amplifies so little that the landing scatter stays at `14–19°` even when the
    floor load is spread.
  - The 20° mark therefore works at `Γ ≥ 2` only. A mark on the takeoff jitter is the more general one (§2).
- **Note 47's `X0/(Γ − 1)` survives at `ω ≠ 2`, and the Floquet ansatz of note 51 does not.**
  - At `Γ = 1.6` the bed stays sharp up to `X = 0.30`, passes through "between" at `0.33–0.34` and spreads
    from `0.46`. Note 47 puts `X*` at `0.41`, the Floquet ansatz at `0.21`.
  - Measured in units of `X*_47`, the switch sits between about 0.8 and 1.5 at every `Γ`:
    `0.72 → 1.12` at `Γ = 1.6`, `1.18 → 1.38` at `Γ = 2.0`, `1.06 → 1.51` at `Γ = 2.5`, `1.11 → 1.34` at
    `Γ = 3.0` (highest sharp → lowest spread).
  - Note 51's `Γ = 1.5` counterexample to `1/(Γ − 1)` (`X = 0.377` spread) was run at `ω = 2`, where the
    flight gap is below 0.5 d. These runs do not repeat it once the flight is visible.
  - These runs do not settle whether the gap size in grain diameters shifts `X*`. That would take a direct
    `ω` pair at fixed `X` and `Γ`.

## 2. What sets the takeoff jitter (descriptive, looked at after scoring)

M3's single variable `φ_w ∝ X` fails. On the 42 fresh runs I tried four variables for `SD(φ_T)`, each with a
straight-line fit of `log SD(φ_T)`:

| variable | Spearman with `SD(φ_T)` | residual vs `Γ` | rms residual |
|---|---|---|---|
| `X` (`∝ φ_w`) | 0.34 | +0.75 | 0.57 |
| **`X (Γ − 1)`** | **0.90** | +0.26 | **0.31** |
| `X √(Γ² − 1)` | 0.79 | +0.75 | 0.38 |
| `X Γ` | 0.71 | +0.84 | 0.44 |

The takeoff jitter collapses on `X(Γ − 1)`, which is exactly note 47's crossover variable. In these runs the
flight gap in grain diameters falls as `Γ` rises (`1.86 → 1.00 d`), so part of the `Γ − 1` could be a gap-size
effect. Note 56 separates the two with `ω` pairs at fixed `X` and `Γ`. Spread floor load
starts once the jitter reaches about 12–14°. The two classes overlap there: the highest sharp run is at
`14.3°` and the lowest spread run at `11.7°`. This gives note 47's
empirical law a mechanism:
- the bed's takeoff jitters by an amount set by `X(Γ − 1)`;
- the exact ball turns that jitter into landing scatter;
- spread landing is the floor load averaged over scattered landings.

Two things are not explained yet:
- why `Γ − 1` rather than `√(Γ² − 1)`, the plate velocity at takeoff;
- why the jitter's source is not memory of the last landing. Note 54 found the memory slope flat (`s_m ≈ 0`),
  so the jitter is new each cycle.

Both need a test with predictions written first.

## 3. Consequences

- **Piece #5 has moved from an empirical threshold to a mechanism with one empirical curve.**
  - The threshold's form `X*_47 ∝ 1/(Γ − 1)` held up at `ω ≠ 2` on 42 fresh runs.
  - Its mechanism (takeoff jitter, amplified by the exact ball) passed M1 and M2.
  - The jitter curve `SD(φ_T) = F(X(Γ − 1))` is measured, not derived, and M3 failed as written.
- Progress: about 82%.
  - Piece #5 is still partial, but its `X*` half now has a mechanism up to one measured curve.
  - The give-back factor `f` is untouched.
  - The anchor stays 4 pieces explained out of 5, plus part of the fifth.
- FINDINGS should say that the Floquet ansatz is falsified at `Γ = 1.6` with visible flights, and that note
  51's `Γ = 1.5` falsification of `1/(Γ − 1)` was at sub-grain flight height.
- Next:
  1. Derive `F` and its `Γ − 1` from the column's decompression at takeoff, then test it blind, including a
     direct `ω` pair at fixed `X` and `Γ`.
  2. Rebuild `f` as the give-back averaged over the landing-phase distribution: a Gaussian of width
     `1.2 |s_b^ball| F` around the ball's landing phase.
