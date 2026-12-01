# 62 — The spread give-back factor follows the spread bed's dilation: `f = exp(−20.4 dil)` passes blind

Notes 58–61 kept `f = 0.75`, the share of give-back a spread landing keeps relative to a sharp one, as an
empirical constant. No mechanism tested predicted why it ranges from `0.45` to `1.0` between settings.

After note 61 was scored, a post-hoc pass over every candidate variable on its 34 pairs turned up one strong
link: the spread bed's dilation over its sharp partner, `dil = h_spread/h_sharp − 1` (`ρ = −0.72` with `log f`).
The other candidates (contact overlap, `A`, `Γ`, dim, `E_sharp`, `w2`) were all `|ρ| ≤ 0.2`.
`h` is twice the mean grain height at each flight window's on-plate midpoint, averaged over the run.

This note froze two laws and tested them on fresh runs:
- `f = exp(−20.44 dil)`, one parameter fitted on the 34 pairs (RMS `0.219` in log against `0.348` for 0.75);
- `dil = 0.1296 − 0.1764 ln A − 0.2408 ln Γ + 0.1907 ln(gap/d)`, the best 1–3-variable model by
  leave-one-setting-out CV (CV RMS `0.0075` against SD `0.0101`).

Grain friction, wall friction and restitution had never been varied in any `f` measurement, so the test also
changed them.

Code and data:
- Predictions, committed at `2a2ce75` before any run started: `results/note62_predictions.json`.
  The in-sample fit is `results/f_dilation_fit.json`.
- 44 fresh runs:
  - Arm A: 6 settings never used before, seeds 31 and 32.
    - `runs/n62`, 2D: `Γ = 2.2, 2.6, 3.0, 3.6`, 240 recorded cycles.
    - `runs/n62_3d`, 3D: `Γ = 2.6, 3.4`, 120 recorded cycles.
  - Arm B, `runs/n62m`: material changes at note 61's 2D `Γ = 2.8` and `Γ = 3.3` settings, seed 31, 240 recorded
    cycles. Variants: base, `e = 0.5`, `e = 0.95`, `μ = 0.2`, `μw = 0.2`. Both runs of a pair share the variant.
- Script: `analysis/f_dilation.py score` → `results/f_dilation_blind.json`, using note 59's per-flight booking.

## 1. Scores (19 valid pairs out of 22)

| prediction | result |
|---|---|
| D1: `f(dil)`, with `dil` measured in the runs, beats `0.75` | **pass**: RMS `0.105` in log (`×1.11`) vs `0.413` (`×1.51`) |
| D2: `f` falls with `dil`, `ρ ≤ −0.40` | **pass**: `ρ = −0.89` |
| D3: the settings-only law `exp(−20.44 dil(settings))` beats `0.75` on arm A | **pass**: `0.223` vs `0.381` |
| D4: `dil` predicted from the settings (RMS `≤ 0.0085` and `ρ ≥ 0.5`) | **fail**: RMS `0.0098`, `ρ = 0.69` |
| D5: material changes move `f` the way they move `dil`, `ρ ≤ −0.40` | **pass**: `ρ = −0.80`, but only `n = 5` |
| D6: `dil(e = 0.95) > dil(e = 0.5)` at both settings | **fail, opposite direction** |

Notes on D6:
- Measured `dil` at `e = 0.95` against `e = 0.5`: `0.014` vs `0.036` at `Γ = 2.8`, and `0.004` vs `0.013` at
  `Γ = 3.3`.
- The scoring script only looked at valid pairs and so reported `n = 0`. Both `e = 0.95` "spread" runs landed
  sharp (rise 5 and 7). The registered comparison fails either way.

Invalid pairs:
- `μw = 0.2` at `Γ = 2.8`: the sharp partner landed spread (rise 16).
- `e = 0.95` at both settings: the spread run landed sharp.

**Residuals.**
- `log(f_dil/f_obs)` has mean `−0.03` and SD `0.10` over the 19 pairs. The largest are `+0.21` (2D `Γ = 3.6`,
  s32), `+0.18` (arm B `Γ = 3.3` base) and `−0.15` (`Γ = 3.3`, `μw = 0.2`).
- Refitting the slope on the blind pairs alone gives `21.4`, against the frozen `20.44`.
- The best constant for this set is `0.61`, and its RMS is `0.355`, so `f(dil)` is more than 3× tighter than any
  constant.

**Seed differences are dilation differences.**

| setting | seed 31 | seed 32 |
|---|---|---|
| 2D `Γ = 3.6` | `dil 0.005`, `f 0.96` (law `0.90`) | `dil 0.015`, `f 0.60` (law `0.74`) |
| 2D `Γ = 2.2` | `dil 0.012`, `f 0.72` | `dil 0.022`, `f 0.54` |

## 2. Is `dil` a bookkeeping artifact? (post hoc, descriptive)

One worry: the window starts at the on-plate midpoint. If a looser bed were still compacting there, part of its
give-back would land in the next window and inflate the measured lag.

Three heights were measured per window: at the midpoint (`h0`), just before takeoff (`hto`), and at the lowest
point while the bed sits on the plate (`hmin`).
- On the blind pairs, `dil` from `hto` equals `dil` from `h0` on average (`0.023` both), with `ρ = −0.92` against
  `log f`. The bed does not settle between the cut and takeoff, so this is not an unfinished compaction at the cut.
- `dil` from `hmin` is about half as large (`0.011`), because the soft bed squeezes more at impact. It still
  predicts `f` (`ρ = −0.85` blind, `−0.74` in-sample).

So the spread bed stays `0.5–6%` taller than its sharp partner (blind pairs) through the whole on-plate phase. In
absolute terms that is about `0.15–1.6 d`.

## 3. What this means

- **`f` is not a constant. It is set by how loose the spread bed sits on the plate:** `f ≈ exp(−20 dil)`.
  - It holds within about 10% (log RMS `0.10`) on 19 blind pairs, across 2D and 3D, `Γ = 2.2–3.6`, and
    `μ = 0.2`, `e = 0.5`.
  - It explains the seed-to-seed scatter that notes 59–61 could not.
  - It also explains why about `0.75` kept winning: the note 58–61 pairs have mean `dil = 0.017`, where the law
    gives `0.71`. This blind set has mean `dil = 0.023`, so its best constant is `0.61`.
- **Mechanism (corrected by `analysis/fdil_decomp_and_drift.py` → `results/fdil_decomp_and_drift.json`).**
  - An earlier reading of the averages (`G_spread/G_sharp ≈ ×1.01`, `L_spread/L_sharp ≈ ×1.36` on the in-sample
    sets) attributed `f` to extra flight lag at fixed absolute give-back. Decomposing `log(L_sp/L_sh)` and
    `log(G_sp/G_sh)` against `dil` across all three sets shows the opposite:
    - lowering `kn` into the spread regime adds a baseline `×1.35–1.37` per-cycle lag boost that varies weakly
      with `dil` (OLS slope `+7.7` in-sample, `+6.3` in note 62, `+3.4` in note 63 where `ρ = +0.30` per cycle
      and `+0.13` per flight);
    - **what actually tracks `dil` with the `≈ −20` slope is the absolute give-back `G_sp/G_sh`** (OLS slope
      `−20.3` in-sample, `−14.6` in note 62 with `ρ = −0.74`, `−23.2` in note 63 with `ρ = −0.77` per cycle and
      `−24.2`, `ρ = −0.86` per flight).
  - At typical `dil ≈ 0.015`, the `+35%` baseline lag boost and the `exp(−20 dil)` give-back drop cancel in the
    pair-averaged `G_sp/G_sh ≈ 1.0`, which hid the drop in the earlier reading.
  - **Drift check (descriptive, `analysis/fdil_decomp_and_drift.py`).** Replacing `f = 0.75` by `f(dil)` inside
    note 53's coherent model improves blind spread drift RMS from `×1.57 → ×1.43` on note 62 (18 positive-drift
    pairs) and `×1.52 → ×1.40` on note 63 (16 pairs), while keeping a `×0.77` median underprediction because
    soft `kn` (`1.6e4–3e5`) still adds the `×1.35` lag boost not captured by `n53` (with measured spread lag,
    `f(dil)` gives `med ×0.99–1.02`, `rms ×1.09–1.10`). On the 139-run corpus (stiffer `kn`), `f_v = exp(−20.44 · 0.0627 v²/H)`
    improves the coherent model from `×1.346 → ×1.328` overall and from `×1.353 → ×1.298` on the 39 spread runs
    (mainly fixing high-`ω`, small-amplitude spread runs where `dil` is tiny and `f ≈ 0.90–0.98`).
- **What sets `dil` is only partly known.**
  - The settings law beats the constant (D3), and its ranking holds (`ρ = 0.69`). But it misses the precision
    bar (D4), mainly 3D `Γ = 2.6`: measured `0.049–0.055`, predicted `0.030`.
  - More elastic grains (`e = 0.95`) did not loosen the soft bed. They made it land sharp, with `dil ≈ 0`, and
    so moved `X*` up. Dilation goes with the spread landing itself.
  - Lower grain friction (`μ = 0.2`) at `Γ = 2.8` raised `dil` (`0.034 → 0.058`), and `f` fell as the law says
    (`0.46 → 0.28`, law `0.31`).
- **Wall friction may act on `f` outside `dil`.** At `Γ = 3.3`, `μw = 0.2` left `dil` unchanged (`+0.001`) but
  raised `f` by `×1.37` (`0.68 → 0.93`). That is one pair, and the base pair itself sits `×1.2` off the law, so it
  is a lead, not a result.

## 4. Consequences

- **Piece #5, give-back half:** law v8's spread factor `0.75` becomes `f = exp(−20.4 dil)`. With `dil` measured,
  it passes blind (D1, D2). With `dil` from the settings, it still beats the constant blind (D3), but the
  `dil(settings)` law is not yet precise (D4 fails).
- Piece #5 still needs:
  - a physical `dil(settings)`, perhaps tied to the crossover itself, since the bed dilates exactly when it
    lands spread;
  - the wall-friction check from §3, on more seeds;
  - a derivation of the slope `20` from note 50's cage/Janssen law.
- **Progress: about 85%.** Four pieces of law v8 are explained out of 5, and piece #5's give-back half now has a
  law that passes blind. Its `X*` half and `dil(settings)` remain partial.
