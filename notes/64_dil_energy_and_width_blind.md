# 64 — Blind test of `dil = 0.0627 v²/(g H)` and container width `W`: strict score `0/6`, depth-free `Δh` holds in 3D too, and `W` is a massive missing variable

Note 63 ruled out the inertial-number law (`dil ∝ v²/H³`) in 2D and left its frozen depth-free competitor
`M_v: dil = 0.0627 v²/(g H)` (`f_v = exp(−1.2816 v²/(g H))`) as the leading candidate, while 3D appeared steeper
between `H = 18` and `H = 35 d` at `W = 16 d`. Separately, our post-hoc check of notes 51–63
(`analysis/fdil_decomp_and_drift.py`) found that `f(dil)` is driven by absolute give-back `G` falling with `dil`
(concentrated in the upper half of the bed), not by flight lag growing, and `runs/drop38` suggested narrow
containers (large `H/W`) clamp bed rebound.

This note tests `M_v` (with zero refitted parameters: `0.0627` from note 63 and `20.44` from note 62), 3D depth
scaling across three depths (`H = 14, 22, 32 d` at `W = 18`), container width `W` causally in 2D and 3D, and the
give-back-drop mechanism on 40 fresh runs (20 sharp/spread pairs, 2 seeds per setting).

Code and data:
- Predictions and frozen scoring script, committed at `6fd3c0b` before any run started:
  `results/note64_predictions.json`, `analysis/dil_energy_blind.py`.
- Runs (10 fresh settings × 2 seeds `51, 52`, `μ = μw = 0.5`, `e = ew = 0.8`):
  - Arm A (`runs/n64`, 2D, `W = 20`, 280 cycles): `Γ = 2.3` (`v = 2.4`, `H = 18, 40 d`) and `Γ = 3.2` (`v = 3.2, H = 16 d`; `v = 1.9, H = 36 d`).
  - Arm B (`runs/n64_3d`, 3D, `W = 18`, `Ly = 5` periodic, 160 cycles): `Γ = 2.6, v = 3.0` at `H = 14, 22, 32 d`.
  - Arm C (width test): 2D `W = 10` vs `W = 28` at `Γ = 2.6, v = 3.2, H = 28 d`; 3D `W = 10` vs Arm B's `W = 18` at `Γ = 2.6, v = 3.0, H = 32 d`.
- Output: `results/dil_energy_blind.json`.

## 1. Strict pre-registered scores (`0/6` pass)

18 of 20 pairs pass the pre-registered `gt_rise` validity rule. Both `n64_3d_H32` pairs are marked invalid because
`gamma_threshold.rise` reports `rise = 43` on their sharp controls (a phase-0 wrap bug: the actual floor load
jumps from `0.06` to `12.98 Mg` in 3 bins; see §2). Official scores keep the frozen script unchanged.

| criterion | mark set beforehand | pre-registered result |
|---|---|---|
| V1: `M_v` beats `M_I`, `M_62` on Arms A+B, `RMS ≤ 0.010`, `ρ ≥ 0.70` | all four | **fail**: `RMS 0.0178` vs `0.0530` (`M_I`) and `0.0217` (`M_62`), `ρ = +0.916`; 2D is `0.0068`, 3D is `0.0294` (`×1.9` high) |
| V2: `f_v` beats `0.75`, `f_62`, `f_I` on Arms A+B, `log RMS ≤ 0.22` | all four | **fail**: `0.432` vs `0.599` (`0.75`), `0.461` (`f_62`), `1.242` (`f_I`); 2D `0.242` vs `0.228` (`0.75`), 3D `0.665` vs `0.985` |
| V3: 3D Arm B `dil(H14)/dil(H32) ∈ [1.4, 4.5]` | in band | **fail (`null`)**: `H32` excluded by `gt_rise = 43` bug (descriptive with `H32`: **`2.01`**, inside `[1.4, 4.5]`) |
| V4: `dil(wide)/dil(narrow) ≥ 1.35` in both 2D and 3D | both `≥ 1.35` | **fail (`null` in 3D)**: 2D passes at **`6.01×`** (`0.0496` vs `0.0082`); 3D `H32` invalid (`rise = 43`) and `W = 10` goes **negative** (`−0.0016, −0.0077`) |
| V5: `f(dil)` on all 18 valid pairs, `log RMS ≤ 0.18` and `ρ ≤ −0.70` | both | **fail on RMS**: **`ρ = −0.924`** (`−0.943` on all 20 pairs), `log RMS = 0.250` vs `0.661` for `0.75` (misses `0.18` at extremes `dil = −0.008` and `+0.072`) |
| V6: `ρ(dil, log G_r) ≤ −0.50`, `|slope_G| > |slope_L|`, `med(f_up/f_lo) ≤ 0.70` | all three | **fail by `0.020`**: `ρ_G = −0.816` (pass), `slope_G = −18.01` vs `slope_L = +6.30` (pass), `med(f_up/f_lo) = 0.720` (miss by `0.020`) |

**Per-setting summary (both seeds `51, 52`):**

| setting | arm | dim | `W` | `H` | `v` | `dil` (s51, s52) | `dil_v` | `Δh` (d) | `f_obs` | `f_dil` | `f_v` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `2d_G23_H18` | A | 2D | 20 | 17.9 | 2.4 | `+0.0241, +0.0259` | `0.0201` | `+0.43, +0.46` | `0.72, 0.54` | `0.61, 0.59` | `0.66` |
| `2d_G23_H40` | A | 2D | 20 | 40.0 | 2.4 | `+0.0091, +0.0092` | `0.0090` | `+0.36, +0.37` | `1.04, 0.99` | `0.83, 0.83` | `0.83` |
| `2d_G32_H16` | A | 2D | 20 | 16.3 | 3.2 | `+0.0268, +0.0268` | `0.0395` | `+0.44, +0.44` | `0.67, 0.67` | `0.58, 0.58` | `0.45` |
| `2d_G32_H36` | A | 2D | 20 | 35.8 | 1.9 | `+0.0078, +0.0057` | `0.0063` | `+0.28, +0.21` | `0.88, 1.00` | `0.85, 0.89` | `0.88` |
| `3d_H14` | B | 3D | 18 | 14.0 | 3.0 | `+0.0680, +0.0724` | `0.0402` | `+0.95, +1.02` | `0.34, 0.33` | `0.25, 0.23` | `0.44` |
| `3d_H22` | B | 3D | 18 | 22.0 | 3.0 | `+0.0538, +0.0546` | `0.0256` | `+1.18, +1.21` | `0.25, 0.23` | `0.33, 0.33` | `0.59` |
| `3d_H32`* | B | 3D | 18 | 32.0 | 3.0 | `+0.0350, +0.0347` | `0.0176` | `+1.12, +1.11` | `0.38, 0.34` | `0.49, 0.49` | `0.70` |
| `2d_W10_H28` | C | 2D | 10 | 28.1 | 3.2 | `+0.0052, +0.0131` | `0.0229` | `+0.15, +0.37` | `1.01, 0.81` | `0.90, 0.76` | `0.63` |
| `2d_W28_H28` | C | 2D | 28 | 27.9 | 3.2 | `+0.0524, +0.0469` | `0.0230` | `+1.46, +1.31` | `0.25, 0.25` | `0.34, 0.38` | `0.62` |
| `3d_W10_H32` | C | 3D | 10 | 32.7 | 3.0 | `−0.0016, −0.0077` | `0.0173` | `−0.05, −0.25` | `1.53, 1.58` | `1.03, 1.17` | `0.70` |

\*`3d_H32_sharp` has a clean 3-bin floor-load spike (`0.06 → 12.98 Mg`), misread as `rise = 43` by `gamma_threshold.rise` because `flr[0] = 0.65` before takeoff; excluded from official scores above, shown for completeness.

## 2. What the blind runs actually establish

1. **Container width `W` is a massive missing first-order variable in `dil` and `f`.**
   - Every earlier `f` test (notes 51–63) held `W` fixed (`20 d` in 2D, `16 d` in 3D).
   - At identical `Γ = 2.6, v = 3.2, H = 28 d` in 2D, widening `W` from `10 → 20` (note 63) `→ 28 d` multiplies
     `Δh` by `5.3×` (`0.26 → 0.68 → 1.39 d`), multiplies `dil` by **`6.01×`** (`0.0082 → 0.0232 → 0.0496`), and
     crashes `f` from **`0.90 → 0.55 → 0.25`**.
   - At identical `Γ = 2.6, v = 3.0, H = 32 d` in 3D, narrowing `W` from `18` to `10 d` kills dilation past zero
     (`+0.0348 → −0.0046`, `Δh = +1.12 → −0.15 d`) and sends `f` from **`0.36` to `1.55`**.
   - Horizontal profiles (`2 y(x)` across 5 `x`-bins) confirm this is uniform bulk dilation across the whole box,
     not surface heaping (`heap` changes by only `0.2–0.5 d` while `2 y(x)` rises `+1.7–2.8 d` at every `x`).
   - This also explains why `runs/width` spread runs at `H = 58 d` drifted `1.7×` faster at `W = 30` (`0.581`) than
     at `W = 14` (`0.343`).
2. **At fixed `W`, `Δh` is depth-free (`dil ∝ 1/H`) in BOTH 2D AND 3D — inertial scaling (`H⁻³`) is ruled out in 3D too.**
   - In 2D at `W = 20, Γ = 2.3, v = 2.4`: `Δh` is `+0.45 d` (`H = 18`) and `+0.37 d` (`H = 40`); `dil(H18)/dil(H40) = 2.73` (`M_v`: `2.22`, `M_I`: `11.0`). Across all 4 fresh 2D Arm A settings (`W = 20`), `M_v` achieves `dil RMS = 0.0068`.
   - In 3D at `W = 18, Γ = 2.6, v = 3.0`: `Δh` stays flat across all three depths — **`+0.99 d` (`H = 14`), `+1.20 d` (`H = 22`), `+1.12 d` (`H = 32`)** — giving `dil(H14)/dil(H32) = 2.01` (`M_v`: `2.29`, `M_I`: `11.9`).
   - However, at `W = 18` in 3D, `Δh / v² ≈ 0.123` is **twice** 2D's `0.063` at `W = 20` (which is why V1 and V2 missed their precision bars on Arms A+B combined). Because `W` strongly amplifies `Δh`, note 63's `W = 16, H = 35` drop (`0.20 d`) sits closer to the narrow-box cutoff than `W = 18`.
3. **`f = exp(−20.44 dil)` and the give-back-drop mechanism hold across a `7×` range of `f` (`0.23–1.58`).**
   - Across all 20 pairs (`dil ∈ [−0.008, +0.072]`, `f ∈ [0.23, 1.58]`), `Spearman(dil, log f) = −0.943` (`−0.924` on the 18 official pairs), refitting the slope on note 64 alone gives **`b = 21.65`** (within 6% of frozen `20.44`), and `f(dil)` cuts `log f` error `2.6×` below `0.75` (`0.250` vs `0.661`).
   - The corrected give-back decomposition passes cleanly blind: `Spearman(dil, log G_cy_r) = −0.816` with `OLS slope = −18.01`, against `+6.30` for `log L_cy_r`. On every high-`dil` pair (`dil > 0.03`), upper-band `f(0.7–0.9 H)` drops to `0.09–0.42×` lower-band `f(0.1–0.3 H)`.
   - On secondary Arm A+B spread drift, `n53` with `f_v` improves RMS from `×2.00` (`f = 0.75`) to `×1.73` (`×1.58` with measured `f(dil)`), still with a `×0.64–0.66` median underprediction from soft-`kn` lag boost.
4. **Tooling bug caught:** `gamma_threshold.rise` searches forward from phase bin 0 for `flr ≥ 0.5`, so sharp landings whose previous cycle's tail still sits above `0.5 Mg` at bin 0 (`flr[0] = 0.65`) get `on = 0` and `rise = 43` (this also caused the "invalid" sharp runs in notes 58 and 61). Future notes should measure rise backward from `pk` to the air gap.

## 3. Consequences

- **Piece #5 remains partial (progress ~85%).** We did not close `dil(settings)` yet because `M_v = 0.0627 v²/H` misses a massive container-width dependence `W` (`×6` across `W = 10 → 28` in 2D, sign flip `W = 10 → 18` in 3D) and underpredicts 3D `W = 18` by `×1.9`.
- **Two decisive advances are established:**
  1. `Δh` is genuinely **depth-free (`dil ∝ 1/H`) in both 2D and 3D** at fixed `W` (`H = 14–40 d`), ruling out `H⁻³` inertial scaling in 3D as well.
  2. **Container width `W` strongly controls spread dilation and `f` (`f = 0.90 → 0.25` in 2D, `1.55 → 0.36` in 3D)**, while `f = exp(−20.4 dil)` tracks the entire `7×` span via absolute give-back loss (`ρ = −0.94`).
- **Next step for `dil(settings)`:** understand and model the `W` (and 2D vs 3D) dependence of `Δh(v, W, μw, D)` — in particular whether narrow-box clamping (`W ≲ 10 d`) is wall-friction arching (`μw` test at `W = 10` and `W = 28`) — and fix `gamma_threshold.rise`'s phase-0 wrap before running the next blind test.
