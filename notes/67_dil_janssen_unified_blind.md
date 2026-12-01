# 67 — Blind 2D/3D test of the unified Janssen spread-dilation law `dil_J4(W, μw, v, H, D)` (`0/5` strict)

Notes 64–65 established that spread bed dilation `dil = h_spread/h_sharp − 1` (which drives `f = exp(−20.44 dil)`)
depends strongly on container width `W` and wall friction `μw`, and validated `dil_W = c_D v² max(0, W − 10)/H`
at `μw = 0.50` (`W3` PASS, `RMS = 0.0058`). Two gaps remained:
1. No 3D runs had yet varied `μw` (all 30 existing 3D pairs were at `μw = 0.50`).
2. `dil_W` ignored `μw` and grew linearly at large `W` instead of saturating at a free-rebound ceiling.

Fitting all 103 valid pairs from notes 51–65 (`73` in 2D, `30` in 3D) yielded a 3-parameter unified Janssen form:
`dil_J4 = A_free · (v² / H) / (1 + (L_D · μw / W)²)`,
with one shared ceiling `A_free = 0.2174` across 2D and 3D (roughly `0.7 × e²/2` at `e = 0.8`) and one Janssen
clamping length per dimension (`L_2D = 62.0 d`, `L_3D = 36.5 d`; ratio `1.70`, consistent with lateral stress
redirection into the `x` side walls when 3D is periodic in `y`). Across the 103 in-sample pairs it reached
`dil RMS = 0.00775` (matching note 65's `0.00776` while including `μw` and saturating at large `W/μw`).

Code and data:
- Pre-registered predictions and frozen scoring script, committed at `d76e724` before any run started:
  `results/note67_predictions.json`, `analysis/dil_janssen_unified_blind.py`.
- Runs (36 fresh runs = 9 settings × 2 seeds `81, 82` × sharp/spread; `Γ = 2.6`, `μ = 0.5`, `e = ew = 0.8`,
  sharp `X/X*_47 = 0.45`, spread `1.50`):
  - `runs/n67` (16 runs, 2D, `cycles = 280`, `avg_from = 40`): `W = 20, H = 24, v = 3.0` (`μw = 0.15, 1.00`) and
    `W = 36, H = 24, v = 2.6` (`μw = 0.15, 1.00`).
  - `runs/n67_3d` (20 runs, 3D, `Ly = 5` periodic, `cycles = 160`, `avg_from = 40`): `W = 16, H = 18, v = 3.0`
    (`μw = 0.15, 0.50, 1.00`) and `W = 12, H = 18, v = 2.8` (`μw = 0.15, 0.50`).
- Output: `results/dil_janssen_unified_blind.json`.

## 1. Strict pre-registered scores (`0/5` pass)

| criterion | mark set beforehand | pre-registered result |
|---|---|---|
| U1: 3D `W = 16` causal `μw` clamping (`0.15 → 0.50 → 1.00`) | monotonic `dil` (`Δ ≥ 0.030`) and monotonic `f` | **fail (`mw15` null)**: `mw50` (`dil = 0.0482, f = 0.432`) vs `mw10` (`dil = 0.0232, f = 0.836`); `mw15` excluded because sharp control had `rise_clean = 19` |
| U2: 3D narrow-box unclamping (`W = 12`, `0.50 → 0.15`) | `Δdil ≥ 0.025`, ratio `≥ 1.8×`, `f` ratio `≥ 1.4×` | **fail (`mw15` null)**: `mw50` gave `dil = 0.0171, f = 0.897`; `mw15` excluded by `rise_clean = 18–19` |
| U3: 2D `W = 20` & `W = 36` `μw` clamping + iso-`W/μw` collapse | `Δdil ≥ 0.025`, `f` ratio `≥ 1.5×` at both widths, `dh/v²(W36, mw10) ≤ 0.10` | **fail on `W = 36, mw15`**: `W = 20` met its marks (`dil: 0.0693 vs 0.0198`, `f: 0.310 vs 0.677`) and `W36 mw10` met `dh/v² = 0.0941 ≤ 0.10`, but `W36 mw15` gave `dil = 0.0348` and `f = 0.709 > 0.403` |
| U4: `dil_J4` beats `dil_65` & `dil_v` on all valid pairs | `RMS ≤ 0.015`, `< dil_65, dil_v`, `ρ ≥ 0.80` | **fail on `ρ`**: `RMS = 0.0121 ≤ 0.015` beats `dil_65` (`0.0209`) and `dil_v` (`0.0205`), but `ρ = 0.749` (below `0.80` on the 14 valid pairs) |
| U5: `f_J4` log-RMS `≤ log(1.50)` + shared 2D/3D ceiling `≤ 1.40×` | both | **fail**: `ceil_3d` null (`mw15` excluded) and `f_J4` log-RMS `0.455` (`×1.576`, worse than `f_65` `0.441` and `f_v` `0.422` on the 14 strict valid pairs) |

**All 9 settings (2-seed means; `*` = excluded from strict valid set by `rise_clean = 18–19` on sharp control):**

| setting | `W/μw` | `dil` (raw) | `dil_J4` | `dil_65` | `f_obs` | `f_J4` | `f_dil` | `L_r` | `G_r` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3D W16 mw1.00` | `16` | `+0.0232` | `0.0173` | `0.0430` | `0.836` | `0.703` | `0.623` | `1.51` | `1.26` |
| `3D W16 mw0.50` | `32` | `+0.0482` | `0.0470` | `0.0432` | `0.432` | `0.384` | `0.374` | `1.65` | `0.71` |
| `3D W16 mw0.15`* | `107` | `+0.0579` | `0.0929` | `0.0416` | `0.345`* | `0.150` | `0.310` | `1.54` | `0.53` |
| `3D W12 mw0.50` | `24` | `+0.0171` | `0.0282` | `0.0124` | `0.897` | `0.562` | `0.708` | `1.40` | `1.26` |
| `3D W12 mw0.15`* | `80` | `+0.0565` | `0.0754` | `0.0122` | `0.552`* | `0.214` | `0.316` | `1.36` | `0.75` |
| `2D W20 mw1.00` | `20` | `+0.0198` | `0.0077` | `0.0224` | `0.677` | `0.856` | `0.667` | `1.41` | `0.95` |
| `2D W20 mw0.15` | `133` | `+0.0693` | `0.0672` | `0.0225` | `0.310` | `0.253` | `0.243` | `1.93` | `0.60` |
| `2D W36 mw1.00` | `36` | `+0.0268` | `0.0155` | `0.0444` | `0.403` | `0.727` | `0.580` | `1.44` | `0.58` |
| `2D W36 mw0.15` | `240` | `+0.0348` | `0.0584` | `0.0447` | `0.709` | `0.304` | `0.491` | `0.48` | `0.34` |

## 2. Post-hoc diagnosis of the failures (descriptive, not blind tests)

1. **Why `3D mw = 0.15` scored `null` in `U1` and `U2`:** inspecting `.phase` shows that `n67_3d_W16_mw15_sharp`
   and `n67_3d_W12_mw15_sharp` retain a 2-bin impact spike (`bins 44–45`: `10.5, 11.8 Mg`), sitting on a flat
   `1.0–1.3 Mg` pre-landing pedestal (`bins 27–43`) from low-friction grains grazing the floor during flight, so
   `rise_clean`'s `0.5 Mg` cutoff walked across the pedestal (`rise = 18–19`). Those sharp controls also pre-dilated
   slightly (`H = 18.8 d` vs `18.15 d` at `mw = 0.50`). Looking at the raw numbers descriptively, 3D dilation still
   decreases monotonically with `μw` at `W = 16` (`+0.0579 → +0.0482 → +0.0232` raw, or `+0.0997 → +0.0482 → +0.0232`
   if referenced post hoc to the `mw = 0.50` packed height `18.15 d`) while `f_obs` rises (`0.345 → 0.432 → 0.836`),
   and at `W = 12` raw `dil` rises from `0.0171` to `0.0565` when `μw` drops from `0.50` to `0.15`. Because changing
   the height reference is post hoc, this is a diagnosis rather than a blind pass.
2. **Wide shallow low-friction tray (`2D W = 36, μw = 0.15`, `W/H = 1.5`):** net convection nearly vanished in the
   sharp control (`L_cy = 0.614, G_cy = 0.608, D_cy = +0.005, E_sh = 0.992`). Softening `kn` cut `L_cy` in half
   (`L_r = 0.48`, vs `1.36–1.93` on every other pair) while absolute give-back still fell (`G_r = 0.34 < 0.58` at
   `mw = 1.00`), inverting `f_obs = G_r/L_r = 0.709`, and dilation saturated lower (`dh/v² = 0.122`) than in tall
   `W = 20–28` columns (`dh/v² ≈ 0.18`).
3. **Measured-dilation `f` and `dil_J4` on the 14 strict valid pairs:** on the 14 strict valid pairs, `f = exp(−20.44 dil)`
   replicates again (`log RMS = 0.268` = `×1.31`, `ρ = −0.754`; excluding the zero-drift `W36 mw15` pair post hoc gives
   `×1.281`, `ρ = −0.846`, and `f_J4` gives `×1.417` vs `×1.515` for `f_65`). On `dil` itself, `dil_J4` (`0.0121`)
   beat `dil_65` (`0.0209`) and `dil_v` (`0.0205`) on the 14 strict valid pairs, while failing `U4`'s `ρ ≥ 0.80` bar
   (`0.749`) and `U5`.

## 3. Consequences

- **Strict status:** `dil_J4` failed its pre-registered blind test (`0/5`). While the raw 2D (`W = 20`) and 3D
  (`W = 16`, `W = 12`) runs show wall-friction clamping qualitatively and `dil_J4` lowers strict `dil` RMS vs
  `dil_65` (`0.0121` vs `0.0209`), predicting `dil` and `f` from settings alone is **not yet blind-validated** and
  requires a clean out-of-sample test in the convective column regime (`H ≥ W`, `μw ≥ 0.25`) without pre-dilated
  sharp controls or zero-drift trays.
- **Two regime limits identified:** wide shallow low-friction trays (`W/H ≥ 1.5, μw = 0.15`) lose single-roll
  convection, and 3D beds at `μw = 0.15` leave a `~1 Mg` floor-grazing pedestal that trips `rise_clean`'s `0.5 Mg`
  cutoff.
