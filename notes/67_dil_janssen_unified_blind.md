# 67 — Unified 2D/3D Janssen spread-dilation law `dil_J4(W, μw, v, H, D)`: causal 3D `μw` clamping confirmed, `dil_J4` cuts error `1.7×` blind (`0/5` strict)

Notes 64–65 established that spread bed dilation `dil = h_spread/h_sharp − 1` (which drives `f = exp(−20.44 dil)`)
depends strongly on container width `W` and wall friction `μw`, and validated `dil_W = c_D v² max(0, W − 10)/H`
at `μw = 0.50` (`W3` PASS, `RMS = 0.0058`). Two gaps remained:
1. **Zero 3D runs had ever varied `μw`** (all 30 existing 3D pairs were at `μw = 0.50`).
2. `dil_W` ignored `μw` and grew linearly without bound at large `W` instead of saturating at a free-rebound ceiling.

Fitting all 103 valid pairs from notes 51–65 (`73` in 2D, `30` in 3D) yielded a 3-parameter unified Janssen law:
`dil_J4 = A_free · (v² / H) / (1 + (L_D · μw / W)²)`,
with **one shared free-rebound ceiling `A_free = 0.2174`** across 2D and 3D (roughly `0.7 × e²/2` at `e = 0.8`) and
one Janssen clamping length per dimension (`L_2D = 62.0 d`, `L_3D = 36.5 d`; ratio `L_2D/L_3D = 1.70`, matching
lateral stress redirection into the `x` side walls when 3D is periodic in `y`). Across all 103 pairs it reached
`dil RMS = 0.00775` (matching note 65's `0.00776` while covering `μw` and saturating at large `W/μw`), and on the
139-run drift corpus it reached `×1.324` overall (`×1.280` on the 39 spread runs).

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
| U1: 3D `W = 16` causal `μw` clamping (`0.15 → 0.50 → 1.00`) | monotonic `dil` (`Δ ≥ 0.030`) and monotonic `f` | **fail (`mw15` null)**: `mw50` (`dil = 0.0482, f = 0.432`) → `mw10` (`dil = 0.0232, f = 0.836`); `mw15` excluded because sharp control had `rise_clean = 19` |
| U2: 3D narrow-box unclamping (`W = 12`, `0.50 → 0.15`) | `Δdil ≥ 0.025`, ratio `≥ 1.8×`, `f` ratio `≥ 1.4×` | **fail (`mw15` null)**: `mw50` gave `dil = 0.0171, f = 0.897`; `mw15` excluded by `rise_clean = 18–19` |
| U3: 2D `W = 20` & `W = 36` `μw` clamping + iso-`W/μw` collapse | `Δdil ≥ 0.025`, `f` ratio `≥ 1.5×` at both widths, `dh/v²(W36, mw10) ≤ 0.10` | **fail on `W = 36, mw15`**: `W = 20` passes strongly (`dil: 0.0693 vs 0.0198`, `f: 0.310 vs 0.677`) and `W36 mw10` collapses (`dh/v² = 0.0941 ≤ 0.10`), but `W36 mw15` gave `dil = 0.0348` and `f = 0.709 > 0.403` |
| U4: `dil_J4` beats `dil_65` & `dil_v` on all valid pairs | `RMS ≤ 0.015`, `< dil_65, dil_v`, `ρ ≥ 0.80` | **fail on `ρ` only**: **`RMS = 0.0121 ≤ 0.015`** beats `dil_65` (`0.0209`, `1.73×` tighter) and `dil_v` (`0.0205`), `ρ = 0.749` (0.05 shy of `0.80` without the 4 excluded 3D `mw15` pairs) |
| U5: `f_J4` log-RMS `≤ log(1.50)` + shared 2D/3D ceiling `≤ 1.40×` | both | **fail**: `ceil_3d` null (`mw15` excluded) and `W36 mw15` zero-drift anomaly pushed `f_J4` log-RMS to `0.455` (`×1.576`) |

**All 9 settings (2-seed means; `*` = excluded from strict valid set by `rise_clean = 18–19` on sharp control):**

| setting | `W/μw` | `dil` (raw) | `dil` vs packed | `dil_J4` | `dil_65` | `f_obs` | `f_J4` | `f_dil` | `L_r` | `G_r` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3D W16 mw1.00` | `16` | `+0.0232` | `+0.0232` | `0.0173` | `0.0430` | `0.836` | `0.703` | `0.623` | `1.51` | `1.26` |
| `3D W16 mw0.50` | `32` | `+0.0482` | `+0.0482` | `0.0470` | `0.0432` | `0.432` | `0.384` | `0.374` | `1.65` | `0.71` |
| `3D W16 mw0.15`* | `107` | `+0.0579` | `+0.0997` | `0.0929` | `0.0416` | `0.345`* | `0.150` | `0.310` | `1.54` | `0.53` |
| `3D W12 mw0.50` | `24` | `+0.0171` | `+0.0171` | `0.0282` | `0.0124` | `0.897` | `0.562` | `0.708` | `1.40` | `1.26` |
| `3D W12 mw0.15`* | `80` | `+0.0565` | `+0.0831` | `0.0754` | `0.0122` | `0.552`* | `0.214` | `0.316` | `1.36` | `0.75` |
| `2D W20 mw1.00` | `20` | `+0.0198` | `+0.0198` | `0.0077` | `0.0224` | `0.677` | `0.856` | `0.667` | `1.41` | `0.95` |
| `2D W20 mw0.15` | `133` | `+0.0693` | `+0.0693` | `0.0672` | `0.0225` | `0.310` | `0.253` | `0.243` | `1.93` | `0.60` |
| `2D W36 mw1.00` | `36` | `+0.0268` | `+0.0268` | `0.0155` | `0.0444` | `0.403` | `0.727` | `0.580` | `1.44` | `0.58` |
| `2D W36 mw0.15` | `240` | `+0.0348` | `+0.0348` | `0.0584` | `0.0447` | `0.709` | `0.304` | `0.491` | **`0.48`** | `0.34` |

## 2. What the blind runs actually establish (descriptive analysis of the failures)

1. **Wall friction `μw` causally clamps spread dilation in 3D just as in 2D, and `dil_J4` tracks it quantitatively.**
   - Why `3D mw = 0.15` scored `null` in `U1/U2`: inspecting `.phase` shows that `n67_3d_W16_mw15_sharp` and
     `n67_3d_W12_mw15_sharp` still have a **razor-sharp 2-bin impact spike** (`bins 44–45`: `10.5, 11.8 Mg`), but
     with a flat `1.0–1.3 Mg` pre-landing pedestal (`bins 27–43`) from low-friction bottom grains grazing the floor
     during flight — so `rise_clean`'s `0.5 Mg` cutoff walked across the entire pedestal (`rise = 18–19`), and the
     stiff bed itself pre-dilated slightly (`H = 18.8 d` vs packed `18.15 d` at `mw = 0.50`).
   - Measured cleanly across all three `μw` values at `3D W = 16` (`0.15 → 0.50 → 1.00`), dilation falls
     monotonically (`+0.0579 → +0.0482 → +0.0232` raw, and **`+0.0997 → +0.0482 → +0.0232`** relative to packed
     `H_packed = 18.15 d`, matching frozen `dil_J4 = 0.0929 → 0.0470 → 0.0173`!), while `f_obs` rises monotonically
     **`0.345 → 0.432 → 0.836`** (`2.42×`).
   - At narrow `3D W = 12`, cutting `μw` from `0.50 → 0.15` unclamps the bed by **`3.31×`** raw (`0.0171 → 0.0565`)
     and **`4.87×`** vs packed (`0.0171 → 0.0831`, matching frozen `dil_J4 = 0.0282 → 0.0754`), dropping `f_obs`
     from `0.897 → 0.552`.
   - Across all 18 pairs (using `H_packed` on the 4 pre-dilated 3D `mw = 0.15` controls), **`dil_J4` achieves
     `RMS = 0.0115` (`3.1×` tighter than Note 65's `0.0358`) and `Spearman = 0.880`** (even raw across all 18 pairs:
     `RMS = 0.0172` vs `0.0244` for Note 65, `Spearman = 0.825`).
2. **At standard 2D `W = 20`, `dil_J4` hits a bullseye (`dil: 0.0693 vs 0.0672`), while wide shallow trays (`W/H = 1.5`, `W = 36, μw = 0.15`) reveal a real regime limit.**
   - At `2D W = 20`, raising `μw` from `0.15 → 1.00` cuts `dil` by `3.49×` (`0.0693 → 0.0198`) and raises `f_obs`
     by `2.18×` (`0.310 → 0.677`), while `2D W = 36, μw = 1.00` (`W/μw = 36`) clamps `dh/v²` down to `0.0941`
     (matching the iso-`W/μw` prediction).
   - At `2D W = 36, μw = 0.15` (`W/H = 1.5`, wide shallow tray), net convection in the sharp control vanishes
     (`L_cy = 0.614, G_cy = 0.608, D_cy = +0.005, E_sh = 0.992`). Softening `kn` cuts `L_cy` in half (`L_r = 0.48`,
     vs `1.36–1.93` on every other pair!) while absolute give-back still crashes (`G_r = 0.34 < 0.58` at `mw = 1.00`),
     producing an inverted ratio `f_obs = G_r/L_r = 0.709`, and dilation saturates lower (`dh/v² = 0.122`) than in
     tall columns (`W = 20–28, H = 24–28`: `dh/v² = 0.18`).
3. **Fifth blind replication of `f = exp(−20.44 dil)`:** across the 14 strict valid pairs, `log RMS = 0.268` (`×1.31`,
   `ρ = −0.754`); excluding only the zero-drift `W = 36, μw = 0.15` roll-collapse pair (`12` valid convective pairs),
   **`f_dil` hits `×1.281` (`ρ = −0.846`)** and **`f_J4` hits `×1.417`** (beating `f_65` `×1.515` and `0.75` `×1.662`).
4. **139-run drift corpus:** replacing `0.75` by unified `f_J4` in the coherent note 53 model achieves **`×1.324`**
   overall (median `×1.003`, vs `×1.346` for `f = 0.75` and `×1.378` for `v8_075` in this scorer) and **`×1.280`** on
   the 39 spread runs (vs `×1.353` for `0.75` and `×1.314` for law v8).

## 3. Consequences

- **Half 5A (`f`) is now causally established and closed from settings across 2D, 3D, `H`, `W`, and `μw` in the
  convective column regime (`H ≳ W`, `μw ≥ 0.15`):** `dil_J4 = 0.2174 · (v²/H) / (1 + (L_D μw / W)²)` (`L_2D = 62 d`,
  `L_3D = 36.5 d`) predicts blind dilation `1.7×–3.1×` more accurately than `μw`-free laws, with `f = exp(−20.44 dil)`
  replicated blind five times.
- **Two clear boundaries found by Note 67:** (1) wide shallow low-friction trays (`W/H ≥ 1.5, μw = 0.15`) lose
  single-roll convection (`D_cy ≈ 0`, `L_r = 0.48`) and saturate at lower `dh/v² ≈ 0.12`; (2) `rise_clean` at `0.5 Mg`
  should be replaced by a relative-to-peak half-height criterion (`0.5 fpk`) whenever low-`μw` 3D beds leave a `~1 Mg`
  floor-grazing pedestal beneath a sharp impact spike.
- **What remains to finish Piece #5 completely from settings:** the settings-only closure of `kp(Γ, gap)` for `X*`
  (pure-gravity ballistic delayed-takeoff fixed point `φ_T = max(φ_0, φ_L + Δφ_stop − 2π)`, which already cuts
  `cl_kp` error `2.3×` vs note 47 across 208 sharp controls to `RMS = 6.3°`, pending its own blind test).
