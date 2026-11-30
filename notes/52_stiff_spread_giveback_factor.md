# 52 — Blind stiff-`kn` test of the spread-landing give-back factor (`f = 0, 1/2, 0.75, 1`)

> **Correction (note 59):** the high-flight give-back collapse (`E_high = 0.04–0.08`) below is a bookkeeping artifact of cutting each cycle at plate phase 0. Booked per flight, high flights give back `0.44–1.27×` as much as low flights. The other results stand.

In note 51 (Part B), lowering grain stiffness to `kn = 8e4–1.5e5` confounded the spread-landing give-back factor `f`: it amplified per-cycle flight lag `lag_c` by `×1.37–1.46`, so `f = 0` beat `f = 1/2` on those three pairs (`×1.25` vs `×1.60`) by cancelling missing lag, while doing worst across the 139-run corpus (`×1.47–1.50`). Note 51 also switched from the pre-registered cycle-averaged `E_L` to per-cycle `E_agg` without stating so upfront.

This note runs a clean, pre-registered blind test keeping **both** sharp and spread partners in the stiff regime (`kn ≥ 4.5e5`), with all metrics (`E_agg` primary, `E_L` also shown, tracked drift vs `L_ode(1 − f E_n50)`, and bias-free pair-calibrated drift) and pass/fail criteria fixed before a single run started.

Pre-registered predictions: `results/note52_predictions.json` (commit `ea8b8d3`, 2026-11-29 17:50:04; runs started 17:50:44).
Blind runs: `runs/spread52` (3 2D pairs × 2 seeds = 12 runs) and `runs/spread52_3d` (3 3D pairs × 1 seed = 6 runs), all with `pstrobe_every = 1`.
Code: `analysis/spread_factor_stiff.py` → `results/spread_factor_stiff.json`.

---

## Strict pre-registered verdict: `0 of 5` criteria pass for `f = 1/2`, yet `f = 0` is decisively falsified

1. **Lag confounding eliminated (`6/6` pairs):** `lag_c(spread) / lag_c(sharp)` stays in `[1.01, 1.17]` across all 6 pairs (`1.01–1.04` in 2D, `1.04–1.17` in 3D), removing note 51's `×1.37–1.46` soft-`kn` lag boost. However, `C1` fails on regime control (`4/6` instead of `6/6`) because two 2D stiff controls at `Γ = 3.5` and `3.8` (`Γ > Γ_pd = 3.3`) already entered Period-2 (`rise = 8.0, 9.0`; `r_rise = −0.78, −0.83`) even at `kn = 2.5e6`.
2. **`f = 0` is ruled out in the stiff regime (clear finding, though not a pre-registered pass/fail criterion):** once soft-`kn` lag amplification is removed, `f = 0.00` is the **worst** model on every metric (including under leave-one-pair-out checks):
   - Model tracked-drift RMS across all 6 spread runs: **`f = 0.75` (`×1.099`)** beats `f = 0.50` (`×1.175`), `f = 1.00` (`×1.258`), and **`f = 0.00` (`×1.483`)**.
   - Bias-free pair-calibrated drift RMS across all 6 pairs: **`f = 0.75` (`×1.195`)** beats `f = 0.50` (`×1.208`), `f = 1.00` (`×1.426`), and **`f = 0.00` (`×1.516`)**.
   - Per-cycle give-back `E_agg` on the 6 stiff spread runs stays `0.29–0.46` (never near zero), even while cycle-averaged `E_L` still collapses to `0.02–0.18` from phase-jitter smearing.
3. **Why `f = 1/2` failed `P1`, `P2`, `P3`, `P4` overall, and why `0.50` vs `0.75` stays unresolved inside seed scatter:**
   - **Seed scatter and 3D sample size:** in 2D, identical settings differ by up to `×1.37` between seeds (`s2_G38_w25_H35_spread`: `0.257` vs `0.352`; `s2_G35_w30_H32_spread`: `0.180` vs `0.141`), and in 3D there is only 1 seed per setting. The gap between `f = 0.50` and `f = 0.75` sits well inside this run-to-run noise.
   - **In 3D, the winner depends on the metric:** on the 3 clean 3D pairs (truly sharp stiff partners, `rise = 3–4`, `E_high/E_low = 0.65–0.78`), `f = 0.50` wins clearly on bias-free pair-calibrated drift (`×1.041` vs `×1.222` for `0.75`; implied `f_drift = 0.53, 0.41, 0.56`, mean `0.500`), **whereas on the full model `L_ode(1 − f E_n50)` in 3D, `f = 0.75` wins (`×1.113` vs `×1.175`)** because `L_ode` runs ~11–14% above measured `lag_c`. Meanwhile per-cycle `f_agg` averages `0.71` (`0.62, 0.69, 0.83`).
   - **On the 3 2D pairs** (`Γ = 3.2, 3.5, 3.8`), even the stiff `kn = 2.5e6` partners were already alternating high/low flights (`r_rise = −0.75` to `−0.83`, `E_high/E_low = 0.16–0.37`), so lowering `kn` to `5e5` caused a much smaller drop (`f_agg = 0.81, 1.02, 1.21`; `f_drift = 0.74, 0.87, 1.19`), making `f = 0.75` win overall (`×1.099` model RMS, `×1.195` pair RMS) and failing `P1`, `P2`, `P3`, and the sharp half of `P4` (`spread_ok = 6/6`, `sharp_ok = 3/6`).
4. **Status of Piece #5:** **still partial** (overall progress remains **4 of 5 pieces confirmed, 1 partial**). What is established is that `f = 0` is ruled out at stiff `kn` and high-flight give-back collapses to `0.04–0.08` on all 6 stiff spread runs (`6/6`). Between `0.50` and `0.75`, the data cannot separate them above seed scatter, so the coherent model retains law v8's fitted `f = 0.75` (which also stays slightly ahead across all 139 corpus runs, `×1.37` vs `×1.39`).

---

## 1. Pair-by-pair blind results (`runs/spread52`, `runs/spread52_3d`)

Both per-cycle `E_agg` (pre-registered primary metric) and cycle-averaged `E_L` are reported side by side. Within every pair, `(H, Γ, ω, μw, μ)` are identical (`μ = μw = 0.5, e = ew = 0.8`, 80 cycles, `avg_from = 40`, `pstrobe_every = 1`):

| pair (`dim, Γ, ω, H`) | run (`kn`, `X`, `rise`) | `drift` | `lag_c` | `E_L` | `E_agg` (prim.) | `E_hi/E_lo` | `r_rise` | `lag_c` ratio | `f_agg` | `f_drift` | `d_mod` (`0 / .5 / .75 / 1`) | `d_pair` (`0 / .5 / .75 / 1`) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `s2_G35_w30_H32` (2D, 3.5, 3.0, 32.0) | sharp (`2.5e6`, 0.060, 8.0) | 0.122 | 0.272 | 0.505 | 0.553 | 0.34 | −0.78 | — | — | — | 0.145 | — |
| `s2_G35_w30_H32` | spread (`5e5`, 0.137, 15.0) | **0.160** | 0.280 | 0.183 | **0.449** | **0.07** | −0.79 | 1.03 | 0.81 | +0.74 | 0.238 / 0.192 / **0.168** / 0.145 | 0.273 / 0.197 / **0.159** / 0.122 |
| `s2_G38_w25_H35` (2D, 3.8, 2.5, 35.6) | sharp (`2.5e6`, 0.056, 9.0) | 0.289 | 0.398 | 0.196 | 0.285 | 0.16 | −0.83 | — | — | — | 0.249 | — |
| `s2_G38_w25_H35` | spread (`5e5`, 0.127, 15.0) | **0.304** | 0.415 | 0.070 | **0.289** | **0.08** | −0.67 | 1.04 | 1.02 | +0.87 | 0.373 / **0.311** / 0.280 / 0.249 | 0.404 / 0.347 / **0.318** / 0.289 |
| `s2_G32_w32_H36` (2D, 3.2, 3.2, 35.7) | sharp (`2.5e6`, 0.072, 5.5) | 0.143 | 0.230 | 0.332 | 0.379 | 0.37 | −0.75 | — | — | — | 0.124 | — |
| `s2_G32_w32_H36` | spread (`5e5`, 0.162, 15.0) | **0.127** | 0.231 | 0.141 | **0.458** | **0.04** | −0.85 | 1.01 | 1.21 | +1.19 | 0.191 / 0.157 / 0.140 / **0.124** | 0.231 / 0.187 / 0.165 / **0.143** |
| `s3_G34_w32_H24` (3D, 3.4, 3.2, 24.3) | sharp (`1.8e6`, 0.057, 3.0) | 0.057 | 0.161 | 0.642 | 0.648 | **0.78** | −0.59 | — | — | — | 0.089 | — |
| `s3_G34_w32_H24` | spread (`4.5e5`, 0.118, 17.0) | **0.106** | 0.166 | 0.019 | **0.403** | **0.03** | −0.74 | 1.04 | 0.62 | **+0.53** | 0.183 / 0.136 / **0.112** / 0.089 | 0.161 / **0.109** / 0.083 / 0.057 |
| `s3_G36_w30_H24` (3D, 3.6, 3.0, 24.5) | sharp (`1.8e6`, 0.054, 3.0) | 0.111 | 0.198 | 0.424 | 0.435 | **0.65** | −0.75 | — | — | — | 0.109 | — |
| `s3_G36_w30_H24` | spread (`4.5e5`, 0.111, 18.0) | **0.162** | 0.223 | 0.021 | **0.302** | **0.04** | −0.84 | 1.13 | 0.69 | **+0.41** | 0.219 / **0.164** / 0.137 / 0.109 | 0.197 / **0.154** / 0.133 / 0.111 |
| `s3_G32_w34_H25` (3D, 3.2, 3.4, 25.3) | sharp (`1.8e6`, 0.063, 4.0) | 0.069 | 0.136 | 0.485 | 0.495 | **0.74** | −0.59 | — | — | — | 0.074 | — |
| `s3_G32_w34_H25` | spread (`4.5e5`, 0.130, 17.0) | **0.098** | 0.158 | 0.042 | **0.409** | **0.04** | −0.80 | 1.17 | 0.83 | **+0.56** | 0.151 / 0.112 / **0.093** / 0.074 | 0.136 / **0.103** / 0.086 / 0.069 |

---

## 2. Head-to-head RMS comparison across `f = 0.00, 0.50, 0.75, 1.00`

| metric | `f = 0.00` | `f = 0.50` | `f = 0.75` | `f = 1.00` | winner |
|---|---|---|---|---|---|
| Model drift RMS `L_ode(1 − f E_n50)` — **all 6** | ×1.483 | ×1.175 | **×1.099** | ×1.258 | **`f = 0.75`** |
| Model drift RMS — 2D (3) | ×1.416 | ×1.175 | **×1.083** | ×1.138 | **`f = 0.75`** |
| Model drift RMS — 3D (3) | ×1.544 | ×1.175 | **×1.113** | ×1.346 | **`f = 0.75`** |
| Pair-calibrated drift RMS — **all 6** | ×1.516 | ×1.208 | **×1.195** | ×1.426 | **`f = 0.75`** |
| Pair-calibrated drift RMS — 2D (3, `Γ ≥ 3.2`) | ×1.631 | ×1.302 | **×1.166** | ×1.192 | **`f = 0.75`** |
| Pair-calibrated drift RMS — **3D (3, clean sharp→spread)** | ×1.386 | **×1.041** | ×1.222 | ×1.600 | **`f = 0.50`** |

---

## 3. Why `f_agg` stayed near `0.71` in 3D even while `E_high ≈ 0.04`

A clear physical reason shows up in the low-flight column (`E_low`):
- On the 3 clean 3D spread runs, high flights lose 90–95% of their give-back (`E_high = 0.04–0.06`), **but** the alternating low flights have smaller flight lag `L_low`, so by note 50's cage term their give-back `E_low` rises sharply (`1.23–1.55`, where low-flight recovery also recaptures part of the previous high flight's lag).
- Consequently, aggregate per-cycle `E_agg` does **not** vanish (`0.30–0.41`, ratio `f_agg = 0.62–0.83`), and the net effective factor on tracked drift lands in **`[0.50, 0.75]`** (`f = 0.50` on bias-free 3D pair jumps, `f = 0.75` on raw model drift across all 6 runs and across all 139 corpus runs).

### Pre-registered criteria tally
- `C1` (no lag confounding + all 6 sharp/spread regimes): **FAIL** (`lag_c` in `[0.85, 1.20]` on `6/6`, but `regime_ok = 4/6` because 2D `Γ = 3.5, 3.8` stiff runs already had `rise = 8–9`).
- `P1` (`f_agg ∈ [0.25, 0.80]` in ≥ 5/6 and `mean ∈ [0.35, 0.65]`): **FAIL** (`2/6`, `mean = 0.863`; `2D = 1.012`, `3D = 0.714`).
- `P2` (`f = 0.50` lowest model drift RMS): **FAIL** (`f = 0.75` wins at `×1.099` vs `×1.175` for `0.50`; `f = 0.00` worst at `×1.483`).
- `P3` (`f = 0.50` lowest pair-calibrated drift RMS): **FAIL** (`f = 0.75` wins overall at `×1.195` vs `×1.208` for `0.50`, though `f = 0.50` wins 3D cleanly at `×1.041`; `f = 0.00` worst at `×1.516`).
- `P4` (high-flight collapse on ≥ 5/6 spread and ≥ 5/6 sharp): **FAIL** (`spread_ok = 6/6`, `sharp_ok = 3/6` because 2D `Γ ≥ 3.2` stiff beds were already Period-2).

## 4. What this settles (and leaves open)

- **Settled:** `f = 0` is falsified in the stiff regime (`kn ≥ 4.5e5`). The apparent `f = 0` advantage in note 51 Part B came from soft-`kn` (`8e4–1.5e5`) flight-lag amplification (`×1.37–1.46`), which vanishes at `kn ≥ 4.5e5`. High-flight give-back collapse (`E_high = 0.04–0.08`) is reproduced in `6/6` stiff spread runs.
- **Still open (Piece #5 remains partial):** keeping `f = 0.75` remains the best single constant inside the full coherent Notes 46–50 model (`×1.099` on note 52's 6 blind spread runs, `×1.36–1.37` on all 139 corpus runs), while `f = 0.50` matches clean 3D sharp-to-spread pair jumps (`×1.041`) and large-drift spread runs (`×1.18`). Neither `0.50` nor `0.75` is yet derived in closed form across both 2D and 3D, and a clean 2D stiff pair test would need `Γ ≤ 3.0` (`Γ < Γ_pd = 3.3`) so stiff controls remain strictly Period-1.
