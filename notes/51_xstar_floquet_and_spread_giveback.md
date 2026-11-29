# 51 — Piece #5: delayed-takeoff Floquet threshold for `X*(Γ, D)` and Period-2 high-flight collapse for the spread give-back factor

After notes 46–50, four of law v8's five pieces were backed by exact kinematics or pre-registered blind tests in 2D and 3D (`g(Γ)`, `κ(μw, μ, D)`, the depth ODE with note 06's `K_fl(Γ)`, and the overburden-weighted Janssen give-back law for `ℓ0`). One piece remained partly empirical: **Piece #5**, the sharp-to-spread landing crossover `X*(Γ, D)` (whose 2D/3D EMT ratio `√(69/40)` was derived in note 47, while the `1/4` prefactor in `(ω/ω_1)(Γ − 1) = 1/4` was fitted) and the `0.75` spread-landing give-back factor.

This note resolves the physical mechanisms behind both halves and tests them in a pre-registered blind suite (`runs/xstar51`, `runs/xstar51_3d`, 24 runs; predictions committed at `34bafb5` strictly before any blind run started).

Code: `analysis/xstar_floquet_and_p2.py` → `results/xstar_floquet_and_p2.json`.
Pre-registered predictions: `results/note51_predictions.json` (commit `34bafb5`).
Pre-registration causal probes: `runs/ko51_xstar` (10 runs).

---

## Summary of results

1. **What `X*` is (and is not) — causal knockouts (`runs/ko51_xstar`):**
   - **Not grain restitution:** changing `e = ew` across nearly an order of magnitude (`0.10`, `0.80`, `0.95`) leaves `X*(Γ)` nearly unchanged (`Γ = 2.0`: sharp at `X = 0.182–0.183`, crossover/spread at `0.267–0.269`; `Γ = 3.0`: `e = 0.10` already spreads at `X = 0.132`). Confirmed blind in 3D (`P2 PASSES`: `f3_G30_e01_sp`, `e = 0.10`, `X = 0.135`, `rise = 15.0`).
   - **Not wall friction:** zero wall friction (`muw = 0.00`, `stiff/k0_1e6`, `stress/q_mw0`, `stiff/k0_2e5`) crosses at the same `X*(3.0) ≈ 0.12`.
   - **What changes across `X*`:** single-cycle impact duration does not broaden; crossing `X*` is a **subharmonic period-doubling bifurcation** (`ac1` of stroboscopic COM height jumps from `+0.47/+0.89` to `−0.42/−0.48`, and `e01_G2_N1650` enters a clean Period-3 cycle). At `Γ = 4.0`, stiff beds (`X = 0.058, 0.072`) sit in a locked Period-2 orbit (`ac1 = −0.97, ac2 = +0.97`) with two sharp separated peaks (`rise = 3, 5`) before breaking into chaotic spread landings at `X = 0.084` (`sweep/s_G4`, `rise = 11`), pinning `X*(4.0) ∈ [0.072, 0.084]` and ruling out `1/v_imp(Γ)` (`0.144`).
2. **Part A — Zero-parameter delayed-takeoff Floquet threshold vs Note 47's `X_0/(Γ − 1)`:**
   - Setting the Saint-Venant round-trip wave phase `Δφ_SV = 2 H ω / c_D` equal to the exact bouncing-ball period-doubling takeoff delay `Δφ_crit(Γ)` (where `|dφ_land / dφ_0| = 1` at `φ_0 = arcsin(1/Γ) + Δφ`) gives `X*_Fl(Γ, D) = (c_D / √kn)·Δφ_crit(Γ)/2` with **zero fitted parameters**.
   - Unlike Note 47's `0.247 / (Γ − 1)` (which diverges as `Γ → 1⁺` to `0.494` at `Γ = 1.5`), `X*_Fl(Γ)` predicts a **low-`Γ` plateau/turnover** below `Γ ≈ 1.8`.
   - **Blind verdict (`P1`: split 1–1 on clear head-to-head runs, 2/2 controls; `P2`: PASS):** `f2_G15_hi` (`Γ = 1.5, X = 0.377`) lands clearly **spread (`rise = 13.5`)**, **falsifying Note 47's `1/(Γ − 1)` divergence (`0.494`)** and confirming the predicted low-`Γ` plateau. Three head-to-head runs (`f2_G15_mid`, `f2_G16_mid`, `f3_G16_mid`) land right on the crossover (`rise = 9.0–10.0`), pinning the true plateau at `X*(2D) ≈ 0.29` and `X*(3D) ≈ 0.22` (ratio `1.28` vs EMT `1.313`), ~25–30% above raw `X*_Fl ≈ 0.21`. Across all **450** clear standard runs in the repo, zero-fit Floquet classifies **429/450 (95.3%)** (`3D: 85/88 = 96.6%`, tying Note 47; `Γ ≤ 1.85: 18/20 = 90.0%`), vs Note 47's 437/450 (97.1%) and law v8's 407/450 (90.4%, 65.0% at `Γ ≤ 1.85`).
3. **Part B — Period-2 high-flight collapse explains the spread give-back drop (`f = 1/2`):**
   - **Blind verdict (`P3`: PASS 3/3; `P4`: PASS 3/3):** across three controlled `kn`-only pairs at fixed `(H, Γ, ω, μw, μ)` in 2D and 3D (`gb2_G25`, `gb2_G30`, `gb3_G30`), crossing `X*` triggers strong flight-height alternation (`r_rise = −0.67, −0.80, −0.66`) in which the **high-flight half loses 90–98% of its give-back** (`E_high = 0.04–0.07`, `E_high/E_low = 0.02–0.10` vs `0.59–0.91` on the stiff partners).
   - Aggregate per-cycle give-back `E_agg` drops by **`×0.49`, `×0.64`, and `×0.32`** (mean **`×0.48`**), validating the zero-parameter Period-2 factor **`f = 1/2`** (only the low-flight half lands sharply and gives back). Tracked `|drift|` jumps `2.51×–3.34×`, and `f = 0.50` cuts soft-run drift RMS (`×1.60` vs `×1.91` for `f = 0.75` and `×2.39` for `f = 1.00`).
   - **New caveat exposed by Part B:** lowering `kn` at fixed `H` also boosts per-cycle flight lag `lag_c` by **`×1.37–1.46`** (note 43–44's elastic middle-excursion amplification, absent from rigid-ball `L_ode`), which accounts for the remaining `×1.60` drift shortfall on these very soft (`kn = 8e4–1.5e5`) runs.

---

## 1. Pre-registration causal knockouts (`runs/ko51_xstar`)

Ten 2D runs (`W = 20, ω = 2.0, μ = μw = 0.5`, 80 cycles, `avg_from = 40`, seed 11) were run before pre-registration to test whether grain restitution `e` or impact-velocity scaling drives `X*`:

| run | Γ | `e = ew` | H | X | `X*_N47` | `X*_Fl` | rise | peak | regime | `sd(com)` | `ac1` | `ac2` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `e01_G2_N850` | 2.0 | 0.10 | 40.8 | 0.1825 | 0.247 | 0.206 | 5 | 5.9 | sharp | 0.124 | +0.47 | +0.59 |
| `e01_G2_N1250` | 2.0 | 0.10 | 60.1 | 0.2689 | 0.247 | 0.206 | 8 | 4.0 | between | 0.270 | −0.42 | +0.43 |
| `e01_G2_N1650` | 2.0 | 0.10 | 79.5 | 0.3554 | 0.247 | 0.206 | 15 | 2.6 | spread | 0.595 | −0.48 | −0.47 |
| `e95_G2_N450` | 2.0 | 0.95 | 21.5 | 0.0960 | 0.247 | 0.206 | 3 | 10.3 | sharp | 0.028 | +0.66 | +0.37 |
| `e95_G2_N850` | 2.0 | 0.95 | 40.6 | 0.1816 | 0.247 | 0.206 | 4 | 7.6 | sharp | 0.069 | +0.89 | +0.82 |
| `e95_G2_N1250` | 2.0 | 0.95 | 59.7 | 0.2670 | 0.247 | 0.206 | 11 | 3.8 | spread | 0.185 | −0.43 | +0.13 |
| `e01_G3_N600` | 3.0 | 0.10 | 29.6 | 0.1322 | 0.124 | 0.147 | 14 | 5.5 | spread | 0.710 | −0.40 | −0.21 |
| `e01_G3_N900` | 3.0 | 0.10 | 44.2 | 0.1979 | 0.124 | 0.147 | 16 | 3.7 | spread | 0.835 | −0.50 | +0.03 |
| `G4_k5e5_N420` | 4.0 | 0.80 | 20.5 | 0.0580 | 0.082 | 0.071 | 3 | 6.3 | sharp | 0.650 | −0.97 | +0.97 |
| `G4_k5e5_N520` | 4.0 | 0.80 | 25.5 | 0.0720 | 0.082 | 0.071 | 5 | 5.1 | sharp | 0.711 | −0.88 | +0.88 |

Three facts stand out:
1. **Restitution invariance:** at `Γ = 2.0`, both dead-cold (`e = 0.10`) and near-elastic (`e = 0.95`) beds stay Period-1 sharp at `X = 0.182` (`rise = 4–5`, `ac1 = +0.47, +0.89`) and period-double at `X = 0.268` (`ac1 = −0.42, −0.43`); at `Γ = 3.0`, `e = 0.10` is already spread at `X = 0.132`. Any bouncing-ball-`e` mechanism is ruled out.
2. **Why `Γ = 4.0` still has sharp landings:** `G4_k5e5_N420` and `N520` are already in a clean Period-2 orbit (`ac1 = −0.97, ac2 = +0.97`), with two distinct, sharp landing peaks (`315°` and `30°`), until `X` crosses `[0.072, 0.084]` (`sweep/s_G4` at `X = 0.084` breaks into chaotic spread landings, `rise = 11`).
3. **Why 1D spring-dashpot chains failed:** both Kelvin–Voigt (`sim/chain.c`, `sim/slab1d.c`) and Walton–Braun hysteretic 1D columns fail to reproduce `X*(Γ)` at `Γ ≥ 2.5` because a 1D chain without lateral scattering launches at full rigid-ball velocity and turns chaotic at `X = 0.05` (or never bifurcates when `e_wb = 0`).

---

## 2. Part A — Zero-parameter delayed-takeoff Floquet threshold (`runs/xstar51`, `runs/xstar51_3d`)

### Derivation (zero fitted parameters)
For an inelastic bed on a plate `z_p(φ) = A sin φ`, a rigid bed detaches at `φ_to = arcsin(1/Γ)`, where the return-map derivative `dφ_land / dφ_0 = 0` (superstable). When takeoff is delayed to `φ_0 = φ_to + Δφ`, differentiating the flight equation `sin φ_land − sin φ_0 − cos φ_0 (φ_land − φ_0) + (φ_land − φ_0)² / (2 Γ) = 0` gives:

    dφ_land / dφ_0 = − (Γ sin φ_0 − 1) · (φ_land − φ_0) / [v_imp / (g/ω)].

The period-doubling instability threshold `|dφ_land / dφ_0| = 1` defines a pure, parameter-free critical phase delay `Δφ_crit(Γ)`:
- `Γ = 1.5`: `0.665 rad` (`38.1°`)
- `Γ = 1.6`: `0.677 rad` (`38.8°`)
- `Γ = 1.8`: `0.674 rad` (`38.6°`)
- `Γ = 2.0`: `0.656 rad` (`37.6°`)
- `Γ = 2.5`: `0.571 rad` (`32.7°`)
- `Γ = 3.0`: `0.468 rad` (`26.8°`)
- `Γ = 3.6`: `0.329 rad` (`18.8°`)
- `Γ = 4.0`: `0.225 rad` (`12.9°`)

Equating this critical delay to the Saint-Venant elastic round-trip phase `Δφ_SV = 2 H ω / c_D` (using `c_2D / √kn = 0.629` from `drop39` and EMT `c_2D / c_3D = √(69/40) = 1.3134` from note 47) gives:

    X*_Fl(Γ, D) = (c_D / √kn) · Δφ_crit(Γ) / 2     (zero fitted parameters).

Crucially, because `φ_to = arcsin(1/Γ)` rises toward `π/2` as `Γ → 1⁺`, the available upward-launch window shrinks and `Δφ_crit(Γ)` **saturates and turns over below `Γ ≈ 1.8`** (`X*_Fl ≈ 0.21` in 2D, `0.16` in 3D), whereas Note 47's empirical `0.247 / (Γ − 1)` diverges (`0.494` at `Γ = 1.5`, `0.412` at `Γ = 1.6`).

### Pre-registered blind test (predictions committed at `34bafb5` on 2026-11-27 18:01:50; runs started 18:02:08)

| id | dim | Γ | `e` | H | X | `X*_Fl` | `X*_N47` | rise | peak | measured | Floquet | Note 47 | role |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `f2_G15_low` | 2D | 1.5 | 0.80 | 28.6 | 0.128 | 0.209 | 0.494 | 2.5 | 7.3 | **sharp** | **sharp** | **sharp** | control |
| `f2_G15_mid` | 2D | 1.5 | 0.80 | 45.5 | 0.288 | 0.209 | 0.494 | 10.0 | 3.5 | between | spread | sharp | H2H #1 |
| `f2_G15_hi` | 2D | 1.5 | 0.80 | 59.6 | 0.377 | 0.209 | 0.494 | 13.5 | 3.2 | **spread** | **spread** | sharp | H2H #2 (**Floquet**) |
| `f2_G16_mid` | 2D | 1.6 | 0.80 | 45.4 | 0.287 | 0.213 | 0.412 | 9.0 | 3.8 | between | spread | sharp | H2H #3 |
| `f2_G16_hi` | 2D | 1.6 | 0.80 | 71.4 | 0.452 | 0.213 | 0.412 | 13.0 | 2.6 | **spread** | **spread** | **spread** | control |
| `f2_G18_mid` | 2D | 1.8 | 0.80 | 40.8 | 0.258 | 0.212 | 0.309 | 6.5 | 4.4 | **sharp** | spread | **sharp** | H2H #4 (**Note 47**) |
| `f3_G16_mid` | 3D | 1.6 | 0.80 | 28.4 | 0.224 | 0.162 | 0.313 | 9.0 | 3.9 | between | spread | sharp | H2H #5 (3D) |
| `f3_G30_e01_sp` | 3D | 3.0 | 0.10 | 20.2 | 0.135 | 0.112 | 0.094 | 15.0 | 4.4 | **spread** | **spread** | **spread** | 3D `e = 0.1` (**P2 PASS**) |

- **P2 PASSES:** `f3_G30_e01_sp` lands clearly spread (`rise = 15.0`), confirming restitution invariance in 3D.
- **P1 verdict: SPLIT (`1–1` on the two clear head-to-head runs, `2/2` controls, 3 right on the crossover `rise = 9.0–10.0`).** What the data clearly establish:
  1. **Note 47's `1/(Γ − 1)` divergence is falsified at `Γ = 1.5–1.6`:** `f2_G15_hi` (`X = 0.377`) is unmistakably spread (`rise = 13.5`) well below `0.494`, and all three mid-`X` runs (`f2_G15_mid` `0.288`, `f2_G16_mid` `0.287`, `f3_G16_mid` `0.224`) sit squarely on the crossover (`rise = 9.0–10.0`), pinning a flat low-`Γ` plateau at `X*(2D) ≈ 0.29` and `X*(3D) ≈ 0.22` (2D/3D ratio `0.287/0.224 = 1.281` vs EMT `1.313`).
  2. **Raw zero-fit Floquet captures the plateau shape and order of magnitude with zero fitted constants, with a ~20–30% systematic tilt:** it sits ~27% below the measured plateau at `Γ = 1.5–1.8` (`0.21` vs `0.29`) and ~18% above DEM at `Γ = 3.0` (`0.147` vs `0.124`, where in-flight bed expansion adds a baseline takeoff delay not in the rigid-flight map).

### Full-repo landing classification (all 450 clear standard runs, `1.45 ≤ Γ ≤ 5.0`, `kn ≥ 7e4`, including `xstar51`)

| subset | n | Note 47 `X_0/(Γ−1)` | Zero-fit Floquet | Law v8 (`0.12/0.09`) |
|---|---|---|---|---|
| All clear runs | 450 | **437 (97.1%)** | **429 (95.3%)** | 407 (90.4%) |
| 2D | 362 | 352 (97.2%) | 344 (95.0%) | 325 (89.8%) |
| 3D | 88 | **85 (96.6%)** | **85 (96.6%)** | 82 (93.2%) |
| `Γ ≠ 3` | 162 | 156 (96.3%) | 153 (94.4%) | 129 (79.6%) |
| Low `Γ` (`Γ ≤ 1.85`) | 20 | **18 (90.0%)** | **18 (90.0%)** | 13 (65.0%) |

---

## 3. Part B — Period-2 alternating-flight mechanism for the spread give-back drop (`runs/xstar51`, `runs/xstar51_3d`)

### Mechanism (observed in `results/cycle_giveback.json`, tested blind)
Re-analysing the 93 runs of `results/cycle_giveback.json` by splitting each run's cycles at its median flight rise shows why crossing `X*` cuts give-back:
- On **sharp** runs (`n = 83`), flights are uniform (`CV(rise) = 0.18`) and both halves give back strongly (`E_low = 0.83`, `E_high = 0.44`, ratio `0.61`).
- On **spread** runs (`n = 10`, 2D and 3D), period-doubling splits the orbit into alternating low and high flights (`CV(rise) = 0.63`, `r_rise = −0.81`). The **high-flight half carries ~75% of the rise and loses >90% of its give-back** (`E_high = 0.045` vs `E_low = 0.557`, ratio `0.08`) because high flights land late (past `360°`, into the next takeoff, note 38) with no sharp decelerating impact.
- With only half the cycles landing sharply, the zero-parameter Period-2 expectation for the spread give-back factor is **`f = 1/2`** (replacing law v8's fitted `0.75`).

### Pre-registered blind test: 3 controlled `kn`-only pairs (`pstrobe_every = 1`, fixed `H, Γ, ω, μw, μ`)

Holding `(H, Γ, ω, μw, μ)` strictly fixed within each pair makes Note 49's `L_ode` and Note 50's sharp `E_n50` identical for stiff and soft runs, isolating the pure effect of crossing `X*`:

| pair (`dim, Γ, ω, H`) | run (`kn`, `X`, `rise`) | `drift` | `lag_c` | `E_agg` | `E_low` | `E_high` | `E_hi/E_lo` | `r_rise` | `E_agg` soft/stiff | `drift` soft/stiff | `d_pred` (`f=1 / .75 / .50`) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `gb2_G25` (2D, 2.5, 2.0, 29.4) | stiff (`1e6`, 0.058, 3.0) | 0.126 | 0.303 | 0.582 | 0.63 | 0.57 | **0.91** | −0.12 | — | — | 0.140 |
| `gb2_G25` | soft (`8e4`, 0.212, 15.0) | **0.344** | **0.442** | **0.288** | 0.80 | **0.07** | **0.10** | **−0.67** | **0.49** | **×2.73** | 0.140 / 0.166 / **0.192** |
| `gb2_G30` (2D, 3.0, 2.5, 24.5) | stiff (`1e6`, 0.060, 4.0) | 0.095 | 0.271 | 0.655 | 0.94 | 0.55 | **0.59** | −0.36 | — | — | 0.123 |
| `gb2_G30` | soft (`1e5`, 0.197, 14.5) | **0.239** | **0.374** | **0.421** | 1.68 | **0.04** | **0.02** | **−0.80** | **0.64** | **×2.51** | 0.123 / 0.153 / **0.183** |
| `gb3_G30` (3D, 3.0, 2.5, 20.3) | stiff (`5e5`, 0.070, 4.0) | 0.080 | 0.232 | 0.656 | 0.71 | 0.63 | **0.89** | −0.63 | — | — | 0.097 |
| `gb3_G30` | soft (`1.5e5`, 0.135, 18.0) | **0.267** | **0.318** | **0.213** | 1.51 | **0.04** | **0.02** | **−0.66** | **0.32** | **×3.34** | 0.097 / 0.129 / **0.161** |

- **P3 PASSES (3/3):** in every soft (spread) run, high-flight give-back collapses to `0.04–0.07` (`E_high/E_low = 0.02–0.10 ≤ 0.25`, `r_rise = −0.66` to `−0.80 ≤ −0.40`), while every stiff (sharp) partner retains `E_high/E_low = 0.59–0.91 ≥ 0.40`.
- **P4 PASSES (3/3):** `E_agg` drops by `×0.49, ×0.64, ×0.32` (mean **`×0.48`**, right on `1/2`, all `≤ 0.75`), tracked `|drift|` increases in all 3 pairs (`×2.51–×3.34`), and `f = 0.50` beats `f = 0.75` and `f = 1.00` on soft-run drift RMS (`×1.60` vs `×1.91` and `×2.39`).
- **What Part B additionally uncovered (honest limit):** even with `f = 0.50`, rigid-ball `L_ode` underpredicts the 3 soft-`kn` (`8e4–1.5e5`) runs by `×1.60`, because softening `kn` at fixed `H` also increases per-cycle flight lag `lag_c` by **`×1.46`, `×1.38`, and `×1.37`** (note 43–44's elastic middle-excursion amplification). Multiplying `lag_c` amplification by `(1 − E_agg)` accounts for the full `2.5×–3.3×` drift jump (`×2.49, ×2.32, ×3.14` vs measured `×2.73, ×2.51, ×3.34`).

---

## 4. Coherent full-corpus score (all 139 runs + `blind6`)

All variants below use the single coherent Notes 46–50 backbone (`κ_3D` + Note 49 depth ODE with Note 06's `K_fl(Γ)` + Note 50 overburden Janssen give-back `E_n50`), changing only Piece #5 (`X*` and `f`):

| model (coherent across all subsets) | all 139 | 2D | 3D | `|drift| ≥ 0.05` (115) | `|drift| ≥ 0.15` (80) | spread `≥ 0.05` | `blind6` (9) |
|---|---|---|---|---|---|---|---|
| Law v8 (5 fitted pieces) | ×1.32 | ×1.32 | ×1.32 | ×1.22 | ×1.16 | ×1.29 (29) | ×1.25 |
| Notes 46–50 + `X*_N47` + `f = 1.00` | ×1.36 | ×1.33 | ×1.41 | ×1.26 | ×1.18 | ×1.32 (28) | ×1.21 |
| Notes 46–50 + `X*_N47` + `f = 0.75` | ×1.37 | ×1.35 | ×1.40 | ×1.23 | ×1.16 | ×1.21 (28) | ×1.17 |
| Notes 46–50 + `X*_N47` + `f = 0.50` | ×1.40 | ×1.38 | ×1.44 | ×1.23 | **×1.15** | **×1.18** (28) | **×1.15** |
| Notes 46–51 + **Floquet `X*`** + `f = 0.75` | ×1.36 | ×1.34 | ×1.40 | ×1.23 | ×1.16 | ×1.21 (25) | ×1.18 |
| **Notes 46–51 + Floquet `X*` + `f = 0.50`** | **×1.39** | **×1.37** | **×1.43** | **×1.23** | **×1.16** | **×1.18** (25) | **×1.16** |

Why `f = 0.50` improves large-drift spread runs (`×1.18` vs `×1.21`) and `blind6` (`×1.16` vs `×1.18`) while nudging `all 139` from `×1.36` to `×1.39`: the 11 small-drift (`|drift| < 0.05`) spread runs in `law_v7_check` are high-frequency small-amplitude runs (`ω = 4–8`, `A = 0.05–0.19 d`) where `L_ode` already overshoots even at `f = 1.00`.

---

## 5. Honest status of the 5 pieces of law v8

With note 51, **all five pieces of law v8** now have a physical mechanism and pre-registered blind tests in 2D and 3D:
1. **Flight kinematics `g(Γ)`** (note 18): exact inelastic bouncing ball (0 fitted parameters).
2. **Friction share `κ(μw, μ, D)`** (notes 46, 49): 2D rolling wedge + 3D hemisphere average (`2 − π/2 = 0.429`); blind tests passed in 2D and 3D.
3. **Depth factor `(H/30)^0.25` + `0.89`** (notes 47, 49): wall-layer momentum ODE with note 06's `K_fl(Γ)`; blind test passed 4/4 in 2D and 3D.
4. **Give-back length `ℓ0 = 13.5`** (notes 48, 50): flight cage-breaking + overburden-weighted Janssen hold (`z_J = λ/(K_0 min(μw, μ, 0.35))`); blind test passed 4/4 on shifts and absolute amplitudes (RMSE `0.077`).
5. **Landing crossover `X*(Γ, D)` and spread factor `0.75`** (notes 47, 51):
   - EMT 2D/3D wave-speed ratio `√(69/40)` confirmed at `Γ = 1.6–3.6`; restitution and wall-friction invariance confirmed in 2D and 3D (`P2` PASS).
   - Zero-parameter delayed-takeoff Floquet criterion `2 H ω / c_D = Δφ_crit(Γ)` reproduces 95.3% of all 450 clear runs (96.6% in 3D) and correctly predicted the low-`Γ` plateau (`f2_G15_hi` spread, falsifying `1/(Γ − 1)`'s divergence), though `P1` split 1–1 because its raw threshold sits ~25–30% below the measured plateau (`0.21` vs `0.29` at `Γ = 1.5–1.8`) and ~18% above DEM at `Γ = 3.0`.
   - Period-2 high-flight give-back collapse (`E_high ≈ 0.04–0.07` → `f = 1/2`) passed both blind criteria (`P3` 3/3, `P4` 3/3; measured `E_agg` drop `×0.48`).

**Remaining open gaps (not solved):**
- The model still relies on four measured/literature inputs (`λ = 2 d`, bulk speed share `0.82`, note 06's `K_fl(Γ)`, and `μ_s = 0.35`) rather than first-principles grain-scale derivations.
- It does not yet include pre-takeoff slip (deep `Γ ≤ 2.2` beds, note 42/49) or soft-`kn` elastic flight-lag amplification (notes 43–44 and Part B above, `×1.37–1.46` at `kn = 8e4–1.5e5`).
- Raw Floquet `X*_Fl` has a ~20–30% tilt across `Γ = 1.5 → 3.0`, and absolute 3D give-back errors remain `~0.10` (`~0.11–0.20` at `μ ≤ 0.15`).
