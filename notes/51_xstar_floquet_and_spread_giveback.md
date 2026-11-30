# 51 — Piece #5 (partial): delayed-takeoff Floquet ansatz for `X*(Γ, D)` and Period-2 high-flight give-back collapse

> **Correction (note 59):** the high-flight give-back collapse (`E_high = 0.04–0.08`) below is a bookkeeping artifact of cutting each cycle at plate phase 0. Booked per flight, high flights give back `0.44–1.27×` as much as low flights. The other results stand.

After notes 46–50, four of law v8's five pieces were backed by exact kinematics or pre-registered blind tests in 2D and 3D (`g(Γ)`, `κ(μw, μ, D)`, the depth ODE with note 06's `K_fl(Γ)`, and the overburden-weighted Janssen give-back law for `ℓ0`), while **Piece #5** (the landing crossover `X*(Γ, D)` and the `0.75` spread-landing give-back factor) remained partial.

This note tests two physical ideas for Piece #5 in a pre-registered blind suite (`runs/xstar51`, `runs/xstar51_3d`, 24 runs; predictions committed at `34bafb5` strictly before any blind run started). **Honest verdict: Piece #5 remains partial.** The blind runs confirm two clear physical facts — (1) Note 47's `1/(Γ − 1)` threshold fails at `Γ = 1.5` where `X*` flattens out, and (2) crossing `X*` triggers Period-2 flight alternation in which high flights lose 90–98% of their give-back — but **neither the threshold formula nor the spread give-back factor `f` is settled yet**.

Code: `analysis/xstar_floquet_and_p2.py` → `results/xstar_floquet_and_p2.json`.
Pre-registered predictions: `results/note51_predictions.json` (commit `34bafb5`).
Pre-registration causal probes: `runs/ko51_xstar` (10 runs).

---

## Summary of results

1. **Causal knockouts before pre-registration (`runs/ko51_xstar`):**
   - **Restitution invariance:** changing `e = ew` across `0.10, 0.80, 0.95` leaves `X*(Γ)` nearly unchanged (`Γ = 2.0`: sharp at `X = 0.182–0.183`, crossover/spread at `0.267–0.269`; `Γ = 3.0`: `e = 0.10` already spreads at `X = 0.132`). Confirmed blind in 3D (`P2`: `f3_G30_e01_sp`, `e = 0.10`, `X = 0.135`, `rise = 15.0`, though both threshold formulas predicted spread so `P2` checks restitution invariance, not model discrimination).
   - **Wall-friction invariance:** zero wall friction (`muw = 0.00`, `stiff/k0_1e6`, `stress/q_mw0`, `stiff/k0_2e5`) crosses at the same `X*(3.0) ≈ 0.12`.
   - **Period-doubling nature of `X*`:** single-cycle impact duration does not broaden; crossing `X*` is a subharmonic period-doubling bifurcation (`ac1` jumps from `+0.47/+0.89` to `−0.42/−0.48`, and `e01_G2_N1650` enters a Period-3 cycle). At `Γ = 4.0`, stiff beds (`X = 0.058, 0.072`) sit in a locked Period-2 orbit (`ac1 = −0.97, ac2 = +0.97`, two sharp separated peaks, `rise = 3, 5`) before breaking into chaotic spread landings at `X = 0.084` (`sweep/s_G4`, `rise = 11`), pinning `X*(4.0) ∈ [0.072, 0.084]` and ruling out `1/v_imp(Γ)` (`0.144`).
2. **Part A — Delayed-takeoff Floquet ansatz vs Note 47's `X_0/(Γ − 1)` (`P1` FAILS / INCONCLUSIVE):**
   - Equating the Saint-Venant round-trip wave phase `Δφ_SV = 2 H ω / c_D` (using the drop-test wave speed `c_2D/√kn = 0.629` measured in note 47 and EMT `c_2D/c_3D = √(69/40)`) to the bouncing-ball period-doubling takeoff delay `Δφ_crit(Γ)` (`|dφ_land/dφ_0| = 1`) is a physical ansatz with no new fitted parameter (beyond the borrowed `c_2D/√kn = 0.629`). Unlike Note 47's `0.247/(Γ − 1)` (`0.494` at `Γ = 1.5`), it predicts a low-`Γ` plateau below `Γ ≈ 1.8`.
   - **Strict pre-registered verdict on `P1`: FAILS (inconclusive).** The pre-registered rule required `≥ 4/5` clear head-to-head calls to declare a winner; the actual tally is **`1–1`** on the 2 clear head-to-head runs (`2/2` controls), with 3 runs landing right on the `rise = 9.0–10.0` boundary.
   - What the runs do establish: `f2_G15_hi` (`Γ = 1.5, X = 0.377`) lands clearly spread (`rise = 13.5`), **falsifying Note 47's `1/(Γ − 1)` divergence (`0.494`)**, while `f2_G15_mid` (`0.288`), `f2_G16_mid` (`0.287`), and `f3_G16_mid` (`0.224`) pin a flat low-`Γ` plateau at `X*(2D) ≈ 0.29`, `X*(3D) ≈ 0.22` (ratio `1.28` vs EMT `1.313`). Across all 450 clear repo runs, the Floquet ansatz scores **429/450 (95.3%)**, slightly worse than Note 47's **437/450 (97.1%)** (`3D`: both `85/88 = 96.6%`).
3. **Part B — Period-2 high-flight collapse (`P3` PASSES 3/3; `P4` metric caveat — spread factor `f` NOT pinned down):**
   - **`P3` PASSES (3/3):** across three controlled `kn`-only pairs at fixed `(H, Γ, ω, μw, μ)` in 2D and 3D (`gb2_G25`, `gb2_G30`, `gb3_G30`), crossing `X*` triggers strong Period-2 flight alternation (`r_rise = −0.67, −0.80, −0.66`) in which the high-flight half loses 90–98% of its give-back (`E_high = 0.04–0.07`, `E_high/E_low = 0.02–0.10` vs `0.59–0.91` on the stiff partners).
   - **Important metric disclosure on `P4`:** the pre-registered criterion `P4` defined give-back using the run-averaged Lagrangian lag `E_L = 1 − drift_L / lag_L` (written `1 − |drift|/lag_L` in `note51_predictions.json`), whereas per-cycle `E_agg = 1 − sum(drift_c)/sum(lag_c)` separates each cycle's lag before summing (avoiding note 41's phase-jitter smearing of `lag_L`). **Both measures are reported side by side below.** Both drop well below the `≤ 0.75` threshold of `P4` (`E_L` drops by `×0.03, ×0.14, ×0.00` to near zero; `E_agg` drops by `×0.49, ×0.64, ×0.32`, mean `×0.48`), and `|drift|` jumps `2.51×–3.34×`.
   - **Why `f` is NOT determined yet:** on these three very soft (`kn = 8e4–1.5e5`) pairs, `f = 0.00` (zero give-back) predicts drift better than `f = 0.50` (`×1.25` vs `×1.60`, and `×1.91` for `f = 0.75`, `×2.39` for `f = 1.00`), because softening `kn` at fixed `H` also amplifies per-cycle flight lag `lag_c` by `×1.37–1.46` (notes 43–44), so `f = 0` partly cancels missing lag. Across the 139-run corpus, the ordering reverses: `f = 0.75` gives `×1.36`, `f = 0.50` gives `×1.39`, and `f = 0.00` degrades to `×1.47` (or `×1.50` with Note 47 `X*`). Pinning down `f` (`0` vs `1/2` vs `0.75`) requires a dedicated blind test at stiffer `kn` (where `lag_c` is not amplified) with the exact give-back metric fixed beforehand.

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

## 2. Part A — Delayed-takeoff Floquet ansatz (`runs/xstar51`, `runs/xstar51_3d`)

### Ansatz (no new fitted parameter; uses measured `c_2D/√kn = 0.629`)
For an inelastic bed on a plate `z_p(φ) = A sin φ`, a rigid bed detaches at `φ_to = arcsin(1/Γ)`, where `dφ_land / dφ_0 = 0` (superstable). When takeoff is delayed to `φ_0 = φ_to + Δφ`, differentiating `sin φ_land − sin φ_0 − cos φ_0 (φ_land − φ_0) + (φ_land − φ_0)² / (2 Γ) = 0` gives:

    dφ_land / dφ_0 = − (Γ sin φ_0 − 1) · (φ_land − φ_0) / [v_imp / (g/ω)].

The period-doubling condition `|dφ_land / dφ_0| = 1` defines a critical phase delay `Δφ_crit(Γ)`:
- `Γ = 1.5`: `0.665 rad` (`38.1°`)
- `Γ = 1.6`: `0.677 rad` (`38.8°`)
- `Γ = 1.8`: `0.674 rad` (`38.6°`)
- `Γ = 2.0`: `0.656 rad` (`37.6°`)
- `Γ = 2.5`: `0.571 rad` (`32.7°`)
- `Γ = 3.0`: `0.468 rad` (`26.8°`)
- `Γ = 3.6`: `0.329 rad` (`18.8°`)
- `Γ = 4.0`: `0.225 rad` (`12.9°`)

As a **physical ansatz** (not a first-principles derivation), we equate this critical takeoff delay to the Saint-Venant round-trip wave phase `Δφ_SV = 2 H ω / c_D`, using the drop-test wave speed `c_2D / √kn = 0.629` measured from `drop39` (note 47) and the EMT ratio `c_2D / c_3D = √(69/40) = 1.3134`:

    X*_Fl(Γ, D) = (c_D / √kn) · Δφ_crit(Γ) / 2.

Because `φ_to = arcsin(1/Γ)` rises toward `π/2` as `Γ → 1⁺`, `Δφ_crit(Γ)` **saturates and turns over below `Γ ≈ 1.8`** (`X*_Fl ≈ 0.21` in 2D, `0.16` in 3D), whereas Note 47's empirical `0.247 / (Γ − 1)` diverges (`0.494` at `Γ = 1.5`, `0.412` at `Γ = 1.6`).

### Pre-registered blind test (predictions committed at `34bafb5` on 2026-11-27 18:01:50; runs started 18:02:08)

| id | dim | Γ | `e` | H | X | `X*_Fl` | `X*_N47` | rise | peak | measured | Floquet | Note 47 | role |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `f2_G15_low` | 2D | 1.5 | 0.80 | 28.6 | 0.128 | 0.209 | 0.494 | 2.5 | 7.3 | **sharp** | **sharp** | **sharp** | control |
| `f2_G15_mid` | 2D | 1.5 | 0.80 | 45.5 | 0.288 | 0.209 | 0.494 | 10.0 | 3.5 | between | spread | sharp | H2H #1 |
| `f2_G15_hi` | 2D | 1.5 | 0.80 | 59.6 | 0.377 | 0.209 | 0.494 | 13.5 | 3.2 | **spread** | **spread** | sharp | H2H #2 (Floquet) |
| `f2_G16_mid` | 2D | 1.6 | 0.80 | 45.4 | 0.287 | 0.213 | 0.412 | 9.0 | 3.8 | between | spread | sharp | H2H #3 |
| `f2_G16_hi` | 2D | 1.6 | 0.80 | 71.4 | 0.452 | 0.213 | 0.412 | 13.0 | 2.6 | **spread** | **spread** | **spread** | control |
| `f2_G18_mid` | 2D | 1.8 | 0.80 | 40.8 | 0.258 | 0.212 | 0.309 | 6.5 | 4.4 | **sharp** | spread | **sharp** | H2H #4 (Note 47) |
| `f3_G16_mid` | 3D | 1.6 | 0.80 | 28.4 | 0.224 | 0.162 | 0.313 | 9.0 | 3.9 | between | spread | sharp | H2H #5 (3D) |
| `f3_G30_e01_sp` | 3D | 3.0 | 0.10 | 20.2 | 0.135 | 0.112 | 0.094 | 15.0 | 4.4 | **spread** | **spread** | **spread** | 3D `e = 0.1` (`P2`) |

- **`P1` FAILS (inconclusive):** the pre-registered rule required `≥ 4/5` clear head-to-head calls to declare a winner. Only 2 of 5 head-to-head runs were clear (`1` for Floquet, `1` for Note 47; controls `2/2`), while 3 landed right on the `rise = 9.0–10.0` crossover.
- **`P2` PASSES (restitution invariance only):** `f3_G30_e01_sp` lands clearly spread (`rise = 15.0`), confirming restitution invariance in 3D. Both threshold formulas predicted spread, so `P2` does not separate them.
- **What Part A establishes:**
  1. **Note 47's `1/(Γ − 1)` divergence is falsified at `Γ = 1.5`:** `f2_G15_hi` (`X = 0.377`) is unmistakably spread (`rise = 13.5`) well below `0.494`, and `f2_G15_mid` (`0.288`), `f2_G16_mid` (`0.287`), and `f3_G16_mid` (`0.224`) pin a flat low-`Γ` plateau at `X*(2D) ≈ 0.29` and `X*(3D) ≈ 0.22` (2D/3D ratio `0.287/0.224 = 1.281` vs EMT `1.313`).
  2. **Neither formula is quantitatively exact:** Note 47's `1/(Γ − 1)` blows up at `Γ = 1.5`, while the Floquet ansatz sits ~27% below the measured plateau at `Γ = 1.5–1.8` (`0.21` vs `0.29`) and ~18% above DEM at `Γ = 3.0` (`0.147` vs `0.124`, where in-flight expansion adds a baseline takeoff delay).

### Full-repo landing classification (all 450 clear standard runs, `1.45 ≤ Γ ≤ 5.0`, `kn ≥ 7e4`, including `xstar51`)

| subset | n | Note 47 `X_0/(Γ−1)` | Floquet ansatz | Law v8 (`0.12/0.09`) |
|---|---|---|---|---|
| All clear runs | 450 | **437 (97.1%)** | 429 (95.3%) | 407 (90.4%) |
| 2D | 362 | **352 (97.2%)** | 344 (95.0%) | 325 (89.8%) |
| 3D | 88 | **85 (96.6%)** | **85 (96.6%)** | 82 (93.2%) |
| `Γ ≠ 3` | 162 | **156 (96.3%)** | 153 (94.4%) | 129 (79.6%) |
| Low `Γ` (`Γ ≤ 1.85`) | 20 | **18 (90.0%)** | **18 (90.0%)** | 13 (65.0%) |

---

## 3. Part B — Period-2 high-flight collapse and the spread give-back factor (`runs/xstar51`, `runs/xstar51_3d`)

### Mechanism (observed in `results/cycle_giveback.json`, tested blind)
Splitting each of the 93 runs in `results/cycle_giveback.json` at its median flight rise shows why crossing `X*` cuts give-back:
- On **sharp** runs (`n = 83`), flights are uniform (`CV(rise) = 0.18`) and both halves give back (`E_low = 0.83`, `E_high = 0.44`, ratio `0.61`).
- On **spread** runs (`n = 10`, 2D and 3D), period-doubling splits the orbit into alternating low and high flights (`CV(rise) = 0.63`, `r_rise = −0.81`). The **high-flight half carries ~75% of the rise and loses >90% of its give-back** (`E_high = 0.045` vs `E_low = 0.557`, ratio `0.08`) because high flights land late (past `360°`, into the next takeoff, note 38) without a sharp decelerating impact.

### Pre-registered blind test: 3 controlled `kn`-only pairs (`pstrobe_every = 1`, fixed `H, Γ, ω, μw, μ`)

Holding `(H, Γ, ω, μw, μ)` strictly fixed within each pair makes Note 49's `L_ode` and Note 50's sharp `E_n50` identical for stiff and soft runs.

**Metric disclosure for `P4`:** `results/note51_predictions.json` wrote `E_true = 1 − |drift|/lag_L` using the run-averaged `lag_L` (same definition as `E_L` in `lagrangian.one`). On Period-2 spread landings, cycle averaging smears opposite-sign flight lag and landing give-back across phase bins (note 41), making `E_L` collapse nearly to zero (`0.02, 0.09, 0.00`) even when low-flight cycles still give back. The per-cycle aggregate `E_agg = 1 − sum(drift_c)/sum(lag_c)` keeps each cycle's lag separate and drops by about half (`0.29, 0.42, 0.21`). **Both metrics are shown below:**

| pair (`dim, Γ, ω, H`) | run (`kn`, `X`, `rise`) | `drift` | `lag_L` | `lag_c` | **`E_L` (prereg)** | **`E_agg` (per-cycle)** | `E_low` | `E_high` | `E_hi/E_lo` | `r_rise` | `d_pred` (`f = 1 / .75 / .50 / 0`) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `gb2_G25` (2D, 2.5, 2.0, 29.4) | stiff (`1e6`, 0.058, 3.0) | 0.126 | 0.293 | 0.303 | **0.567** | **0.582** | 0.63 | 0.57 | **0.91** | −0.12 | 0.140 |
| `gb2_G25` | soft (`8e4`, 0.212, 15.0) | **0.344** | 0.320 | **0.442** | **0.018** (`×0.03`) | **0.288** (`×0.49`) | 0.80 | **0.07** | **0.10** | **−0.67** | 0.140 / 0.166 / 0.192 / **0.244** |
| `gb2_G30` (2D, 3.0, 2.5, 24.5) | stiff (`1e6`, 0.060, 4.0) | 0.095 | 0.248 | 0.271 | **0.623** | **0.655** | 0.94 | 0.55 | **0.59** | −0.36 | 0.123 |
| `gb2_G30` | soft (`1e5`, 0.197, 14.5) | **0.239** | 0.237 | **0.374** | **0.088** (`×0.14`) | **0.421** (`×0.64`) | 1.68 | **0.04** | **0.02** | **−0.80** | 0.123 / 0.153 / 0.183 / **0.243** |
| `gb3_G30` (3D, 3.0, 2.5, 20.3) | stiff (`5e5`, 0.070, 4.0) | 0.080 | 0.226 | 0.232 | **0.647** | **0.656** | 0.71 | 0.63 | **0.89** | −0.63 | 0.097 |
| `gb3_G30` | soft (`1.5e5`, 0.135, 18.0) | **0.267** | 0.250 | **0.318** | **0.000** (`×0.00`) | **0.213** (`×0.32`) | 1.51 | **0.04** | **0.02** | **−0.66** | 0.097 / 0.129 / 0.161 / **0.225** |

- **`P3` PASSES (3/3):** in every soft (spread) run, high-flight give-back collapses to `0.04–0.07` (`E_high/E_low = 0.02–0.10 ≤ 0.25`, `r_rise = −0.66` to `−0.80 ≤ −0.40`), while every stiff partner retains `E_high/E_low = 0.59–0.91 ≥ 0.40`.
- **`P4` PASSES its formal inequality under both metrics, but does NOT pin down `f`:**
  - Under the pre-registered `E_L` (`1 − drift_L / lag_L`), give-back collapses to `0.00–0.09` (`×0.03, ×0.14, ×0.00` — essentially zero, because phase-averaged `lag_L` smears out part of the lag).
  - Under per-cycle `E_agg`, give-back drops by `×0.49, ×0.64, ×0.32` (mean `×0.48`, near `1/2`).
  - On the 3 soft runs' tracked drift, `f = 0.00` gives RMS **`×1.25`**, beating `f = 0.50` (`×1.60`), `f = 0.75` (`×1.91`), and `f = 1.00` (`×2.39`). The reason `f = 0.00` wins on these 3 runs is that softening `kn` to `8e4–1.5e5` at fixed `H` also amplifies per-cycle flight lag `lag_c` by **`×1.46, ×1.38, ×1.37`** (notes 43–44), which rigid-ball `L_ode` misses; setting `f = 0` accidentally absorbs part of that missing lag. Multiplying `lag_c` amplification by `(1 − E_agg)` recovers the full `2.5×–3.3×` drift jump (`×2.49, ×2.32, ×3.14` vs measured `×2.73, ×2.51, ×3.34`).

---

## 4. Coherent full-corpus score (all 139 runs + `blind6`)

All variants use the single coherent Notes 46–50 backbone (`κ_3D` + Note 49 depth ODE with Note 06's `K_fl(Γ)` + Note 50 overburden Janssen give-back `E_n50`), changing only Piece #5 (`X*` and `f`):

| model (coherent across all subsets) | all 139 | 2D | 3D | `|drift| ≥ 0.05` (115) | `|drift| ≥ 0.15` (80) | spread `≥ 0.05` | `blind6` (9) |
|---|---|---|---|---|---|---|---|
| Law v8 (5 fitted pieces) | ×1.32 | ×1.32 | ×1.32 | ×1.22 | ×1.16 | ×1.29 (29) | ×1.25 |
| Notes 46–50 + `X*_N47` + `f = 1.00` | ×1.36 | ×1.33 | ×1.41 | ×1.26 | ×1.18 | ×1.32 (28) | ×1.21 |
| Notes 46–50 + `X*_N47` + `f = 0.75` | ×1.37 | ×1.35 | ×1.40 | ×1.23 | ×1.16 | ×1.21 (28) | ×1.17 |
| Notes 46–50 + `X*_N47` + `f = 0.50` | ×1.40 | ×1.38 | ×1.44 | ×1.23 | ×1.15 | ×1.18 (28) | ×1.15 |
| Notes 46–50 + `X*_N47` + `f = 0.00` | ×1.50 | ×1.46 | ×1.57 | ×1.26 | ×1.16 | ×1.29 (28) | ×1.15 |
| Notes 46–51 + Floquet `X*` + `f = 0.75` | ×1.36 | ×1.34 | ×1.40 | ×1.23 | ×1.16 | ×1.21 (25) | ×1.18 |
| Notes 46–51 + Floquet `X*` + `f = 0.50` | ×1.39 | ×1.37 | ×1.43 | ×1.23 | ×1.16 | ×1.18 (25) | ×1.16 |
| Notes 46–51 + Floquet `X*` + `f = 0.00` | ×1.47 | ×1.43 | ×1.53 | ×1.25 | ×1.17 | ×1.28 (25) | ×1.16 |

Notice the tension: `f = 0.00` wins on the 3 very soft `kn` pairs of Part B (`×1.25` vs `×1.60`), while across the 139-run corpus it is clearly worst (`×1.47–×1.50` overall, `×1.28–×1.29` on spread `≥ 0.05` vs `×1.18` for `f = 0.50`). Meanwhile `f = 0.50` beats `f = 0.75` on large-drift spread runs (`×1.18` vs `×1.21`) and `blind6` (`×1.16` vs `×1.18`), while nudging `all 139` from `×1.36` to `×1.39` because of 11 small-amplitude (`ω = 4–8, |drift| < 0.05`) spread runs where `L_ode` already overshoots.

---

## 5. Honest status of the 5 pieces of law v8

The score remains **4 of 5 pieces confirmed by exact kinematics or blind tests, and 1 piece (Piece #5) still partial**:
1. **Flight kinematics `g(Γ)`** (note 18): exact inelastic bouncing ball (0 fitted parameters).
2. **Friction share `κ(μw, μ, D)`** (notes 46, 49): 2D rolling wedge + 3D hemisphere average (`2 − π/2 = 0.429`); blind tests passed in 2D and 3D.
3. **Depth factor `(H/30)^0.25` + `0.89`** (notes 47, 49): wall-layer momentum ODE with note 06's `K_fl(Γ)`; blind test passed 4/4 in 2D and 3D.
4. **Give-back length `ℓ0 = 13.5`** (notes 48, 50): flight cage-breaking + overburden-weighted Janssen hold (`z_J = λ/(K_0 min(μw, μ, 0.35))`); blind test passed 4/4 on shifts and absolute amplitudes (RMSE `0.077`).
5. **Landing crossover `X*(Γ, D)` and spread factor** (notes 47, 51 — **still partial**):
   - **Confirmed:** EMT 2D/3D wave-speed ratio `√(69/40)` (`1.28` measured at `Γ = 1.6`); restitution and wall-friction invariance in 2D and 3D (`P2`); Period-2 high-flight give-back collapse (`E_high = 0.04–0.07`, `P3` 3/3); falsification of Note 47's `1/(Γ − 1)` divergence at `Γ = 1.5`.
   - **Not settled:** `P1` failed its `≥ 4/5` discriminator rule (`1–1`, 3 runs on the boundary), the Floquet ansatz (`95.3%` on 450 runs vs Note 47 `97.1%`) has a 20–30% tilt across `Γ = 1.5 → 3.0`, and the spread factor `f` is not pinned down between `0`, `1/2`, and `0.75` (next step: a dedicated blind test separating `f = 0`, `1/2`, and `0.75` at stiff `kn` where `lag_c` is not amplified, with the metric fixed before running).

**Borrowed/measured inputs in the full model (5 total, not zero-parameter from grain properties alone):**
wall layer width `λ = 2 d` (note 43), bulk speed share `0.82` (note 43), flight-stress law `K_fl(Γ)` (note 06), literature internal friction `μ_s = 0.35` (note 48/50), and drop-test wave speed `c_2D/√kn = 0.629` (note 47). Remaining open gaps: pre-takeoff slip at deep `Γ ≤ 2.2`, soft-`kn` elastic flight-lag amplification (`×1.37–1.46` at `kn = 8e4–1.5e5`), ~0.10 absolute 3D give-back residual, and ~0.11–0.20 errors at `μ ≤ 0.15`.
