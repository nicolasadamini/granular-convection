# 50 — Overburden-weighted Janssen give-back model: closing the depth amplitude and low-μ gaps of ℓ0

**Summary.** Note 48 replaced note 34's fitted give-back constant `ℓ0 = 13.5` with `E(z) = E_cage(z) · E_hold(z)`, where `E_hold(z) = (1 − exp(−z/z_J))/(z/z_J)` treated the wall-layer clamping stress at landing as independent of bed depth `H`. That passed 4 of 4 shift criteria on `runs/gb48`, but left two clear amplitude failures:
- on deep high-frequency beds (`gb_hiom_H43`, `H = 42.8 d`), measured `E_L = 0.233` fell well below note 48's `0.419`;
- on slippery grains (`μ < 0.25`, `runs/q36` and `runs/rw46`), measured `E_L = 0.63–1.01` rose well above note 48's `0.46–0.63`.

Causal friction-off knockouts (`runs/ko50_gb`) show that `gb_hiom_H43`'s entire drop from `0.971` to `0.219` comes from frictional wall hold at landing, and that the clamping force on the wall layer grows with the **overburden `(H − y)` above height `y`**, not just with `z`. Writing the exact overburden-to-Janssen force ratio with no new fitted parameters gives the series resistance law:

    E(z, H) = 1 / (1 + R_cage(z) + R_hold(z, H))
            = 1 / (1 + (z / H) · lag_ode / (d / 2) + z · (H − 2z/3) / (2 · z_J²)),

with `z_J = λ / (K_0 · min(μw, μ, μ_s))`, `λ = 2 d`, `μ_s = 0.35`, and constant plateau stress ratio `K_0 = K_a(arctan 0.35) = 0.5067` (`z_J = 11.35 d` on the plateau `μ, μw ≥ 0.35`, identical to note 48, but no longer letting Rankine active `K_a(μ)` rise artificially at low `μ`).

- **Pre-registered blind DEM test** (`results/note50_predictions.json`, committed at `327214e` before running 16 new simulations in `runs/gb50` and `runs/gb50_3d`): **4 of 4 criteria pass**, including opposite-sign predictions at fixed height `z = 8 d` against both note 34 and note 48:
  - In 2D (`Γ = 2.6, ω = 3.0`), `E(z = 8 d)` drops monotonically from `0.970` (`H = 12`) to `0.586` (`H = 28`) to `0.489` (`H = 48`), a `+0.481` drop (predicted `+0.340`; note 34 predicted `0.000`; note 48 predicted `−0.044`). At `H = 48`, mid-bed `E_L = 0.253` vs `0.243` predicted (note 48 `0.362`, note 34 `0.394`).
  - In 3D (`Γ = 2.4, ω = 2.5`), `E(z = 8 d)` drops `+0.282` from `0.667` (`H = 12`) to `0.385` (`H = 30`, predicted `+0.214`; note 48 `−0.038`), and note 50 beats both rivals in mid-bed RMSE (`0.096` vs `0.107` and `0.112`).
  - On slippery grains (`μ = 0.15` vs `0.50` at two brand-new depths `H = 18` and `H = 38`), `E_L` jumps `+0.286` at `H = 18` and `+0.386` at `H = 38`, cutting 4-setting RMSE from `0.192` (note 48) and `0.269` (note 34) to **`0.084`**.
  - Across all 9 blind settings, pre-registered mid-bed RMSE is **`0.0766`** (`0.0767` at measured `H`), half of note 48's `0.1505` and `×2.6` lower than note 34's `0.1980`.
- **Existing repo benchmarks (zero new parameters):** beats both note 34 (`ℓ0 = 13.5`) and note 48 on the 158 interior height bands (`0.1054` vs `0.1133` and `0.1136`) and on all 232 valid height bands (`0.1111` vs `0.1242` and `0.1293`), cuts the 15-run low-`μ` (`μ < 0.25`) RMSE from `0.318` to `0.200`, and improves `blind6` drift to `×1.17` (inside note 30's `×1.16` 2D seed scatter).

Script: [`analysis/giveback_overburden.py`](../analysis/giveback_overburden.py) → [`results/giveback_overburden.json`](../results/giveback_overburden.json).

---

## 1. Causal knockouts (`runs/ko50_gb`)

Eight targeted 2D simulations with the committed `sim/dem.c` (`runs/ko50_gb`, verified by `analysis/giveback_overburden.py`) isolated what caused note 48's misses on deep beds and low `μ`:

| knockout run | setting | H | rise | lag_L | E_L | matched reference | ref lag_L | ref E_L |
|---|---|---:|---:|---:|---:|---|---:|---:|
| `ko50_hiom_ld0` | `gb_hiom_H43`, `mu_land = muw_land = 0` | 42.1 | 36 | 0.090 | **0.971** | `gb48/gb_hiom_H43_s11` | 0.082 | **0.219** |
| `ko50_G34H50_ld0` | `d49_G34_H50`, `mu_land = muw_land = 0` | 47.6 | 5 | 0.704 | **0.477** | `depth49/d49_G34_H50_s11` | 0.631 | **0.202** |
| `ko50_mid035_ld0` | `gb_mid_mw035`, `mu_land = muw_land = 0` | 19.8 | 2 | 0.290 | **0.650** | `gb48/gb_mid_mw035_s11` | 0.446 | **0.635** |
| `ko50_mid100_ld0` | `gb_mid_mw100`, `mu_land = muw_land = 0` | 19.7 | 4 | 0.886 | **0.390** | `gb48/gb_mid_mw100_s11` | 0.873 | **0.299** |
| `ko50_mu015_all` | ref, `μ = 0.15` all cycle | 29.1 | 5 | 0.245 | **0.794** | `ko48_land/verify_ref` | 0.419 | **0.344** |
| `ko50_mu015_fl` | ref, `μ = 0.15` flight, `mu_land = 0.50` | 30.5 | 17 | 0.421 | 0.008 | `ko48_land/verify_ref` | 0.419 | 0.344 |
| `ko50_ref_nospin` | ref, `Ifac = 1e6` (frozen spin) | 31.6 | 17 | 0.120 | 0.015 | `ko48_land/verify_ref` | 0.419 | 0.344 |
| `ko50_hiom_nospin` | `gb_hiom_H43`, `Ifac = 1e6` (frozen spin) | 43.5 | 13 | 0.019 | 0.196 | `gb48/gb_hiom_H43_s11` | 0.082 | 0.219 |

Three facts come straight out of this table:
1. **Deep-bed low `E_L` is pure landing hold, growing strongly with `H`:** switching landing friction off on `gb_hiom_H43` jumps `E_L` from `0.219` to `0.971` (`E_hold = 0.226` at `H = 43 d`), whereas at `H = 29 d` (`verify_ref / verify_ld0`) `E_hold = 0.498`, at `H = 20 d` (`gb_mid_mw100`) `E_hold = 0.768`, and at `H = 10 d` (`d49_G18_H10`, tiny lag) `E_hold = 0.99`. Note 48's `javg(z, 11.35)` decayed far too slowly with `H` (`0.81 → 0.67 → 0.57 → 0.45`).
2. **Cage-breaking and frictional hold add their kept-to-given-back ratios (`1/E − 1`), rather than double-counting:** on `d49_G34_H50` (`H = 48 d`), `1/E_f − 1/E_0 = 2.85`, almost matching `gb_hiom_H43`'s `3.54`, and on `cap_k_w1_N600` (`ω = 1, H = 30 d`, large `lag = 1.30 d`) full friction (`0.251`) stays close to zero landing friction (`0.273`), which a multiplicative `E_cage · E_hold` (`0.273 × 0.56 = 0.153`) under-predicted.
3. **Low-`μ` jump is mostly landing hold + smaller lag, not a separate flight anomaly:** comparing `ko50_mu015_all` (`μ = 0.15` all cycle, `lag = 0.245, E = 0.794`) with `verify_lmu015` (`mu_land = 0.15` only, `lag = 0.432, E = 0.534`), both give `E / E_ld0(lag) ≈ 0.8–0.9`. Meanwhile, `ko50_mu015_fl` and `ko50_ref_nospin` both fell into note 37's skipped-flight / spread regime (`rise = 17`), so they do not isolate sharp-landing hold.

---

## 2. Derivation of the overburden-weighted Janssen resistance

During a sharp landing with bulk deceleration `a_imp`, the vertical normal stress at height `y` above the floor is set by the overburden above it, `σ_zz(y) = ρ a_imp (H − y)`, giving lateral wall stress `σ_xx(y) = K_0 ρ a_imp (H − y)`.

1. **Clamping force between height `z'` and height `z`:** an upward push launched at slice `z' ∈ [0, z]` must cross the clamped wall layer from `z'` to `z`. Integrating wall-layer friction `μ_eff σ_xx(y)` from `z'` to `z` gives:

       F_clamp(z', z) = ∫_{z'}^{z} μ_eff K_0 ρ a_imp (H − y) dy
                      = (λ / z_J) · ρ a_imp · (z − z') · (H − (z + z') / 2),

   where `z_J = λ / (K_0 μ_eff)` is the wall layer's Janssen screening length.
2. **Janssen transmitting capacity of the wall layer:** the maximum upward force a wall layer of thickness `λ` can transmit before jamming against the wall is set by its silo saturation stress `σ_J = ρ a_imp z_J`:

       F_Janssen = λ · ρ a_imp · z_J.

3. **Dimensionless clamping barrier `Π(z', z)`:** dividing `F_clamp` by `F_Janssen` cancels `λ`, `ρ`, and `a_imp` identically:

       Π(z', z) = F_clamp(z', z) / F_Janssen = (z − z') · (H − (z + z') / 2) / z_J².

   Averaging `Π(z', z)` over all pushing slices `z' ∈ [0, z]` below height `z` gives the mean frictional hold resistance:

       R_hold(z, H) = (1 / z) · ∫_0^z Π(z', z) dz' = z · (H − 2z/3) / (2 · z_J²).

   Combining this in series with note 48's in-flight cage-breaking resistance `R_cage(z) = (z / H) · lag_ode / (d / 2)` gives:

       E(z, H) = 1 / (1 + R_cage(z) + R_hold(z, H))
               = 1 / (1 + (z / H) · lag_ode / (d / 2) + z · (H − 2z/3) / (2 · z_J²)).

4. **Why `K_0` stays constant at low `μ`:** in note 48, using Rankine's static active ratio `K_a(μ) = (1 − sin φ)/(1 + sin φ)` made `K_a` rise from `0.51` at `μ = 0.35` to `0.82` at `μ = 0.10`, artificially cancelling part of the drop in `μ`. Direct measurements of the impact stress ratio `K_imp = (F_n W)/(H F_flr)` in `.phase` show no rise at low `μ` (`0.80` at `μ = 0.10` and `0.20` vs `0.82–0.87` at `μ = 0.50`). Keeping note 48's plateau value `K_0 = K_a(arctan 0.35) = 0.5067` gives `z_J = λ / (K_0 · min(μw, μ, 0.35))` (`11.35 d` on the plateau `μ, μw ≥ 0.35`, identical to note 48, and scaling cleanly as `1/z_J² ∝ μ²` below `0.35`).

Two immediate physical consequences distinguish this law from both note 34 and note 48:
- **At fixed height `z` and fixed `(Γ, ω, μw)`**, deepening the bed increases the overburden `(H − y)` above `z`, so `E(z)` must **drop** strongly with `H` (whereas note 34 predicts zero change and note 48 predicts a slight rise from `z/H` shrinking in `R_cage`).
- **Inside a single bed**, `dR_hold/dz ∝ (H − 4z/3)` is steepest near the floor (where overburden is largest) and flattens near the top, matching the fast initial drop seen in `E(z)/E_ld0(z)`.

---

## 3. Pre-registered blind DEM test (`runs/gb50`, `runs/gb50_3d`)

Nine new settings (7 in 2D × 2 seeds + 2 in 3D × 1 seed = 16 runs, 100 cycles, `pstrobe_every=1`, all sharp landings with `rise = 2–4` bins) and four criteria (`P1`–`P4`) were committed in `results/note50_predictions.json` (commit `327214e`) before running any simulation:

| setting | dim | Γ, ω | μ | H meas | rise | `E_L` meas | Note 50 pred | Note 48 pred | Note 34 pred | `E(z=8 d)` meas (`N50` / `N48` / `N34`) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| `gb50_w3_H12` (n=2) | 2D | 2.6, 3.0 | 0.50 | 12.0 | 3.5 | **0.860** | 0.790 | 0.711 | 0.722 | **0.970** (0.762 / 0.639 / 0.661) |
| `gb50_w3_H28` (n=2) | 2D | 2.6, 3.0 | 0.50 | 27.7 | 3.5 | **0.502** | 0.469 | 0.508 | 0.527 | **0.586** (0.564 / 0.667 / 0.661) |
| `gb50_w3_H48` (n=2) | 2D | 2.6, 3.0 | 0.50 | 47.8 | 4.0 | **0.253** | 0.243 | 0.362 | 0.394 | **0.489** (0.422 / 0.683 / 0.661) |
| `gb50_3d_w25_H12` (n=1) | 3D | 2.4, 2.5 | 0.50 | 11.8 | 2.0 | **0.706** | 0.787 | 0.696 | 0.701 | **0.667** (0.758 / 0.622 / 0.637) |
| `gb50_3d_w25_H30` (n=1) | 3D | 2.4, 2.5 | 0.50 | 29.4 | 3.0 | **0.326** | 0.435 | 0.476 | 0.484 | **0.385** (0.544 / 0.660 / 0.637) |
| `gb50_mu15_H18` (n=2) | 2D | 2.4, 2.0 | 0.15 | 17.6 | 2.5 | **0.927** | 0.808 | 0.653 | 0.556 | **1.172** (0.823 / 0.682 / 0.584) |
| `gb50_mu50_H18` (n=2) | 2D | 2.4, 2.0 | 0.50 | 17.7 | 2.5 | **0.641** | 0.630 | 0.567 | 0.556 | **0.649** (0.648 / 0.601 / 0.584) |
| `gb50_mu15_H38` (n=2) | 2D | 2.4, 2.0 | 0.15 | 37.4 | 2.5 | **0.751** | 0.640 | 0.493 | 0.372 | **0.807** (0.782 / 0.730 / 0.584) |
| `gb50_mu50_H38` (n=2) | 2D | 2.4, 2.0 | 0.50 | 37.9 | 3.0 | **0.365** | 0.323 | 0.382 | 0.372 | **0.623** (0.473 / 0.644 / 0.584) |

**Scorecard: 4 / 4 criteria passed**
- **P1 (2D fixed `z = 8 d` overburden):** `E(z = 8 d)` falls monotonically `0.970 → 0.586 → 0.489`, a drop of **`+0.481 ≥ +0.15`** (Note 50 predicted `+0.340`; Note 34 `0.000`; Note 48 `−0.044`). **Pass.**
- **P2 (3D fixed `z = 8 d` overburden):** `E(z = 8 d)` falls `0.667 → 0.385`, a drop of **`+0.282 ≥ +0.10`** (Note 50 predicted `+0.214`; Note 34 `0.000`; Note 48 `−0.038`), and mid-bed 3D RMSE is **`0.096`** vs `0.107` (Note 48) and `0.112` (Note 34). **Pass.**
- **P3 (Low `μ` at two new depths `H = 18, 38`):** lowering `μ` from `0.50` to `0.15` raises `E_L` by **`+0.286 ≥ +0.10`** at `H = 18` and **`+0.386 ≥ +0.20`** at `H = 38`, and 4-setting RMSE is **`0.084`** vs `0.192` (Note 48) and `0.269` (Note 34). **Pass.**
- **P4 (Overall absolute amplitude across all 9 settings):** pre-registered mid-bed RMSE is **`0.0766 ≤ 0.10`** (`0.0767` at measured `H`), half of Note 48's **`0.1505`** and `×2.6` below Note 34's **`0.1980`**, and `E_L(w=3, H=48) = 0.253 < 0.30` (Note 50 `0.243`; Note 48 `0.362`; Note 34 `0.394`). **Pass.**

---

## 4. Existing height bands, varying-`μ` pool, and full 139-run corpus

| benchmark | Note 34 / Law v8 | Note 48 (`K = 0.064`) | Note 50 (`K = 0.064`) | **Note 50 (`K_n06(Γ)`, coherent)** |
|---|---:|---:|---:|---:|
| 158 interior height bands (RMSE) | `0.1133` | `0.1136` | `0.1067` | **`0.1054`** |
| All 232 valid height bands (RMSE) | `0.1242` | `0.1293` | `0.1117` | **`0.1111`** |
| Low-`μ` pool (`μ < 0.25`, n = 15) | `0.4663` | `0.3176` | — | **`0.1995`** |
| All varying-`μ` pool (n = 28) | `0.3448` | `0.2382` | — | **`0.1584`** |
| All 139 corpus runs (`med / rms`) | `×1.00 / ×1.32` | `×0.99 / ×1.36` | `×0.97 / ×1.34` (`3D ×1.32`) | **`×0.98 / ×1.37`** (`2D ×1.35`, `3D ×1.40`) |
| Big drifts `|drift| ≥ 0.05` (n = 115) | `×1.22` | `×1.21` | `×1.21` | **`×1.23`** |
| Big drifts `|drift| ≥ 0.15` (n = 80) | `×1.16` | `×1.18` | `×1.16` | **`×1.16`** |
| `blind6` (9 runs, `med / rms`) | `×0.94 / ×1.25` | `×0.96 / ×1.21` | `×0.89 / ×1.17` | **`×0.89 / ×1.17`** |

With zero new fitted parameters, the coherent Notes 46–50 model (`K_n06(Γ)` + `κ_3D` + overburden-Janssen `E`) beats law v8 / note 34 on the 158 interior bands (`0.1054` vs `0.1133`), on all 232 height bands (`0.1111` vs `0.1242`), and on `blind6` (`×1.17` vs `×1.25`, at note 30's `×1.16` 2D seed-scatter floor), and ties law v8 on large drifts (`|drift| ≥ 0.15`, `×1.16`). Across all 139 runs (`×1.37`, `3D ×1.40`), it remains slightly worse than law v8 (`×1.32`), because using the physical `K_fl(Γ)` exposes missing pre-takeoff lag on the 7 deep `Γ ≤ 2.2` runs (note 49); keeping fixed `K = 0.064` reaches `×1.34` (`3D ×1.32`) only by accidental cancellation on those low-`Γ` runs.

---

## 5. Honest limits and updated 5-piece tally

**What still remains open:**
1. **Very slippery grains (`μ ≤ 0.15`) and 3D amplitude residual:** Note 50 cuts the low-`μ` error sharply (`0.318 → 0.200` on existing `q36`/`rw46` runs; `0.192 → 0.084` on `gb50_mu15`), but still runs `~0.11–0.20` below measured `E_L` at `μ = 0.08–0.15` (`0.808` vs `0.927` at `H = 18`; `0.640` vs `0.751` at `H = 38`). Two measured effects explain that residual: at `μ ≤ 0.15`, wall friction during impact stays positive (pushing the wall layer upward instead of braking it down, as in `ko48_land/ld_mw05_mu00`), and at small `lag < d/2`, cage survival stays slightly higher than `1/(1 + s/(d/2))`. In 3D (`gb50_3d`), absolute `E_L` predictions also remain ~`0.10` high (`0.787` vs `0.706` at `H = 12`, `0.435` vs `0.326` at `H = 30`, RMSE `0.096`).
2. **Inputs still measured, earlier-fitted, or empirical:** the full combined model (notes 46–50) is still not strictly zero-parameter. It uses measured `λ = 2 d` and `v_scale = 0.82` (note 43), note 06's flight-stress law `K_fl(Γ)`, literature internal friction `μ_s = 0.35` (with `K_0 = K_a(arctan 0.35) = 0.507`), and two empirical factors: the `1/4` prefactor of `X_0` (note 47) and the `0.75` spread-landing factor (note 27).

**Updated status across the five pieces of law v8 (same 5-piece breakdown as note 48):**
1. **Flight gap `g(Γ)·A`** (notes 05, 18) — **exact inelastic bouncing-ball kinematics** (breaks on soft deep beds at `Γ ≈ 2`, notes 41–44).
2. **Friction share `κ(μw, μ, D)`** (notes 46, 49) — **backed by blind tests in 2D and 3D.**
3. **Depth factor `0.89·(H/30)^0.25`** (notes 47, 49) — **backed by blind test in 2D and 3D** (degrades 7 deep low-`Γ` corpus runs where pre-takeoff slip is still unmodelled).
4. **Give-back length `ℓ0 = 13.5`** (notes 48, 50) — **backed by blind tests in 2D and 3D on both shifts and absolute amplitude** (`4/4` on `gb48`, `4/4` on `gb50`/`gb50_3d` with RMSE `0.0766` vs `0.1980`; beats note 34 on all 158 and 232 height bands; residuals ~`0.10` in 3D and ~`0.11–0.20` at `μ ≤ 0.15`).
5. **Landing crossover `X*(Γ, D)` + spread factor `0.75`** (note 47) — **partial:** 2D/3D EMT ratio `√(69/40)` and `1/(Γ − 1)` form passed blind (`8/9` overall, `5/6` head-to-head; `97.0%` on 328 repo runs), while the `1/4` prefactor of `X_0` and the `0.75` spread-landing factor stay empirical.

Overall: **4 of 5 pieces are now backed by exact kinematics or pre-registered blind tests, and 1 piece (`X* + 0.75`) remains partial.**
