# 47 — Deriving the depth factor `(H/30)^0.25` (+ `0.89` prefactor) and the 2D/3D landing crossover `X*(Γ, D)`

Law v8 (note 27) originally carried five fitted pieces: the give-back law `29` and `1.25` (reduced to one local constant `ℓ0 = 13.5` in note 34), the friction curve `κ(μw)` (derived with zero fitted parameters in note 46), the depth factor `0.89·(H/30)^0.25` (constant #4), and the sharp/spread landing threshold `X* = 0.12` (2D) / `0.09` (3D) plus its `0.75` spread factor (constant #5).

This note tackles the last two pieces:
1. **Constant #4 (`(H/30)^0.25` and the `0.89` prefactor):** derived from a zero-parameter momentum balance on the wall shear layer during flight. Replacing all five lag constants of law v8 (`0.89, 0.4, 0.7, 0.3, 0.25`) with this ODE and literal prefactor `1.00` matches or beats law v8 across all 139 corpus runs (`rms ×1.30` vs `×1.32`) and `blind6` (`×1.22` vs `×1.25`). A pre-registered blind test (`runs/depth47`) confirms the non-power-law shift with `μw, μ` (`P1` passes) and exposes a missing `Γ`-dependence in the constant-`K_fl` version (`P2` fails, explained quantitatively by note 06's `K_fl(Γ)`).
2. **Constant #5 (`X* = 0.12 / 0.09` and `Γ`-dependence):** the 2D/3D ratio `1.33` is derived with zero fitted parameters from Effective Medium Theory (`√(69/40) = 1.3134`), note 39's `t0 = 0.060` failure and note 40's `Γ = 2.5` anomaly are resolved, and `X*(Γ, D) = X_0(D)/(Γ − 1)` passes its pre-registered blind test (`runs/xstar47`, `runs/xstar47_3d`: **2/2 criteria**, 8/9 overall vs 4/9 for law v8, **5/6 head-to-head** vs 1/6) while classifying **318/328 (97.0%)** of all clear runs in the repo.

Pre-registered predictions committed before running simulations: `results/note47_predictions.json` (commit `9223674`).
Code: `analysis/depth_and_xstar.py` → `results/depth_and_xstar.json`.

---

## Part I — Constant #4: why the lag grows like `(H/30)^0.25` (and why `0.89` disappears)

### 1. Derivation (zero fitted parameters on lag or depth)
In note 46, the rolling-wedge limit sets the *equilibrium* slip velocity of the wall shear layer relative to the bulk during upward flight: `u_eq(t) = κ_E(μw, μ)·V_C(t)`. In a shallow bed, however, the in-flight wall normal force per wall grain `F_n ≈ K_fl·m g H` (note 06) is too small to accelerate the wall shear layer of thickness `λ = 2 d` (note 43) up to `u_eq` before the flight ends.

Writing Newton's second law for the wall-layer momentum deficit `u = V_C − V_W` relaxed toward `u_eq = κ_E V_C` by wall friction `μw F_n`:

    λ m (du/dt) = μw F_n(t) · (1 − u / (κ_E V_C(t))).

Switch to dimensionless flight phase `φ = ω t`, velocity scale `V(φ) = V_C(t) / (g/ω) = v_scale · V_ball(φ)` (with `v_scale = 0.82` from note 43), and `U = u / (κ_E g/ω)`. Both `ω` and `A = Γ g/ω²` **cancel identically**:

    dU/dφ = (H / H_0) · (1 − U / V(φ)),     H_0(μw, μ) = λ · κ_E(μw, μ) / (μw · K_fl).

With `λ = 2.0 d` (note 43), `K_fl = 0.064` (note 06 & `.phase` at `Γ = 3`, identical in 2D `0.065` and 3D `0.062`), and `v_scale = 0.82` (note 43), there are **zero parameters fitted on lag or depth**. The dimensionless depth factor is `f_ode(H, μw, μ, Γ) = ∫ U dφ / ∫ V dφ`, and the full flight lag is:

    lag = 1.00 · κ_E(μw, μ) · f_ode(H, μw, μ, Γ) · g(Γ) · A.

Why it mimics `(H/30)^0.25` and explains `0.89`:
- For a linear ascent ramp `V(φ) = ā φ`, the exact analytical solution is `U/V = H / (H + H_c)` with `H_c = ā H_0 ≈ 12–19 d`. Its local log-slope at `H = 30 d` is `H_c / (H + H_c) ≈ 0.25–0.35`, and it is independent of `ω` and `A` — matching note 27's `(H/30)^0.25`.
- At `H = 30 d, μw = 0.5, Γ = 3`, `f_ode(30) = 0.74` and `1.00 · κ_E(0.5) · f_ode(30) = 0.295 × 0.74 = 0.219`, reproducing law v8's fitted `0.89 · κ_v8(0.5) = 0.89 × 0.252 = 0.224` (and note 46's empirical conversion factor `0.76`) with literal prefactor **`1.00`**.
- Why `lag_L` looked flatter in 3D (`gb3d`, `H = 10–30`): the wall slip `1 − V_W/V_C` grows with `H` identically in 3D (`0.138 → 0.208`, matching the ODE within 1–8%), while bulk shear between layers 1 and 2 falls with `H` in 3D, partially offsetting it over `H = 10–30`.

### 2. Causal knockouts (before pre-registration, archived in `runs/ko47_h10` and `runs/ko47_lid`)
Three targeted 2D simulations (`Γ = 3, ω = 2, kn = 5e5`, checked by `analysis/knockouts_46_48.py` → `results/knockouts_46_48.json`) ruled out alternative explanations for the `H = 10` suppression:
1. **Granular temperature / collisionality ruled out (`runs/ko47_h10/h10_cold`, `e = 0.1` cold bed at `H = 10`):** tripling in-flight contact number `Z_fl` (`0.04 → 0.12`) and raising `σ_xx / T_x` (`33.6 → 52.2`) without raising `F_n` did *not* raise the lag (`slip_E`: `0.147 → 0.121`, `lag_L`: `0.279 → 0.268`).
2. **Wall-friction / rolling-wedge origin ruled out (`runs/ko47_h10/h10_rwall`, `h30_rwall`, `rwall = 0.5` rough walls at `H = 10` vs `30`):** locking the wall grains against rolling raises `slip_E`, yet the shallow suppression persists (`0.415` at `H = 10` vs `0.612` at `H = 30`, vs `0.98` in `sim/couette_kappa.c`).
3. **Direct causal check of `F_n`-limitation (`runs/ko47_lid/H10_m1..H10_m10` and `verify_lid10`, using `sim/dem.c` `top_mult = 10` at fixed geometric height `H ≈ 10 d`):** doubling `F_n` (`0.623 → 1.211`) at fixed `H = 9–10 d` and fixed `Z_fl = 0.04` jumped `slip_E` by **`+50%`** (`0.159 → 0.239`, matching `H = 30 d`'s `0.230`) and `lag_L` by **`+30%`** (`0.290 → 0.377` vs `H = 30 d`'s `0.403`). The archived `H10_m*` runs were made with an earlier simulator build that does not record `top_mult` in their `.meta` files; a fresh matched pair with the committed `sim/dem.c` (`verify_lid1` against `verify_lid10`, same seed and time step) gives a smaller but same-sign effect: `slip_E` **`+38%`** (`0.152 → 0.210`), `lag_L` **`+27%`** (`0.285 → 0.362`), with `K_fl` ×1.6. Confining force `F_n(H)`, not geometric height `H`, sets most of the depth factor.

### 3. Full-corpus score inside law v8 (all 139 runs + `blind6`)
Replacing all five fitted lag constants (`0.89, 0.4, 0.7, 0.3, 0.25`) with `1.00 · κ_E · f_ode(H) · gap_ball`:

| model | all 139 runs | 2D | 3D | `|drift| ≥ 0.15` (80) | `blind6` (9) |
|---|---|---|---|---|---|
| Law v8 (5 fitted lag constants) | ×1.00 / ×1.32 | ×1.00 / ×1.32 | ×1.00 / ×1.32 | ×0.97 / ×1.16 | ×0.94 / ×1.25 |
| Note 46 (`0.76 · κ_rw · (H/30)^0.25`) | ×1.04 / ×1.32 | ×1.04 / ×1.33 | ×1.03 / ×1.32 | ×1.00 / ×1.17 | ×0.97 / ×1.23 |
| **Zero-fit ODE (`1.00 · κ_E · f_ode`)** | **×0.98 / ×1.30** | **×0.99 / ×1.31** | **×0.97 / ×1.29** | **×0.97 / ×1.17** | **×0.97 / ×1.22** |
| Zero-fit ODE + EMT `X*(Γ, D)` | ×0.98 / ×1.32 | ×0.98 / ×1.31 | ×0.96 / ×1.32 | ×0.97 / ×1.17 | ×0.97 / ×1.22 |

With `v_scale = 1.00` (not even using note 43's `0.82`), the score is still `all139 = ×0.92 / ×1.31`, `blind6 = ×0.88 / ×1.24`.

### 4. Pre-registered blind test (`runs/depth47`) and what its failures taught us
Predictions were committed in `results/note47_predictions.json` (9223674) before running 16 new 2D simulations (8 settings × 2 seeds, 100 cycles, `pstrobe_every=1`) specifically chosen where `H_0 ∝ κ_E / μw` and `Γ` break any universal power law `(H/30)^0.25`:

| run | Γ | μw | μ | H | H_0 | `K_fl` meas | `slip_E` meas | ODE (`K=0.064`) | ODE (`K(Γ)`) | `lag_L` meas | `lag_ode` (`K=0.064`) | `lag_v8` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dA_H10 | 3.0 | 0.30 | 0.50 | 9.8 | 19.3 | 0.058 | **0.077** | 0.077 (×1.00) | 0.075 (×0.97) | 0.148 | 0.137 | 0.194 |
| dA_H30 | 3.0 | 0.30 | 0.50 | 29.6 | 19.3 | 0.048 | **0.116** | 0.135 (×1.16) | 0.133 (×1.14) | 0.208 | 0.240 | 0.255 |
| dA_H50 | 3.0 | 0.30 | 0.50 | 48.5 | 19.3 | 0.049 | **0.111** | 0.156 (×1.40) | 0.155 (×1.39) | 0.205 | 0.278 | 0.288 |
| dB_H10 | 3.0 | 1.20 | 0.15 | 9.8 | 7.0 | 0.070 | **0.165** | 0.190 (×1.15) | 0.186 (×1.12) | 0.287 | 0.337 | 0.449 |
| dB_H30 | 3.0 | 1.20 | 0.15 | 28.6 | 7.0 | 0.055 | **0.208** | 0.248 (×1.19) | 0.246 (×1.18) | 0.310 | 0.440 | 0.586 |
| dB_H50 | 3.0 | 1.20 | 0.15 | 47.6 | 7.0 | 0.049 | **0.227** | 0.260 (×1.14) | 0.259 (×1.14) | 0.338 | 0.462 | 0.666 |
| dC_H10 | 2.0 | 0.50 | 0.50 | 9.6 | 18.4 | 0.017 | **0.085** | 0.179 (×2.10) | **0.092 (×1.08)** | 0.064 | 0.113 | 0.104 |
| dC_H30 | 2.0 | 0.50 | 0.50 | 28.7 | 18.4 | 0.021 | **0.180** | 0.258 (×1.44) | **0.179 (×1.00)** | 0.147 | 0.163 | 0.137 |

**Strict pre-registered verdict (constant `K_fl = 0.064`): 1 of 4 criteria passes.**
- **P1 PASSES:** shrinking `H_0` from `19.3 d` (series A) to `7.0 d` (series B) raises `H10/H30` by **`+0.130`** on `slip_E` (`0.665 → 0.794`, criterion `≥ +0.10`) and **`+0.214`** on `lag_L` (`0.711 → 0.925`). This directly falsifies any `(μw, μ)`-independent power law `(H/30)^0.25` (which predicts `0.762` for both).
- **P2 FAILS (and reveals a real physical effect):** at `Γ = 2.0` (series C), `H10/H30` fell to **`0.473`** (`lag_L`: `0.435`) instead of rising above `Γ = 3`. The reason is visible in the `K_fl` column: our pre-registered model froze `K_fl = 0.064` (its `Γ = 3` value), forgetting note 06's breathing-stress scaling. Across existing `sweep` and `d3` runs (`Γ = 2.0–3.5`, both 2D and 3D), `K_fl(Γ) = 0.0215·(Γ − 1)^1.5` (`0.0215` at `Γ = 2`, `0.0608` at `Γ = 3`). Restoring `K_fl(Γ)` (post-hoc diagnostic) turns `dC_H10` from `×2.10` to **`×1.08`**, `dC_H30` from `×1.44` to **`×1.00`**, and `dC_H10/dC_H30` to `0.511` vs `0.473` measured (`0.438` with measured `K_fl`), cutting the 8-setting `slip_E` RMS from `×1.40` to **`×1.17`** (`×1.15` with measured `K_fl`, zero new parameters).
- **P3 FAILS due to low-`μw` deep landing spread:** `dB` (`μw = 1.20, μ = 0.15`, clean sharp landings `rise = 3–4`) saturated gently as predicted (`H50/H30 = 1.092`, `lag_L = 1.091` vs `1.137` for `(H/30)^0.25`), but `dA_H30` and `dA_H50` (`μw = 0.30, H = 30–50`) entered note 37's jittery low-friction regime (`rise = 9–15`, excursion dropped `1.46 → 1.17`), pulling `dA_H50/dA_H30` down to `0.961`.
- **P4 FAILS on the `×1.25` `slip_E` cutoff (`×1.40`, driven by `dC` at `Γ = 2`), though `lag_L` ODE (`×1.35`) still beats law v8 (`×1.55`).** With post-hoc `K_fl(Γ)` the 8-run `slip_E` RMS drops to **`×1.17`** and `lag_L` RMS to **`×1.26`**.

---

## Part II — Constant #5: the 2D/3D landing crossover `X*(Γ, D)` and the `0.75` spread factor

### 1. Fixing note 39 and deriving the 2D/3D ratio `√(69/40) = 1.3134`
Re-analysis of `runs/drop39` revealed two artifacts behind note 39's failed `P3` test:
1. **Contact-start bug (`t0 = 0.060`):** `analysis/drop_test.py` detected impact when the bottom 5% dropped within `0.2 d` of its final height, triggering `0.2 / √(2h) ≈ 0.065` time units early and manufacturing the `t0 = 0.060` intercept that broke high-`ω` runs. Measured relative to exact free-fall impact `t_exact = √(2 h / g)`, the intercepts vanish (`2D: t_00 = 2.75 H/√kn − 0.0004`; `3D: t_00 = 4.20 H/√kn + 0.0032`).
2. **Loose unshaken 3D packing (`φ = 0.560` vs shaken `0.616`):** `drop39` dropped freshly settled 3D beds (`φ = 0.560`, giving `t_00(3D)/t_00(2D) = 1.52`), whereas shaken 3D beds compact by ~7% (`φ = 0.616`; 2D barely moves, `0.804 → 0.833`).
3. **Zero-parameter EMT ratio:** in Effective Medium Theory (Digby/Walton) for linear springs with `k_t / k_n = 2/7`, the longitudinal wave speed obeys `c_D² ∝ Z_D · g_D`, where the angular averages are `g_2D = 3/8 + (2/7)(1/8) = 23/56` and `g_3D = 1/5 + (2/7)(2/15) = 5/21`. At comparable frictional coordination `Z_2D ≈ Z_3D`, this predicts:

       c_2D / c_3D = √(g_2D / g_3D) = √(69/40) = 1.3134   (0.122 / 1.3134 = 0.093 vs law v8's 0.090).

   As a direct check, compacting the `drop39` beds before lifting (settling with `μ = 0.02` to reach `φ_3D = 0.611`, `φ_2D = 0.828`, then restoring `μ = 0.5` before the drop) dropped `t_00(3D)/t_00(2D)` from `1.40–1.52` down to **`1.14`** (`t_top`: `1.06`, `t_vmax`: `1.17`) — matching the frictionless isostatic EMT limit `√((4/6)·(69/40)) = 1.072`. Shaken frictional beds (`μ = 0.5, φ_3D = 0.616`) sit cleanly between loose (`1.45`) and frictionless-isostatic (`1.14`), right on `√(69/40) = 1.31`.

### 2. Resolving note 40's `Γ = 2.5` anomaly and the `1/(Γ − 1)` law
Note 40 reported that at `Γ = 2.5, X = 0.15`, `kn = 5e5, H = 54` spread while `kn = 2e5, H = 34` stayed sharp. Running two extra seeds of each (`runs/ko47_g25`, verified by `analysis/knockouts_46_48.py`) gave identical sharp/borderline landings in both (`kn = 2e5`: `rise = 5, 7`, `on = 37–38`; `kn = 5e5`: `rise = 6, 7`, `on = 37–38`): note 40's split was single-seed noise right on the crossover.

Across all clear landings in the repo (`1.8 ≤ Γ ≤ 4.0, kn ≥ 1e5`), the threshold collapses onto a single curve in both dimensions:

    X*(Γ, D) = X_0(D) / (Γ − 1),     X_0(2D) = (π/8)·(c_2D/√kn) = 0.247,     X_0(3D) = X_0(2D) / √(69/40) = 0.188.

Equivalently, `(ω / ω_1)·(Γ − 1) = 1/4`, where `ω_1 = π c_D / (2 H)` is the bed's fundamental quarter-wave frequency (with `c_2D / √kn = 0.629` from the 50% shock front in `drop39`).
- **Full repo (328 clear runs, `1.8 ≤ Γ ≤ 4.0, kn ≥ 1e5`):** **318/328 (97.0%)** vs law v8's **304/328 (92.7%)** — 2D: **245/253 (96.8%)** vs 233/253 (92.1%); 3D: **73/75 (97.3%)** vs 71/75 (94.7%); `Γ ≠ 3`: **84/86 (97.7%)** vs 73/86 (84.9%).

### 3. Pre-registered blind test (`runs/xstar47` and `runs/xstar47_3d`) — PASSES 2/2
Ten new settings (6 in 2D × 2 seeds, 4 in 3D × 1 seed, 100 cycles) were committed in `results/note47_predictions.json` (9223674) before running, including **six head-to-head opposite predictions** against law v8 (`0.12 / 0.09`):

| run | dim | Γ | X | `X*` ours | rise | peak | measured | ours | law v8 | head-to-head |
|---|---|---|---|---|---|---|---|---|---|---|
| x2_G18_sharp | 2D | 1.8 | 0.193 | 0.309 | 5.5 | ×5.1 | **sharp** | **sharp** | spread | **ours** |
| x2_G18_spread | 2D | 1.8 | 0.369 | 0.309 | 12.0 | ×2.7 | **spread** | **spread** | spread | — |
| x2_G22_sharp | 2D | 2.2 | 0.155 | 0.206 | 4.0 | ×7.6 | **sharp** | **sharp** | spread | **ours** |
| x2_G22_spread | 2D | 2.2 | 0.259 | 0.206 | 13.0 | ×3.3 | **spread** | **spread** | spread | — |
| x2_G36_sharp | 2D | 3.6 | 0.068 | 0.095 | 9.0 | ×5.5 | between | sharp | sharp | — |
| x2_G36_spread | 2D | 3.6 | 0.117 | 0.095 | 16.5 | ×3.6 | **spread** | **spread** | sharp | **ours** |
| x3_G18_sharp | 3D | 1.8 | 0.128 | 0.235 | 3.0 | ×9.0 | **sharp** | **sharp** | spread | **ours** |
| x3_G20_sharp | 3D | 2.0 | 0.122 | 0.188 | 2.0 | ×9.9 | **sharp** | **sharp** | spread | **ours** |
| x3_G20_spread | 3D | 2.0 | 0.218 | 0.188 | 17.0 | ×4.1 | **spread** | **spread** | spread | — |
| x3_G36_spread | 3D | 3.6 | 0.080 | 0.072 | 6.0 | ×9.3 | **sharp** | spread | **sharp** | v8 |

- **P5 PASSES:** **8/9 (89%)** on clear blind settings vs **4/9 (44%)** for law v8 (`+4` correct calls; `x2_G36_sharp` was `between` at `rise = 9.0`).
- **P6 PASSES:** **5/6** on the head-to-head opposite predictions vs **1/6** for law v8 (the single miss, `x3_G36_spread`, landed at `X = 0.080` vs `X* = 0.072`).

### 4. The `0.75` spread-landing give-back factor
On `results/cycle_giveback.json` (`n = 74` sharp, `n = 17` spread), cycle-averaged `E / E_loc` collapses from `1.134` (sharp) to `0.111` (spread), whereas the per-cycle ratio `E_agg / E_loc` only drops from `1.184` to **`0.759`** (`0.759 / 1.184 = 0.64`). Thus most of the apparent collapse of give-back on spread landings is phase-jitter smearing across cycles (`std` of landing bin jumps from `±1.6–2.3` to `±4.4–5.8` with negative lag-1 autocorrelation `−0.3` to `−0.46`), and the true per-cycle reduction (`~0.64–0.76`) matches law v8's `0.75` (inside law v8 on all 139 runs, `f = 0.50` and `0.75` give nearly identical `rms ×1.32–1.33`, with `f = 0.50` improving `blind6` to `×1.18`).

---

## Part III — Honest calibration and rejected alternatives

### Where the 5 fitted constants of law v8 now stand
1. **Give-back `(29, 1.25)`** (note 34): reduced to 1 local constant `ℓ0 = 13.5` (mechanism local; value of `ℓ0` still open).
2. **Flight-gap kinematics `g(Γ)`** (note 18): exact inelastic bouncing ball (0 fitted parameters).
3. **Friction share `κ(μw, μ)`** (note 46): derived with 0 fitted parameters (`min(1/2, (2/π) arctan(min(μw, 3μ)))`); 3D saturation at `μw ≥ 1` open.
4. **Depth factor `(H/30)^0.25` + `0.89` prefactor** (this note, **partial**): modelled by the wall shear-layer momentum ODE using previously measured/fitted inputs (`λ = 2 d` from note 43, `v_scale = 0.82` from note 43, and `K_fl` from note 06) with no new fit on lag or depth. Matches law v8 on 139 runs (`×1.30` vs `×1.32`) and `blind6` (`×1.22` vs `×1.25`). The pre-registered blind test (`runs/depth47`) passed only 1 of 4 criteria (`P1`: non-power-law shift with `μw, μ`) because `K_fl` was held fixed at its `Γ = 3` value; restoring note 06's `K_fl(Γ) = 0.0215·(Γ − 1)^1.5` after the fact fixes `Γ = 2` (`slip_E` RMS `×1.40 → ×1.17`), so the `Γ` side still needs a fresh blind test.
5. **Landing crossover `X* = 0.12 (2D) / 0.09 (3D)` + `0.75`** (this note, **2D/3D ratio and `Γ`-form backed by blind test**): the 2D/3D ratio `√(69/40) = 1.3134` comes from EMT for linear springs (`k_t/k_n = 2/7`); `X*(Γ, D) = X_0(D)/(Γ − 1)` passed both pre-registered blind criteria (8/9 overall, 5/6 head-to-head) and scores `318/328` (97.0%) across the repo. **Honest limit:** the O(1) constant `1/4` in `(ω/ω_1)(Γ − 1) = 1/4` and the `0.75` spread-landing factor remain empirical — a 1-DOF unilateral elastic slab (`sim/slab1d.c`) and a 1D layer chain without lateral dilation both fail to reproduce `1/4` from scratch.

### Rejected hypotheses recorded here
- **For `(H/30)^0.25`:** granular temperature / collisionality `Z_fl` (falsified by `e = 0.1` cold bed); constant wall inertial number `I_wall` (falsified across `ω = 2 → 3`); unconstrained Coulomb acceleration `du/dt = μw F_n / m` without bulk relaxation (overshoots `H = 10` by ×2).
- **For `X*(Γ, D)`:** naive inelastic-ball rest window `ω t_00 = Δφ_rest(Γ)` (fails at `Γ = 2` and turns negative above `Γ = 3.3`, whereas `b3_6` at `Γ = 3.5` is sharp); Joukowsky peak-force ratio `F_peak/Mg ∝ Γ/X` (wrong sign in `Γ`); 1-DOF unilateral spring-dashpot slab (even with `e_eff = 0–0.29` and wall drag, either stays locked at all `X` or turns chaotic already at `X = 0.04`).
