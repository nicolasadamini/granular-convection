# 49 — Blind test of the depth ODE across Γ (2D and 3D) and the 3D rolling ceiling of κ

**Summary.** Note 47's wall-layer momentum ODE for the depth factor `(H/30)^0.25` (+ `0.89`) had only passed 1 of 4 pre-registered blind criteria (`runs/depth47`) because it froze the in-flight wall-stress ratio at `K_fl = 0.064` (its `Γ = 3` value), then fixed `Γ = 2` after the fact with an empirical power law. Meanwhile, note 46's rolling-wedge model for `κ(μw, μ)` hit a ceiling of `1/2 = 0.500` in 2D, but 3D beds saturated lower (`~0.34–0.38`) at `μw ≥ 1.0`.

This note closes both gaps with one pre-registered blind DEM test (`results/note49_predictions.json`, committed at `7482fd0` before running 17 new simulations in `runs/depth49` and `runs/depth49_3d`):

1. **Depth factor across Γ in 2D and 3D (backed by blind test):** plugging note 06's already-published flight-stress law `K_fl(Γ) = 0.080 · exp(−J_qs(Γ) / 0.25)` into the wall-layer ODE (no new fitted numbers; saturates cleanly at `Γ ≥ 3.3` instead of blowing up like `(Γ − 1)^1.5`) passes **all 3 depth criteria (`P1`–`P3`)**:
   - In 2D (`μw = μ = 0.5`), `slip_E(H10)/slip_E(H30)` rises monotonically from `0.420` (`Γ = 1.8`) to `0.495` (`Γ = 2.4`) to `0.541` (`Γ = 3.4`), a `+0.120` shift (predicted `+0.128`; law v8 predicts `0.000` at `0.766`; fixed-`K_fl` ODE predicted negative).
   - In 3D at `Γ = 2.0`, `slip_E(H10)/slip_E(H28)` drops to `0.356` (predicted `0.514`; law v8 `0.777`), and the ODE cuts the 3D `lag_L` error from law v8's `×1.80` to `×1.34`.
   - Across all 9 depth settings (7 in 2D, 2 in 3D), pre-registered `slip_E` RMS is **`×1.166`** (`×1.160` at measured `H`, median `×0.96`), and `lag_L` RMS is **`×1.257`** vs law v8's **`×1.508`**.
2. **3D out-of-plane rolling ceiling of κ (backed by blind test):** for a 3D sphere touching a bulk sphere at lateral angle `ψ` (`sin ψ` uniform on `[−1, 1]`), the lever arm from the `y`-spin axis shrinks to `R cos ψ`, giving a no-slip rolling speed `v_z / v_w = cos ψ / (1 + cos ψ)`. Averaged isotropically over the contact hemisphere, this lowers the pure-rolling ceiling from `1/2 = 0.500` (2D) to **`2 − π/2 = 0.4292` (3D)** with zero new parameters, while staying identical to 2D at `μw ≤ 0.50` (`0.215` vs `0.214` at `0.35`; `0.292` vs `0.295` at `0.50`).
   - On the pre-registered 3D ceiling run (`d49_3d_mw150`, `μw = μ = 1.50, H = 28.3 d`), measured `kap_E = 0.407` (**`P4` passes**, vs `0.429` predicted and `0.496` in 2D `runs/ko46_pre/mw150_mu150`).
   - Across all 7 3D runs spanning `μw = 0.35–1.50`, `κ_3D` halves the RMSE from `0.099` (2D formula) to **`0.048`** (`0.062` vs `0.131` at `μw ≥ 1.0`). A new 3D zero-gravity planar Couette probe (`sim/couette3d.c`) confirms that wall sliding drops to `23–33%` at `μw = 1.0–1.5` while the single-row rolling jump saturates near `0.33–0.35`, well below 2D's `0.45–0.51`.

Script: [`analysis/depth_gamma_and_3dkappa.py`](../analysis/depth_gamma_and_3dkappa.py) → [`results/depth_gamma_and_3dkappa.json`](../results/depth_gamma_and_3dkappa.json). 3D Couette probe: [`sim/couette3d.c`](../sim/couette3d.c).

---

## 1. Closing the Γ-dependence of the depth ODE with note 06's `K_fl(Γ)`

In note 47, the wall-layer momentum balance during upward flight is

    dU/dφ = (H / H_0) · (1 − U / V(φ)),     H_0(μw, μ, Γ, D) = λ · κ_E(μw, μ, D) / (μw · K_fl(Γ)),

using the previously measured inputs `λ = 2 d` and `v_scale = 0.82` (note 43). Note 47's post-hoc power-law fit `K_fl = 0.0215·(Γ − 1)^1.5` worked at `Γ = 2–3` but blew up to `0.172` at `Γ = 5`, where the DEM actually saturates near `0.08` (note 06).

Note 06 already gave the saturating flight-stress law (fitted on 5 stress runs at `Γ = 2–4` in `notes/06_locked_stress.md`, never tuned on depth or lag):

    K_fl(Γ) = 0.080 · exp(−J_qs(Γ) / 0.25),

where `J_qs(Γ) = max(0, 1 − u_land(Γ)/(2π))` is the quasi-static floor-load share of the rigid inelastic bouncing ball (`J_qs = 0` for `Γ ≥ 3.3`, so `K_fl` saturates flat at `0.080`). This gives `K_fl = 0.0104, 0.0168, 0.0367, 0.0730, 0.0800` at `Γ = 1.8, 2.0, 2.4, 3.0, ≥ 3.3`.

Checking it on note 47's existing `runs/depth47` set (before running any new simulations) lowers the 8-setting `slip_E` RMS from `×1.395` (fixed `K = 0.064`) to **`×1.213`**, and predicts `dC_H10 / dC_H30 = 0.482` against `0.473` measured, without note 47's post-hoc power-law fit.

---

## 2. Out-of-plane rolling-wedge model for 3D spheres (`κ_3D`)

In 2D (note 46), a wall disk rolls against a bulk disk lying strictly in the `(x, z)` shear plane. The wall contact is at `(−R, 0)` and the bulk contact is at `(+R, 0)` along the wall normal, so no-slip rolling against a stationary bulk disk and a wall moving at `v_w` forces `v_z = v_w / 2` and spin `ω_y R = v_w / 2`.

In 3D, a wall sphere touching the flat wall at `x = 0` meets a bulk neighbour at unit contact normal `n = (cos ψ cos θ, sin ψ, cos ψ sin θ)`, where `ψ ∈ [−π/2, π/2]` is the out-of-plane lateral angle along the periodic `y` axis and `θ ∈ [0, π/2]` is the wedge elevation in the `(x, z)` plane. For a uniform isotropic contact hemisphere (`sin ψ` uniform on `[−1, 1]`, `θ` uniform on `[0, π/2]`):

1. The lever arm of the bulk contact from the sphere's `y`-spin axis shrinks from `R` to `R cos ψ`. Pure rolling without slip at both the wall (`v_z − ω_y R = v_w`) and the bulk contact (`v_z + ω_y R cos ψ = 0`) gives:

       v_z / v_w = cos ψ / (1 + cos ψ),     ω_y R / v_w = −1 / (1 + cos ψ).

2. Resolving force and torque balance in the plane perpendicular to the spin axis replaces the 2D wedge threshold `sin θ / (1 + cos θ)` with:

       μ_crit,3D(θ, ψ) = (cos ψ · sin θ) / (1 + cos ψ · cos θ),

   while the bulk spin-braking cap `3 μ` scales with the same lever arm (`3 μ cos ψ`).

Averaging `v_z / v_w` over all contacts that roll (`μ_crit,3D ≤ min(μw, 3 μ cos ψ)`) gives `κ_3D(μw, μ)` with zero new parameters. In the high-friction limit `μw, μ → ∞`, all contacts roll and the exact integral is:

    κ_3D,max = ∫_0^1 [ √(1 − u²) / (1 + √(1 − u²)) ] du = 2 − π/2 = 0.4292   (vs 0.5000 in 2D).

At moderate friction (`μw ≤ 0.50, μ = 0.50`), out-of-plane contacts have both a lower rolling speed and a lower threshold `μ_crit,3D` (so slightly more contacts roll), and the two effects cancel almost exactly:

| `μw` (`μ = 0.5`) | 2D `κ_rw` | 3D `κ_3D` |
|---:|---:|---:|
| 0.35 | 0.214 | 0.215 |
| 0.50 | 0.295 | 0.292 |
| 1.00 | 0.500 | 0.429 |
| 1.50 (`μ = 1.5`) | 0.500 | 0.429 |

This explains why 2D and 3D had the same flight lag at `μw = 0.35–0.50` (notes 16 and 46), yet separated by `~0.10` at `μw ≥ 1.0`.

---

## 3. Pre-registered blind DEM test (`runs/depth49`, `runs/depth49_3d`)

Ten new settings (7 in 2D × 2 seeds + 3 in 3D × 1 seed = 17 runs, 100 cycles, `pstrobe_every=1`, all sharp landings with `rise = 1–5` bins) and four pass/fail criteria (`P1`–`P4`) were committed in `results/note49_predictions.json` (commit `7482fd0`) before running any simulation:

| setting | dim | Γ | H meas | rise | `K_fl` meas (`n06`) | `slip_E` meas (`pred`) | `lag_L` meas (`ODE` / `v8`) | `kap_E` meas |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `d49_G18_H10` (n=2) | 2D | 1.8 | 9.6 | 1.0 | 0.0097 (0.0104) | **0.054** (0.063) | **0.031** (0.028 / 0.073) | 0.089 |
| `d49_G18_H30` (n=2) | 2D | 1.8 | 28.5 | 2.0 | 0.0147 (0.0104) | **0.130** (0.137) | **0.092** (0.061 / 0.096) | 0.243 |
| `d49_G24_H10` (n=2) | 2D | 2.4 | 9.7 | 3.0 | 0.0450 (0.0367) | **0.113** (0.109) | **0.145** (0.115 / 0.175) | 0.160 |
| `d49_G24_H30` (n=2) | 2D | 2.4 | 28.8 | 4.0 | 0.0416 (0.0367) | **0.228** (0.199) | **0.259** (0.211 / 0.229) | 0.315 |
| `d49_G34_H10` (n=2) | 2D | 3.4 | 9.9 | 5.0 | 0.0821 (0.0800) | **0.136** (0.130) | **0.333** (0.297 / 0.376) | 0.191 |
| `d49_G34_H30` (n=2) | 2D | 3.4 | 29.0 | 4.5 | 0.0643 (0.0800) | **0.251** (0.221) | **0.505** (0.503 / 0.492) | 0.339 |
| `d49_G34_H50` (n=2) | 2D | 3.4 | 48.4 | 4.5 | 0.0765 (0.0800) | **0.309** (0.254) | **0.630** (0.578 / 0.559) | 0.413 |
| `d49_3d_G20_H10` (n=1) | 3D | 2.0 | 10.0 | 1.0 | 0.0115 (0.0168) | **0.057** (0.080) | **0.046** (0.051 / 0.105) | 0.085 |
| `d49_3d_G20_H28` (n=1) | 3D | 2.0 | 27.7 | 3.0 | 0.0260 (0.0168) | **0.161** (0.155) | **0.148** (0.098 / 0.136) | 0.287 |
| `d49_3d_mw150` (n=1) | 3D | 3.0 | 28.3 | 5.0 | 0.0982 (0.0730) | **0.321** (0.387) | **0.525** (0.688 / 0.605) | **0.407** |

All 9 depth settings use `ω = 2.0, μw = μ = 0.50` (`kn = 5e5`, raised to `1e6` at `G34_H30` and `3e6` at `G34_H50` to stay in the sharp-landing regime). `d49_3d_mw150` uses `μw = μ = 1.50, ω = 2.0, kn = 5e5`.

**Scorecard: 4 / 4 criteria passed**
- **P1 (2D Γ-trend of `H10/H30`):** `0.420` (`Γ = 1.8`) < `0.495` (`Γ = 2.4`) < `0.541` (`Γ = 3.4`), shift `+0.120 ≥ +0.08` (ODE predicted `0.462 < 0.547 < 0.590`, shift `+0.128`; law v8 predicted `0.766` at every `Γ`, shift `0.000`). **Pass.** At `Γ = 3.4`, `H50/H30 = 1.229` (ODE `1.149`, power law `1.134`).
- **P2 (3D `Γ = 2.0` drop):** `H10/H28 = 0.356 ≤ 0.65` (ODE predicted `0.514`; law v8 `0.777`), and `lag_L` RMS on the 3D `Γ = 2.0` pair is `×1.34` for the ODE vs `×1.80` for law v8 (on `d49_3d_G20_H10`, law v8 overshoots by `×2.3`: `0.105` vs `0.046`, while the ODE gives `0.051`). **Pass.**
- **P3 (9-setting depth accuracy):** pre-registered `slip_E` RMS is **`×1.166 ≤ ×1.25`** (`×1.160` at measured `H`, median `×0.96`), and `lag_L` RMS is **`×1.257`** for the ODE vs **`×1.508`** for law v8. **Pass.**
- **P4 (3D rolling ceiling):** at `μw = μ = 1.50, H = 28.3 d`, `kap_E = 0.407 ≤ 0.44` (3D model predicts `0.429`, vs `0.500` in 2D and `0.496` measured in 2D `runs/ko46_pre/mw150_mu150`). **Pass.**

**Honest caveats visible in the table:**
1. On the two deep low-`Γ` runs (`d49_G18_H30` and `d49_3d_G20_H28`), the Eulerian in-flight slip `slip_E` is predicted within 4–5% (`0.130` vs `0.137`, `0.161` vs `0.155`) and the bed excursion matches the bouncing ball (`ex_E / gap_ball = 0.95` and `0.90`), yet the Lagrangian `lag_L` (`0.092` and `0.148`) exceeds `slip_E · gap_ball` (`0.058` and `0.102`) by ~50%. That extra lag is the pre-takeoff wall slip already seen at low `Γ` on deep beds in notes 41–42, which the in-flight ODE does not include.
2. On `d49_3d_mw150`, `kap_E = 0.407` matches `2 − π/2 = 0.429` within 5%, but `slip_E = 0.321` (`lag_L = 0.525`) sits below the ODE's `0.387` (`0.688`), because the `H = 28 d` bed only reaches `0.79` of `kap_E` instead of `f_ode = 0.903`.

---

## 4. 3D Couette probe (`sim/couette3d.c`) and existing 3D high-`μw` pool

### Zero-gravity 3D planar Couette cell (`sim/couette3d.c`)
We built a 3D planar Couette cell using the exact 3D contact law of `sim/dem3d.c` (flat walls at `x = 0, W`, moving at `∓v_w` in `z`, periodic in `y` and `z`, zero gravity; `W = 20, L_y = 5, L_z = 12, φ = 0.55, μ = 0.50, kn = 5e5`):

| `μw` | `v1/vw` (row 1) | `v2/vw` (row 2) | single-row jump `(v1 − v2)/(1 − v2)` | `sp1/vw` | sliding fraction |
|---:|---:|---:|---:|---:|---:|
| 0.35 | 0.559 | 0.426 | 0.232 | −0.096 | 0.93 |
| 0.50 | 0.595 | 0.440 | 0.277 | −0.137 | 0.74 |
| 1.00 | 0.590 | 0.374 | 0.345 | −0.239 | 0.33 |
| 1.50 | 0.612 | 0.422 | 0.329 | −0.206 | 0.23 |

Because the zero-gravity 3D shear band is wider than in 2D (`v2/vw ≈ 0.37–0.44` vs `~0.1` in 2D `sim/couette_kappa.c`), we report `v1/vw`, `v2/vw`, and the single-row rolling ratio `(v1 − v2)/(1 − v2)` together. As `μw` rises to `1.0–1.5`, wall sliding falls from `93%` to `23–33%` (rolling takes over), wall spin levels off at `|sp1|/vw ≈ 0.21–0.24` (vs `0.36` in 2D), and the single-row jump saturates at `0.33–0.35`, clearly below 2D's `0.45–0.51`.

### All 7 3D shaken runs (`μw = 0.35–1.50`)

| run | `μw` | `μ` | `H` | `kap_E` meas | 2D `κ_rw` | 3D `κ_3D` |
|---|---:|---:|---:|---:|---:|---:|
| `rw46_3d/rw3d_mw035_mu050_s11` | 0.35 | 0.50 | 17.9 | 0.227 | 0.214 | 0.215 |
| `gb48_3d/gb3_mw035_s11` | 0.35 | 0.50 | 18.3 | 0.196 | 0.214 | 0.215 |
| `d3/d_ref` | 0.50 | 0.50 | 28.2 | 0.291 | 0.295 | 0.292 |
| `gb48_3d/gb3_mw100_s11` | 1.00 | 0.50 | 18.4 | 0.338 | 0.500 | 0.429 |
| `d3/d_mw1.0` | 1.00 | 0.50 | 28.2 | 0.377 | 0.500 | 0.429 |
| `rw46_3d/rw3d_mw150_mu050_s11` | 1.50 | 0.50 | 18.1 | 0.364 | 0.500 | 0.429 |
| `depth49_3d/d49_3d_mw150_s11` | 1.50 | 1.50 | 28.4 | 0.407 | 0.500 | 0.429 |

Across all 7 3D runs, `κ_3D` cuts RMSE in half (`0.048` vs `0.099` for 2D `κ_rw`; at `μw ≥ 1.0`, `0.062` vs `0.131`). The three `μ = 0.50, μw ≥ 1.0` runs sit slightly below `0.429` (`0.338–0.377`), and raising `μ` to `1.50` (`d49_3d_mw150`) lifts `kap_E` to `0.407`, approaching the `0.429` pure-rolling ceiling.

---

## 5. Full corpus check (139 runs + `blind6`) and honest trade-off

| model | all 139 runs (`med / rms`) | 2D / 3D | `|drift| ≥ 0.05` | `|drift| ≥ 0.15` | `Γ ≤ 2.2` (`n = 7`) | `blind6` (`9`) |
|---|---:|---:|---:|---:|---:|---:|
| Law v8 (note 27) | `×1.00 / ×1.32` | `×1.32 / ×1.32` | `×1.22` | `×1.16` | `×0.66 / ×1.54` | `×0.94 / ×1.25` |
| Note 48 (`K = 0.064`, 2D `κ`) | `×0.99 / ×1.36` | `×1.36 / ×1.37` | `×1.21` | `×1.18` | `×0.99 / ×1.58` | `×0.96 / ×1.21` |
| Note 49 (`K = 0.064`, 3D `κ`) | `×0.98 / ×1.36` | `×1.36 / ×1.36` | `×1.21` | `×1.18` | `×0.99 / ×1.58` | `×0.95 / ×1.21` |
| **Note 49 (`K_n06(Γ)`, 3D `κ`, Note 48 gb)** | **`×1.01 / ×1.39`** | **`×1.37 / ×1.43`** | **`×1.24`** | **`×1.18`** | **`×0.60 / ×1.89`** | **`×0.92 / ×1.23`** |
| Note 49 (`K_n06(Γ)`, 3D `κ`, Note 34 gb) | `×1.00 / ×1.38` | `×1.36 / ×1.43` | `×1.24` | `×1.18` | `×0.53 / ×2.09` | `×0.92 / ×1.27` |

Notice an honest trade-off on the 139-run corpus: replacing `K = 0.064` with `K_n06(Γ)` fixes shallow low-`Γ` beds (where `fixed K` and law v8 overshot by `×2.1–2.3`) and passes all 4 blind criteria here, yet nudges the 139-run drift RMS slightly up from `×1.36` to `×1.39`. The entire difference sits in the 7 low-`Γ` runs (`Γ ≤ 2.2`, mostly `H ≈ 28–30 d` or soft deep beds), where `K = 0.064` had accidentally cancelled the missing pre-takeoff and soft-bed lag (notes 41–44) by over-predicting in-flight wall pressure; once `K_fl(Γ)` is right, the remaining `×0.60` shortfall on deep `Γ ≤ 2.2` beds matches law v8's `×0.66`.

---

## 6. Updated status across the five pieces of law v8

With `runs/depth49` and `runs/depth49_3d` passing 4 of 4 pre-registered criteria, the depth factor moves from **partial** to **backed by a blind test**, and the 3D rolling ceiling of `κ` is now explained and blind-tested too. Across the five fitted pieces of law v8 (note 39):

1. **Friction share `κ(μw, μ)` (notes 46, 49) — backed by blind tests in 2D and 3D:** 2D rolling-wedge (`3/4` criteria, RMSE `0.038` vs `0.138`) plus 3D out-of-plane hemisphere integral (`2 − π/2 = 0.429`, `P4` passed at `0.407`, halves 3D RMSE to `0.048`).
2. **Depth factor `0.89·(H/30)^0.25` (notes 47, 49) — backed by blind test in 2D and 3D:** wall-layer momentum ODE with note 06's `K_fl(Γ)` passes `P1`–`P3` (`slip_E` RMS `×1.166`, `lag_L` `×1.257` vs `×1.508` for law v8; `H10/H30` shifts `+0.120` with `Γ` in 2D and drops to `0.356` in 3D at `Γ = 2.0`). Inputs still measured/earlier-fitted: `λ = 2 d`, `v_scale = 0.82`, and note 06's `0.080` and `0.25` in `K_fl(Γ)`. Pre-takeoff lag at `Γ ≤ 2, H ≥ 28 d` remains separate (notes 41–44).
3. **Landing crossover `X*` (note 47) — 2D/3D ratio and `Γ`-form backed by blind test:** EMT ratio `√(69/40) = 1.313` and `X*(Γ, D) = X_0(D)/(Γ − 1)` passed `2/2` blind criteria (`8/9` overall, `5/6` head-to-head; `97.0%` on 328 repo runs). The `1/4` prefactor in `X_0` stays empirical.
4. **Give-back length `ℓ0 = 13.5` (note 48) — partial (`μw` dependence backed by blind test, amplitude partial):** `E_cage · E_hold` passed `4/4` blind shift criteria (RMSE `0.0986` vs `0.1533`), using `λ = 2 d` and literature `μ_s = 0.35`. Open: absolute error up to `0.19` on deep high-`ω` (`gb_hiom_H43`, though testing a pure exponential `exp(−z/z_J)` instead of Janssen's `(1 − exp(−z/z_J))/(z/z_J)` makes all deep bands `z ≥ 15 d` worse, so the Janssen form is kept), and unjamming at full-cycle `μ < 0.25`.
5. **Spread-landing factor `0.75` (notes 27, 47) — empirical:** per-cycle measurement (`E_agg / E_loc ≈ 0.64–0.76`) shows most of the apparent drop is phase-jitter smearing, but the factor itself is not derived from grain properties (`0.5` works about as well).

In short: **3 of 5 pieces are now backed by blind tests (`κ` in 2D and 3D, depth ODE across `Γ` in 2D and 3D, and the 2D/3D + `Γ` form of `X*`), 1 is partial (`ℓ0`), and 1 plus the `1/4` prefactor of `X*` remain empirical.**
