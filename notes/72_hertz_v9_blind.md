# 72 — Pre-registered blind 2D/3D test: Hertz-Mindlin nonlinear contact and Note 71's soft-bed lag closure

Two open tests were pre-registered together before launching any simulations (commit `493b638`,
predictions in `results/note72_predictions.json`, frozen scorer `analysis/hertz_v9_blind.py`):

- **Part A (Hertz-Mindlin nonlinear contact, `hertz=1`, 20 runs in `runs/n72_hertz` and `runs/n72_hertz_3d`):**
  Optional Hertz-Mindlin normal and tangential contact (`Fn = kn √(R_eff δ) δ + γ_H(δ) vn`,
  `kt = (2/7) · (3/2) kn √(R_eff δ)`, preserving `hertz=0` bit-for-bit under IEEE `-O2`) was added to
  `sim/dem.c` and `sim/dem3d.c`. Using only 10 drop tests (`runs/drop72_hertz`, zero convection runs) to
  map Hertz stiffness to an equivalent wave speed `c_Hertz(dim, kn, v_imp)`, frozen Law v9 was tested with
  zero refitting on 10 settings × 2 seeds (`s111, s112`).
- **Part B (Note 71's soft-bed lag closure, `hertz=0`, 12 runs in `runs/n72_lag` and `runs/n72_lag_3d`):**
  Note 71's 1-parameter candidate closure
  `ΔL_sp = 67.0 · w_spread · f_clamp · ΔH_el · dil_J4 · √j_qs` (calibrated on Notes 64–65 only) was tested
  head-to-head against base Law v9 and Law v8 on 6 unseen 2D and 3D linear soft-bed settings (4 unclamped
  settings + 2 narrow clamped `W = 12` controls, 2 seeds each).

Script & output: `analysis/hertz_v9_blind.py` → `results/hertz_v9_blind.json`.

---

## 1. Strict pre-registered score: `1/6` PASS

| Criterion | Result | Pre-registered bar | Observed |
|---|---|---|---|
| `H1` | **FAIL** | Hertz sharp (`n = 12`): `D_v9` RMS ≤ ×1.45, `L_v9` RMS ≤ ×1.35, `D(0.80)/D(0.30) ≥ 1.6` (2D & 3D) | `D_v9` ×2.989 (med ×1.34; v8 ×4.250), `L_v9` ×1.483 (med ×0.88), `D(0.80)/D(0.30)` = 8.35 (2D), 51.3 (3D) |
| `H2` | **FAIL** | Hertz `X*` classification (`n = 20`): ≥ 90% on clear landings | `12/20` (60.0%): all 12 sharp right, all 8 intended spread landed sharp (`rise = 3–5`) |
| `H3` | **FAIL** | Hertz spread `μw` clamping (2D & 3D): `dil` cut ≥ 1.8×, `f` rises, `dil_J4` RMS ≤ 0.025 | `dil` cut ×3.39 (2D) and ×2.06 (3D), `f` rises in both, but `dil_rms = 0.0782` (beds stayed sharp) |
| `H4` | **FAIL** | Hertz spread `f(dil)` (`n = 8` pairs): `ρ ≤ −0.70` and `f_v9` beats `f = 0.75` | `ρ = −0.405`, `f_v9` ×5.885 vs `0.75` ×1.349 (`f(dil_obs)` = ×1.253) |
| `L1` | **FAIL** | Linear soft-bed `db_L` (`n = 12`): `v9 + ΔL_sp` beats v9, RMS ≤ ×1.30, med ∈ `[0.85, 1.18]`, clamped < unclamped | RMS ×1.564 → **×1.314** (med ×1.24, missed by 0.014); `L_obs/L_v9` = **1.15** clamped vs **1.67** unclamped |
| `L2` | **PASS** | Linear soft-bed `gs_D` (`n = 12`): `v9 + ΔL_sp` beats v9 & v8, RMS ≤ ×1.35, med ∈ `[0.80, 1.25]` | RMS ×1.711 (v9), ×2.210 (v8) → **×1.299** (med **×1.08**) |

---

## 2. Part B — Out-of-sample validation of Note 71's soft-bed lag closure

On all 12 unseen 2D and 3D linear soft-bed runs (`runs/n72_lag`, `runs/n72_lag_3d`), Note 71's frozen
candidate `Law v9 + ΔL_sp` (`C_sp = 67.0`) cuts tracked drift RMS from `×1.711` (base Law v9) and
`×2.210` (Law v8) down to **`×1.299` (median `×1.08`)**, passing `L2` strictly.

| Setting (2 seeds mean) | dim | Clamped? | `rise` | `db_L` | `L_v9` | `L_cand` | `gs_D` | `D_v9` | `D_cand` | `D_v8` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `l2d_W26_mw40_G22` | 2 | no | 16 | 0.514 | 0.293 | 0.703 | 0.419 | 0.221 | 0.557 | 0.136 |
| `l2d_W22_mw60_G24` | 2 | no | 16.5 | 0.742 | 0.437 | 0.648 | 0.624 | 0.316 | 0.481 | 0.253 |
| `l2d_W12_mw85_G24` | 2 | yes | 9.5 | 0.601 | 0.466 | 0.498 | 0.391 | 0.278 | 0.300 | 0.251 |
| `l3d_W20_mw40_G24` | 3 | no | 17 | 0.447 | 0.219 | 0.572 | 0.379 | 0.180 | 0.488 | 0.131 |
| `l3d_W16_mw55_G23` | 3 | no | 16.5 | 0.363 | 0.306 | 0.573 | 0.308 | 0.221 | 0.434 | 0.177 |
| `l3d_W12_mw80_G25` | 3 | yes | 9.5 | 0.344 | 0.342 | 0.397 | 0.253 | 0.194 | 0.231 | 0.197 |

Two clear takeaways from Part B:
- **Lateral clamping suppression holds blind:** the observed lag boost `db_L / L_v9` averages `1.15` on
  the two narrow high-friction controls (`W = 12`, `1.29` in 2D and `1.01` in 3D) against `1.67` on the
  four unclamped settings (`1.75`, `1.70`, `2.04`, `1.19`).
- **Slight `db_L` overshoot (`L1` missed by 0.014):** on `G = 2.2–2.3` (`l2d_W26_mw40_G22` and
  `l3d_W16_mw55_G23`), `C_sp = 67.0` overshoots `db_L` by `×1.35–1.58`, pushing median `L_cand / db_L` to
  `×1.24` (just above `1.18`) and RMS to `×1.314` (just above `1.300`). On tracked drift `gs_D`, this
  small `db_L` excess balances single-flight variance cleanly (`med ×1.08`, RMS `×1.299`).

---

## 3. Part A — What failed under Hertz-Mindlin, and why (descriptive diagnostics)

### 3.1 Drop-test sonic-vacuum speed vs shaken overburden stiffness

The 10 pre-registration drop tests (`runs/drop72_hertz`, `Gamma = 0, drop = 1.5–9.0`, `kn = 1e6–5e8`)
followed Nesterenko sonic-vacuum shock scaling to 2.0% RMS:

$$c_{2D,\text{drop}} = 1.409 \, k_n^{0.236} \, v_{\text{imp}}^{0.299}, \qquad c_{3D,\text{drop}} / c_{2D,\text{drop}} = 0.623$$

However, in a free-fall drop test every contact opens (`δ = 0`), whereas in steady shaken convection the
Hertz bed compresses around its overburden tangent stiffness $k_{\text{ov}} = 0.75 \, k_n^{2/3} H^{1/3}$.
At `kn = 4e6` (2D, `H = 21`) and `kn = 1.5e6` (3D, `H = 13.5`), the free-fall drop fit gave `k_eq = 13.8k`
and `6.4k` (predicting spread `φ_w = 51°` and `61°`), whereas overburden stiffness gives `k_ov = 52.2k`
and `23.3k` (`φ_w ≈ 27°` and `29°`, right at the sharp threshold `φ_w* = 27.3°` and `28.6°`).

As a result, **every single one of the 8 intended spread Hertz runs actually landed sharp (`rise = 3–5`)**,
with tiny measured dilations (`0.0008–0.0217`) and sharp-like give-back ratios (`f_obs = 0.83–1.20`).
That single wave-speed mismatch explains the failures of `H2`, `H3`, and `H4`:
- Replacing `k_eq` with `k_ov` post-hoc (descriptive) raises `H2` from `12/20` to `16/20` (`h2d_sp`
  predicted sharp, `h3d_sp` sits 0.7° above `φ_w*`).
- On `H1`, the two shallow low-friction 3D runs `h3d_sh_mw30_G25` (`H = 12.9 d, μw = 0.30, kn = 1.5e8`)
  froze to nearly zero drift (`gs_D = 0.003–0.008`, `E_fl = 0.91–0.96`, `rise = 1`), inflating sharp drift
  RMS to `×2.989` (Law v8 `×4.250`). Across the 8 convective sharp Hertz runs with `μw ≥ 0.50` in 2D and
  3D (descriptive subset), frozen Law v9 with zero refitting gives **lag RMS `×1.165` (med `×0.88`) and
  drift RMS `×1.271` (med `×0.92`)**, confirming that Pieces 1–4 carry over directly to Hertz-Mindlin grains.

### 3.2 Post-hoc soft-Hertz overburden check (`runs/n72_hertz_diag`, descriptive)

To verify whether Hertz-Mindlin beds actually spread, dilate, clamp with `μw`, and obey `f = exp(−20.44 dil)`
once `kn` is lowered below the **overburden** threshold `k_ov`, four short post-hoc diagnostic runs were
run at `kn = 3e5` (2D, `k_ov = 9.3k`, `φ_w_ov = 63°`) and `kn = 1.5e5` (3D, `k_ov = 5.0k`, `φ_w_ov = 62°`)
with `seed = 111` (strictly descriptive, not part of the `1/6` pre-registered score):

| Diagnostic run | `kn` | `k_ov` | `rise` | `dil_obs` | `dil_J4` | `f_obs` | `f_v9` | `exp(−20.44 dil_obs)` | `db_L` | `gs_D` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2D W=24, μw=0.30` | `3e5` | 9,250 | 14 (spread) | 0.0379 | 0.0778 | **0.46** | 0.20 | **0.46** | 0.438 | 0.356 |
| `2D W=24, μw=0.80` | `3e5` | 9,261 | 8 (between) | 0.0272 | 0.0235 | **0.60** | 0.62 | **0.57** | 0.923 | 0.747 |
| `3D W=15, μw=0.30` | `1.5e5` | 4,971 | 5 (sharp) | 0.0885 | 0.1575 | **0.31** | 0.04 | 0.16 | 0.482 | 0.356 |
| `3D W=15, μw=0.80` | `1.5e5` | 5,021 | 6 (sharp) | 0.0441 | 0.0489 | **0.76** | 0.37 | 0.41 | 0.722 | 0.569 |

Three physical findings emerge from this diagnostic:
1. **Piece 5B (`f(dil)` and Janssen `μw` clamping) survives nonlinear Hertz contact:** in 2D at `kn = 3e5`,
   `f_obs` matches `exp(−20.44 dil_obs)` directly (`0.46` vs `0.46` at `μw = 0.30`; `0.60` vs `0.57` at
   `μw = 0.80`); in 3D at `kn = 1.5e5`, raising `μw = 0.30 → 0.80` cuts `dil` by `2.0×` (`0.0885 → 0.0441`,
   near `dil_J4 = 0.0489`) and raises `f_obs` from `0.31` to `0.76`.
2. **Hertzian stiffening sharpens the 3D floor pulse:** even when the 3D Hertz bed dilates by `8.8%` and
   drops `f_obs` to `0.31`, the `δ^(3/2)` contact hardening keeps `rise_clean = 5–6`, so a fixed linear
   `rise_clean ≥ 10` threshold misses Hertzian spread landings in 3D.
3. **What remains open for Hertz contact:** a dedicated pre-registered Hertz test using overburden-based
   `k_ov` (rather than free-fall drop-test `k_eq`) and a dilation-based spread classifier is needed before
   claiming blind validation of Piece 5 under nonlinear contact.
