# 69 — Law v9: complete 5-piece settings-only physical model across the full historical corpus

This note assembles all five physical pieces of granular convection (Notes 46–68) into one single, zero-refit,
settings-only module (`analysis/law_v9.py`, API `predict_v9(dim, Gamma, omega, muw, mu, H, W, kn)`) and scores it as
one block across the entire historical archive (`results/law_v9_full_corpus.json`) against Law v8 (fitted baseline)
and Note 53 (Pieces 1–4 + elastic decompression slip with `f = 0.75` and Note 47's `X*`).

## 1. The five assembled pieces (zero refit)

| piece | replaces in Law v8 | physical model & frozen source |
|---|---|---|
| 1. Flight kinematics | `g(Γ)` | Exact inelastic bouncing-ball flight `g(Γ)`, `v_imp(Γ)`, `gap_rb(Γ, A)` (Notes 18, 46, 53) |
| 2. Wall-layer traction | `κ(μw)` | 2D and 3D rolling-wedge traction `κ(μw, μ, D)` with 3D ceiling `2 − π/2` (Notes 46, 49) |
| 3. Depth scaling & low-`Γ` slip | `0.89 · (H/30)^0.25` | Wall-layer momentum ODE with `K_fl(Γ)` (Notes 47, 49) + zero-parameter elastic decompression slip `ΔL_el` (Note 53) |
| 4. Sharp give-back | `1/(1 + (H·Aω/29)^1.25)` | Overburden-weighted Janssen + flight cage-breaking give-back `E(z)` (Notes 48, 50) |
| 5A. Landing crossover `X*` | `0.12` (2D), `0.09` (3D) | Pure-gravity delayed-takeoff ballistic fixed point `φ_T = max(φ_0, φ_L + dstop(gap_rb) − 2π)` (`dstop = 57° + 55°/(1 + gap_rb/2d)`), impact-takeoff collision `2.1 φ_w = Δφ_clear_FP` (Notes 66, 68) |
| 5B. Spread give-back `f` | `0.75` | `f = exp(−20.44 · dil_J4)` with unified 3-parameter 2D/3D Janssen dilation `dil_J4 = 0.2174 (v_imp²/H)/(1 + (L_D μw / W)²)` (`L_2D = 62.0 d`, `L_3D = 36.5 d`, Notes 62–65, 67) |

Drift prediction from settings alone: `drift = (L_fl + ΔL_el) · (1 − ((1 − w) + w · f) · E_sharp)`, where
`w = 1 / (1 + exp(−(φ_w / φ_w*_FP − 1) / 0.05))`.

## 2. Full-corpus scorecard (`results/law_v9_full_corpus.json`)

### A. 139-run historical drift corpus (`results/law_v7_check.json`) and `blind6` (Note 28)

| subset | `n` | Law v9 (5 physical pieces) | Note 53 (`f = 0.75, X*_47`) | Law v8 (fitted baseline) |
|---|---:|---:|---:|---:|
| **All historical runs** | `139` | **`×1.320`** (med `×1.003`) | `×1.346` (med `×1.007`) | `×1.319` (med `×0.999`) |
| 2D | `93` | `×1.330` (med `×1.022`) | `×1.354` | `×1.319` |
| **3D** | `46` | **`×1.300`** (med `×0.949`) | `×1.330` | `×1.317` |
| Sharp (`X ≤ X*_47`) | `100` | `×1.335` (med `×1.019`) | `×1.343` | `×1.326` |
| **Spread (`X > X*_47`)** | `39` | **`×1.282`** (med `×0.971`) | `×1.353` | `×1.299` (med `×0.899`) |
| **Low `Γ ≤ 2.35`** | `7` | **`×1.519`** (med `×1.154`) | `×1.535` | `×1.536` (med `×0.655`) |
| **`|drift| ≥ 0.05`** | `115` | **`×1.205`** (med `×0.981`) | `×1.208` | `×1.218` |
| **`|drift| ≥ 0.15`** | `80` | **`×1.147`** (med `×0.990`) | `×1.155` | `×1.165` |
| **`blind6` (independent 2D/3D)** | `9` | **`×1.121`** (med `×0.963`) | `×1.114` | `×1.250` (med `×0.941`) |

### B. Height-resolved give-back bands (`results/giveback_profile.json`)

- Interior bands (`n = 158`): **Law v9 `0.1053`** vs Law v8 `0.1133`.
- All bands (`n = 232`): **Law v9 `0.1110`** vs Law v8 `0.1242`.

### C. Post-Note-61 blind spread suites (`n62, n63, n64, n65, n67`, pooled `81` pairs / `46` convective spread drifts)

| metric | `n` | Law v9 | Note 65 / Note 53 | Law v8 / `f = 0.75` |
|---|---:|---:|---:|---:|
| Dilation `dil` RMS | `81` | **`0.0090`** | `0.0116` (`dil_65`) / `0.0164` (`dil_v`) | — |
| Spread factor `f` RMS | `81` | **`×1.428`** (`×1.247` from meas `dil`) | `×1.379` (`f_65`) | `×1.721` (`0.75`) |
| **Spread-run drift RMS (`n64+n65+n67`)** | `46` | **`×1.702`** (`n64 ×1.66, n65 ×1.89, n67 ×1.55`) | `×2.167` (`n53`) | `×2.112` (`v8`) |

### D. Complete landing-crossover archive (every clear landing in `runs/`, Notes 01–68, `Γ = 1.3–4.0`)

| subset | `n` | Law v9 (`X*_FP`) | Law v8 (`X*_47`) |
|---|---:|---:|---:|
| **All clear landings** | `989` | **`914/989 = 92.42%`** | `909/989 = 91.91%` |
| 2D | `761` | **`705/761 = 92.64%`** | `701/761 = 92.12%` |
| 3D | `228` | **`209/228 = 91.67%`** | `208/228 = 91.23%` |
| **Disagreements** | `17` | **`11/17 = 64.7%`** | `6/17 = 35.3%` |

## 3. Documented limits & open residuals

1. **Soft-`kn` lag boost in spread runs:** softening `kn` across `X*` raises flight lag `L` by a baseline `×1.35–1.5`
   (Notes 62–67), which is not yet added to `L_fl + ΔL_el` and leaves a `×0.62` median drift underprediction on very
   soft spread beds (`n64–n67`, though Law v9 still beats Law v8 `×1.70` vs `×2.11`).
2. **Wide shallow zero-drift trays (`W/H ≥ 1.5, μw = 0.15`, Note 67):** lose single-roll convection (`D_cy ≈ 0`,
   `L_r = 0.48`), marking the aspect-ratio boundary of the column dilation law.
3. **Low-`Γ` details:** stiff-vs-soft post-landing rebound give-back split at `Γ ≤ 2` (Note 53) and a `~23°`
   touchdown-to-peak offset at `Γ ≤ 1.5` (Note 68).
4. **Calibrated physical constants:** Law v9 is not zero-parameter from first principles; it keeps measured or
   calibrated physical constants (wall layer `λ = 2 d`, bulk share `0.82`, `K_fl(Γ)`, `μs = 0.35`, `c_2D/√kn = 0.629`,
   dilation slope `20.44`, `dil_J4` `(0.2174, 62.0, 36.5)`, collision ratio `2.1`, and `dstop` `(57°, 55°, 2 d)`).
