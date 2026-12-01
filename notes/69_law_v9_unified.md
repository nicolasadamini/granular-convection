# 69 — Law v9: assembling the five physical pieces and scoring the existing archive

This note assembles all five physical pieces from Notes 46–68 into one settings-only module (`analysis/law_v9.py`,
API `predict_v9(dim, Gamma, omega, muw, mu, H, W, kn)`) with no new fits, and evaluates it across the existing
historical archive (`results/law_v9_full_corpus.json`) against Law v8 (fitted baseline) and Note 53 (Pieces 1–4 +
elastic decompression slip with `f = 0.75` and Note 47's `X*`).

Because most of the archive below was used during the development or calibration of one or more pieces (in particular,
`dil_J4` was fitted on Notes 51–65), **this note is an archive audit, not a blind test of Law v9**. A separate
pre-registered blind test of the complete Law v9 is needed to establish whether it beats Law v8 and Note 53 out of
sample.

## 1. The five assembled pieces (zero refit)

| piece | replaces in Law v8 | physical model & source | blind status |
|---|---|---|---|
| 1. Flight kinematics | `g(Γ)` | Exact inelastic bouncing-ball flight `g(Γ)`, `v_imp(Γ)`, `gap_rb(Γ, A)` (Notes 18, 46, 53) | exact |
| 2. Wall-layer traction | `κ(μw)` | 2D and 3D rolling-wedge traction `κ(μw, μ, D)` with 3D ceiling `2 − π/2` (Notes 46, 49) | blind-tested |
| 3. Depth scaling & low-`Γ` slip | `0.89 · (H/30)^0.25` | Wall-layer momentum ODE with `K_fl(Γ)` (Notes 47, 49) + elastic decompression slip `ΔL_el` (Note 53) | blind-tested (`lag`; `drift` partial at low `Γ`) |
| 4. Sharp give-back | `1/(1 + (H·Aω/29)^1.25)` | Overburden-weighted Janssen + flight cage-breaking give-back `E(z)` (Notes 48, 50) | blind-tested |
| 5A. Landing crossover `X*` | `0.12` (2D), `0.09` (3D) | Pure-gravity delayed-takeoff ballistic fixed point `φ_T = max(φ_0, φ_L + dstop(gap_rb) − 2π)` (`dstop = 57° + 55°/(1 + gap_rb/2d)`), `2.1 φ_w = Δφ_clear_FP` (Notes 66, 68) | blind-tested (`4/5` in Note 68; `9–2` on 11 disagreements) |
| 5B. Spread give-back `f` | `0.75` | `f = exp(−20.44 · dil_J4)` with `dil_J4 = 0.2174 (v_imp²/H)/(1 + (L_D μw / W)²)` (`L_2D = 62.0 d`, `L_3D = 36.5 d`, Notes 62–65, 67) | `f(dil)` blind-tested 5×; **`dil_J4(settings)` failed `0/5` in Note 67** |

Drift prediction from settings alone: `drift = (L_fl + ΔL_el) · (1 − ((1 − w) + w · f) · E_sharp)`, where
`w = 1 / (1 + exp(−(φ_w / φ_w*_FP − 1) / 0.05))`.

## 2. Archive scorecard (`results/law_v9_full_corpus.json`)

### A. 139-run historical drift corpus (`results/law_v7_check.json`) and `blind6` (Note 28)

On the full 139-run corpus, Law v9 **ties** fitted Law v8 (`×1.320` vs `×1.319`) while replacing empirical fits with
physical mechanisms. On `blind6` (`n = 9`), Law v9 (`×1.121`) beats Law v8 (`×1.250`) and sits slightly behind
Note 53 (`×1.114`).

| subset | `n` | Law v9 | Note 53 (`f = 0.75, X*_47`) | Law v8 (fitted baseline) |
|---|---:|---:|---:|---:|
| All historical runs | `139` | `×1.320` (med `×1.003`) | `×1.346` (med `×1.007`) | `×1.319` (med `×0.999`) |
| 2D | `93` | `×1.330` (med `×1.022`) | `×1.354` | `×1.319` |
| 3D | `46` | `×1.300` (med `×0.949`) | `×1.330` | `×1.317` |
| Sharp (`X ≤ X*_47`) | `100` | `×1.335` (med `×1.019`) | `×1.343` | `×1.326` |
| Spread (`X > X*_47`) | `39` | `×1.282` (med `×0.971`) | `×1.353` | `×1.299` (med `×0.899`) |
| Low `Γ ≤ 2.35` | `7` | `×1.519` (med `×1.154`) | `×1.535` | `×1.536` (med `×0.655`) |
| `|drift| ≥ 0.05` | `115` | `×1.205` (med `×0.981`) | `×1.208` | `×1.218` |
| `|drift| ≥ 0.15` | `80` | `×1.147` (med `×0.990`) | `×1.155` | `×1.165` |
| `blind6` (independent 2D/3D) | `9` | `×1.121` (med `×0.963`) | `×1.114` | `×1.250` (med `×0.941`) |

### B. Height-resolved give-back bands (`results/giveback_profile.json`)

- Interior bands (`n = 158`): Law v9 `0.1053` vs Law v8 `0.1133`.
- All bands (`n = 232`): Law v9 `0.1110` vs Law v8 `0.1242`.

### C. Spread suites from Notes 62–67: in-sample (`n62–n65`) vs out-of-sample blind (`n67`)

Because `dil_J4` was fitted on Notes 51–65, `n62–n65` are **in-sample** for `dil_J4` and `f_v9`. Only `n67` (`14`
strict valid pairs, where Note 67 scored `0/5` strict) is an out-of-sample blind check of `dil_J4`:

| subset & status | `n_dil` / `n_drift` | `dil` RMS (`v9` / `n65` / `n63`) | `f` RMS (`v9` / `n65` / `0.75` / meas `dil`) | spread drift RMS (`v9` / `n53` / `v8`) |
|---|---:|---|---|---|
| `n62–n65` (in-sample for `dil_J4`) | `67` / `32` | `0.0082` / `0.0084` / `0.0154` | `×1.393` / `×1.337` / `×1.745` / `×1.233` | `×1.764` / `×2.159` / `×2.139` (`n64+n65`) |
| `n67` (**out-of-sample blind**, `0/5` strict) | `14` / `14` | `0.0121` / `0.0209` / `0.0205` | `×1.576` / `×1.554` / `×1.603` / `×1.307` | `×1.553` / `×2.184` / `×2.049` (med `×0.649`) |

### D. Complete landing-crossover archive (every clear landing in `runs/`, Notes 01–68, `Γ = 1.3–4.0`)

Note: runs from Notes 01–66 were inspected to calibrate `dstop(gap_rb)` (208 sharp controls); Note 68 (`n = 52`) is
the only out-of-sample blind test for `X*_FP`.

| subset | `n` | Law v9 (`X*_FP`) | Law v8 (`X*_47`) |
|---|---:|---:|---:|
| All clear landings | `989` | `914/989 = 92.42%` | `909/989 = 91.91%` |
| 2D | `761` | `705/761 = 92.64%` | `701/761 = 92.12%` |
| 3D | `228` | `209/228 = 91.67%` | `208/228 = 91.23%` |
| Disagreements | `17` | `11/17 = 64.7%` | `6/17 = 35.3%` |

## 3. Documented limits & open residuals

1. **Unvalidated `dil_J4(settings)`:** `dil_J4` failed its `0/5` blind test in Note 67 and needs a clean full-model
   blind test (Note 70).
2. **Soft-`kn` lag boost in spread runs:** softening `kn` across `X*` raises flight lag `L` by `×1.35–1.5` (Notes
   62–67), which is not modeled in `L_fl + ΔL_el` and leaves a `×0.62–0.65` median drift underprediction on soft
   spread beds (`n64–n67`).
3. **Wide shallow zero-drift trays (`W/H ≥ 1.5, μw = 0.15`, Note 67):** lose single-roll convection (`D_cy ≈ 0`,
   `L_r = 0.48`), marking the aspect-ratio boundary of the column dilation law.
4. **Low-`Γ` details:** stiff-vs-soft post-landing rebound give-back split at `Γ ≤ 2` (Note 53) and a `~23°`
   touchdown-to-peak offset at `Γ ≤ 1.5` (Note 68).
5. **Calibrated physical constants:** Law v9 is not zero-parameter from first principles; it keeps measured or
   calibrated constants (`λ = 2 d`, bulk share `0.82`, `K_fl(Γ)`, `μs = 0.35`, `c_2D/√kn = 0.629`, dilation slope
   `20.44`, `dil_J4` `(0.2174, 62.0, 36.5)`, collision ratio `2.1`, and `dstop` `(57°, 55°, 2 d)`).
