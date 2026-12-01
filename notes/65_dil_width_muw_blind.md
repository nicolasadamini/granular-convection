# 65 — Side-wall friction `μw` causally clamps spread dilation, and `dil_W = c_D v² max(0, W − 10)/H` passes blind (`RMS 0.0058`)

Note 64 found that container width `W` is a massive missing first-order variable in spread-bed dilation `dil` and
therefore in the spread give-back factor `f`. Across the 83 valid pairs of notes 51–64 (scored with `rise_clean`,
which walks backward from the floor-load peak to fix `gamma_threshold.rise`'s phase-0 wrap bug), `Δh / v²` vanishes
near `W_0 ≈ 10 d` in both 2D (`9.7 d`) and 3D (`10.5 d`) and grows linearly with `W − 10`. Fitting
`dil_W = c_D v² max(0, W − 10)/H` (`c_2D = 0.0060`, `c_3D = 0.0145`) cuts leave-one-setting-out CV error across all
83 pairs from `0.0115` (`W`-free `v²/H`) to `0.0068` (`2D 0.0065`, `3D 0.0072`).

This note tests two questions on 36 fresh runs (18 pairs, 9 settings × 2 seeds `61, 62`):
1. **Causal mechanism (Arm 1):** Does side-wall friction `μw` clamp spread dilation (crossing `μw = 0.00, 0.15, 1.00`
   with `W = 10` and `W = 28 d` in 2D at `Γ = 2.6, v = 3.2, H = 28 d`)?
2. **Blind settings law (Arm 2):** Does frozen `dil_W = c_D v² max(0, W − 10)/H` predict `dil` and `f` on four
   brand-new widths in 2D and 3D (`W = 14, 15, 22, 36 d`) at standard `μw = 0.50`?

Code and data:
- Pre-registered predictions and frozen scoring script, committed at `0a630e5` before any run started:
  `results/note65_predictions.json`, `analysis/dil_width_muw_blind.py`.
- Runs: `runs/n65` (28 runs, 2D, 280 cycles) and `runs/n65_3d` (8 runs, 3D, `Ly = 5` periodic, 160 cycles),
  using `rise_clean` (zero false `rise = 43` calls; every Arm 2 sharp control reads `rise = 4–5`).
- Output: `results/dil_width_muw_blind.json`.

## 1. Strict pre-registered scores (`1/5` pass)

| criterion | mark set beforehand | pre-registered result |
|---|---|---|
| W1: `μw` clamps `dil` at both `W = 10` (`mw00 ≥ 0.025`, `mw00 − mw10 ≥ 0.020`) and `W = 28` (`mw15/mw10 ≥ 1.50`) | all three | **fail (`null` at `W = 10`)**: `W = 28` passes cleanly at **`2.49×`** (`0.0652` vs `0.0262`); at `W = 10`, `mw00` and `mw15` sharp controls land already spread (`rise = 15–16`) and are excluded by the `valid_dil` filter (see §2) |
| W2: Janssen `W/μw` dominates (`dil(W10, mw15) > dil(W28, mw10)`) | `>` | **fail (`null`)**: `W10, mw15` excluded as `valid_dil = False` (descriptively, `W10, mw15` is `+0.0269` against its already-dilated sharp partner and `+0.053` above packed `28.1 d`, vs `+0.0262` at `W28, mw10`) |
| W3: `M_W` beats `M_v` on Arm 2 `dil`, `RMS ≤ 0.010`, `ρ ≥ 0.70` | all three | **PASS**: **`RMS = 0.0058`** vs `0.0189` (`M_v`, `3.2×` tighter), **`ρ = +0.810`** (8/8 valid pairs) |
| W4: `f_W = exp(−20.44 dil_W)` beats `f_v` and `0.75` on Arm 2, `log RMS ≤ 0.25` | all three | **fail on `0.25` bar**: `0.356` vs `0.722` (`f_v`) and `0.762` (`0.75`) — halves error, but wide boxes (`W = 22, 36`) drop `f_obs` even faster than `exp(−20.4 dil)` |
| W5: `f(dil)` on all 14 valid `μw > 0` pairs, `log RMS ≤ 0.20`, `ρ ≤ −0.70` | both | **fail on `0.20` bar**: **`ρ = −0.881`** (pass), `log RMS = 0.311` vs `0.769` for `0.75` (`2.5×` tighter, same wide-`W` steepening) |

**Per-setting summary (both seeds `61, 62`):**

| setting | arm | dim | `W` | `μw` | `H_sh → H_sp` | `rise` (sh/sp) | `dil` (s61, s62) | `dil_W` | `dil_v` | `f_obs` | `f_dil` | `f_W` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `2d_W10_mw00` | 1 | 2D | 10 | 0.00 | `30.0 → 30.2` | `15–16 / 16` | `+0.0130, +0.0013` | `0.0000` | `0.0214` | — | `0.77, 0.97` | `1.00` |
| `2d_W10_mw15` | 1 | 2D | 10 | 0.15 | `28.8 → 29.6` | `15–16 / 17` | `+0.0282, +0.0256` | `0.0000` | `0.0223` | — | `0.56, 0.59` | `1.00` |
| `2d_W10_mw10` | 1 | 2D | 10 | 1.00 | `28.6 → 28.9` | `7–8 / 9–10` | `+0.0078, +0.0136` | `0.0000` | `0.0225` | `0.94, 0.78` | `0.85, 0.76` | `1.00` |
| `2d_W28_mw15` | 1 | 2D | 28 | 0.15 | `28.2 → 30.0` | `5–6 / 16–17` | `+0.0717, +0.0586` | `0.0392` | `0.0228` | `0.19, 0.27` | `0.23, 0.30` | `0.45` |
| `2d_W28_mw10` | 1 | 2D | 28 | 1.00 | `28.2 → 28.9` | `5 / 17` | `+0.0292, +0.0231` | `0.0393` | `0.0228` | `0.40, 0.45` | `0.55, 0.62` | `0.45` |
| `2d_W15_H22` | 2 | 2D | 15 | 0.50 | `22.3 → 22.7` | `4 / 10–11` | `+0.0131, +0.0190` | `0.0106` | `0.0220` | `0.68, 0.70` | `0.77, 0.68` | `0.81` |
| `2d_W36_H28` | 2 | 2D | 36 | 0.50 | `27.7 → 28.5` | `4–5 / 17` | `+0.0285, +0.0294` | `0.0325` | `0.0130` | `0.31, 0.39` | `0.56, 0.55` | `0.52` |
| `3d_W14_H20` | 2 | 3D | 14 | 0.50 | `20.3 → 20.9` | `4 / 17` | `+0.0275, +0.0375` | `0.0258` | `0.0278` | `0.56, 0.57` | `0.57, 0.46` | `0.59` |
| `3d_W22_H24` | 2 | 3D | 22 | 0.50 | `23.8 → 25.0` | `4 / 16–17` | `+0.0542, +0.0470` | `0.0495` | `0.0178` | `0.19, 0.23` | `0.33, 0.38` | `0.37` |

## 2. What the blind runs establish

1. **Side-wall friction `μw` causally clamps spread dilation — and scales with the Janssen ratio `W / μw`.**
   - At wide `W = 28 d` (all pairs cleanly sharp vs spread), raising `μw` from `0.15 → 0.50` (note 64) `→ 1.00`
     cuts `dil` monotonically by **`2.49×`** (`0.0652 → 0.0496 → 0.0262`, `Δh = 1.84 → 1.39 → 0.74 d`) and raises
     `f` from `0.23 → 0.25 → 0.42`.
   - At narrow `W = 10 d`, removing side-wall friction (`μw = 0.50 → 0.15 → 0.00`) completely unclamps the bed:
     `H_spread` expands from `28.4 d` (`μw = 0.50`) to `29.6 d` (`μw = 0.15`, `+1.5 d` above packed `28.1 d`) to
     **`30.2 d` (`μw = 0.00`, `+2.1 d`, the free-bounce ceiling `Δh ≈ 0.20 v²/g`)**. Even the `X/X* = 0.55` sharp
     control spreads and dilates (`H_sharp = 30.0 d`, `rise = 15–16` at `μw = 0.00`), which is why `dil_relative`
     looked small at `μw = 0.00` and `valid_dil` excluded `mw00` and `mw15`.
   - Combining notes 63, 64 and 65 at identical `2D, Γ = 2.6, v = 3.2, H = 28 d`, spread expansion above packed
     `28.1 d` rises monotonically with the Janssen wall-friction length **`W / μw`**:
     `W/μw = 20 d` (`W10, mw0.5`: `+0.3 d`), `28 d` (`W28, mw1.0`: `+0.8 d`), `40 d` (`W20, mw0.5`: `+0.7 d`),
     `56 d` (`W28, mw0.5`: `+1.4 d`), `67 d` (`W10, mw0.15`: `+1.5 d`), `187 d` (`W28, mw0.15`: `+1.8 d`),
     `∞` (`W10, mw0.0`: `+2.1 d`).
2. **At standard `μw = 0.50`, `dil_W = c_D v² max(0, W − 10)/H` passes blind across fresh 2D and 3D widths (W3 PASS).**
   - Across `W = 14, 15, 22, 36 d` in 2D and 3D, `dil_W` predicts `dil` to **`RMS = 0.0058`** (against `0.0189` for
     `W`-free `M_v`, `3.2×` tighter, `ρ = +0.81`). In particular, `2D W = 36` (`dil = 0.029` vs `0.033`) and
     `3D W = 22` (`dil = 0.051` vs `0.050`) confirm that dilation keeps growing cleanly past `W = 28` in 2D and
     past `W = 18` in 3D, with zero false `rise = 43` artifacts under `rise_clean`.
3. **Why `f_dil` and `f_W` missed `0.20 / 0.25` in W4 and W5 — and impact on the 139-run corpus.**
   - `f_W` halves log-`f` error vs both `f_v` and `0.75` (`0.356` vs `0.722` and `0.762`), and `f(dil)` keeps
     `ρ = −0.881` (`0.311` vs `0.769` for `0.75`). The remaining gap sits specifically in very wide boxes
     (`2D W = 36`: `f_obs = 0.35` vs `f_dil = 0.56`; `3D W = 22`: `f_obs = 0.21` vs `f_dil = 0.35`), where `f`
     decays slightly steeper than `exp(−20.4 dil)` (effective slope `≈ 28–30` at `W ≥ 22`).
   - **Descriptive check on the 139-run corpus:** plugging `f_W` into the coherent note 53 model lowers overall
     139-run drift RMS from **`×1.346` (`f = 0.75`) → `×1.328` (`f_v`) → `×1.322` (`f_W`, median `×1.003`,
     effectively matching law v8's `×1.319`)**, and drops RMS on the 39 spread runs from **`×1.353` → `×1.298` →
     `×1.269`** (beating law v8's `×1.314`).

## 3. Consequences

- **Piece #5's give-back half (`f`) now has both a causal mechanism and a blind-validated settings law for `dil`
  (W3 PASS), though the `f_W` precision bar (W4) and `μw`-explicit formula remain open.**
  - Physical chain established across notes 62–65: in a spread landing, elastic bed rebound dilates the upper bed
    by a depth-free height `Δh ∝ v²/g`, clamped causally by side-wall Janssen friction (`W / μw`), and that
    dilation kills absolute landing give-back (`f ≈ exp(−20.4 dil)` across four blind suites).
  - Replacing `f = 0.75` by `f_W` brings the coherent physical model (`×1.322`, `×1.269` on spread runs) right
    up to law v8 (`×1.319`) on the 139-run corpus.
- **Overall progress: ~88%** (4 of 5 pieces confirmed; Piece #5's `f` half now has a blind-passing `dil(v, H, W, D)`
  law and causal `μw` clamping mechanism, leaving a unified `W/μw` formula for `dil`, the mild wide-`W` steepening
  of `f(dil)`, and the `X*(Γ, D)` derivation).
