# 68 — Settings-only `X*(Γ, gap, D)` from the pure-gravity delayed-takeoff ballistic fixed point beats Note 47 blind (`4/5` strict pass)

Note 66 showed blind in 2D and 3D that crossing `X*(Γ, gap, D)` occurs when the impact pulse (`≈ 2.1 φ_w`) collides
with the next takeoff across the clearance window `Δφ_clear = (φ_0 + 2π) − kp`, flipping cycle-to-cycle
`gap(k) → φ_T(k+1)` memory from stabilizing to destabilizing. However, Note 66 used the measured sharp-control `kp`,
leaving `kp(Γ, gap)` open from settings alone.

Inspecting CM kinematics of Note 66 sharp controls suggested a pure-gravity (`g = 1.0`) dynamical fixed point for
`kp(Γ, gap)`: at high `Γ`, the finite stopping pulse `dstop` spills past `φ_0 = arcsin(1/Γ)`, delaying detachment to
`φ_T = max(φ_0, φ_L(Γ, φ_T) + dstop(gap_rb) − 2π)`
with bounded grain-roughness stopping width `dstop(gap_rb) = 57.0° + 55.0° / (1 + gap_rb / 2.0 d)`. Because the
floor is already decelerating at `φ_T > φ_0`, the bed launches later and slower (`v = A ω cos φ_T`), landing earlier
at a self-consistent fixed point `φ_L < 2π` even when a rigid ball's landing exceeds `φ_0 + 2π` (`Γ ≥ 3.3`). Across
all 208 existing sharp controls (`Γ = 1.5–3.4`, 2D and 3D), `cl_FP = (φ_0 + 2π) − φ_L` lowered clearance RMS from
`14.86°` (Note 47) to `5.98°` and classified `891/970 = 91.9%` of clear repo runs without `1/(Γ − 1)` or `π/4`.

Code and data:
- Pre-registered predictions and frozen scoring script, committed at `c401e3a` before any run started:
  `results/note68_predictions.json`, `analysis/xstar_ballistic_fp_blind.py`.
- Runs (52 fresh runs across 8 ladders × 2 seeds `91, 92`, `μ = μw = 0.5`, `e = ew = 0.8`):
  - `runs/n68` (32 runs, 2D, `W = 20`, 120 cycles): `Γ = 1.4` and `1.5` (`gap = 1.0 d`, `H = 32`); `Γ = 3.4` (`H = 18`,
    `gap = 0.8 d` vs `6.4 d`).
  - `runs/n68_3d` (20 runs, 3D, `W = 16`, `Ly = 5` periodic, 100 cycles): `Γ = 3.4` (`H = 16`, `gap = 0.8 d` vs
    `6.4 d`); `Γ = 2.0` null-shift control (`H = 16`, `gap = 1.0 d` vs `4.5 d`).
- Output: `results/xstar_ballistic_fp_blind.json`.

## 1. Strict pre-registered scores (`4/5` pass)

| criterion | mark set beforehand | pre-registered result |
|---|---|---|
| B1: settings-only `cl_FP` on all 16 sharp controls (`Γ = 1.4–3.4`, 2D & 3D) + positive shrinking clearance at `Γ = 3.4` | `RMS ≤ 10.0°`, `< N47`, `cl(3.4 g08) ≥ 25°`, shrink `≥ 7.5°` (2D & 3D) | **fail on `10°` bar**: `RMS = 12.78°` vs Note 47 `36.95°`; `Γ = 3.4` stays positive (`35.9°` 2D, `39.6°` 3D) and shrinks `+11.25°` (2D: `35.9° → 24.6°`) and `+7.50°` (3D: `39.6° → 32.1°`) |
| B2: 3D `Γ = 2.0` null-shift control vs 3D `Γ = 3.4` shrinkage | `|Δcl(2.0)| ≤ 7.5°` AND `< shrink(3.4)` | **PASS**: 3D `Γ = 2.0` shifts `0.0°` (`97.5° → 97.5°`), vs `+7.50°` shrinkage at 3D `Γ = 3.4` |
| B3: settings-only head-to-head classification on all 30 non-control clear runs | `acc_FP ≥ 80%` AND `> acc_47` | **PASS**: `25/30 = 83.3%` vs Note 47 `18/30 = 60.0%` |
| B4: head-to-head on all clear disagreement runs (`pred_FP ≠ pred_47`) | `n ≥ 4`, `FP > N47`, `≥ 65%` | **PASS**: `9/11 = 81.8%` (`9–2` across 6 disagreement settings, 2 seeds each) |
| B5: second blind replication of the `gap(k) → φ_T(k+1)` memory flip (`Γ = 1.4–3.4`) | sharp `r ≤ 0.15, lam ≥ −0.10`; spread `r ≥ 0.25, ≥ 70% +, lam ≤ −0.15` | **PASS**: sharp (`n = 30`) `med r = −0.092, lam = +0.067`; spread (`n = 16`) `med r = +0.431, 87.5% positive (14/16), lam = −0.404` |

**Ladder summary (2 seeds per level; bold = pre-designed disagreement band between `FP` and Note 47):**

| ladder | `cl_kp` (`cl_FP`) | `pw_FP` (`pw_47`) | level 1 (`ctrl`) | level 2 | level 3 | level 4 |
|---|---|---|---|---|---|---|
| `2d_G14_g10` | `150.6°` (`173.7°`) | `1.443` (`1.963`) | `p060`: `5, 5` (`−0.25`) | `p120`: `10, 9` (`−0.48`) | **`p165`: `16, 16` (`+0.40`) [FP]** | `p220`: `17, 17` (`+0.36`) |
| `2d_G15_g10` | `131.8°` (`155.7°`) | `1.294` (`1.571`) | `p055`: `5, 5` (`−0.12`) | `p110`: `12, 12` (`−0.56`) | **`p143`: `13, 14` (`+0.46`) [FP]** | `p185`: `16, 13` (`+0.53`) |
| `2d_G34_g08` | `35.9°` (`45.3°`) | `0.376` (`0.327`) | `p015`: `6, 6` (`−0.55`) | `p285`: `6, 7` (`−0.18`) | **`p035`: `8, 7` (`−0.14`) [FP]** | `p045`: `10, 9` (`+0.16`) |
| `2d_G34_g64` | `24.6°` (`29.5°`) | `0.245` (`0.327`) | `p015`: `5, 5` (`+0.23`) | `p021`: `7, 7` (`+0.25`) | **`p285`: `13, 15` (`+0.42`) [FP]** | `p035`: `17, 14` (`+0.48`) |
| `3d_G34_g08` | `39.6°` (`45.3°`) | `0.376` (`0.327`) | `p015`: `4, 4` (`−0.78`) | `p285`: `5, 5` (`−0.78`) | **`p035`: `5, 5` (`−0.26`) [FP]** | `p045`: `9, 6` (`+0.26`) |
| `3d_G34_g64` | `32.1°` (`29.5°`) | `0.245` (`0.327`) | `p015`: `3, 3` (`+0.10`) | `p021`: `4, 4` (`+0.23`) | **`p285`: `6, 5` (`+0.50`) [N47]** | `p035`: `18, 19` (`+0.49`) |
| `3d_G20_g10` / `g45` | `97.5°` / `97.5°` (`93.1°`) | `0.774` (`0.785`) | `p028`: `3, 3` / `3, 3` | — | — | — |

## 2. What the blind runs establish

1. **The settings-only ballistic fixed point beats Note 47 (`π/(4(Γ − 1))`) on the pre-designed disagreement runs (`B3` PASS `83.3% vs 60.0%`; `B4` PASS `9–2 = 81.8%` across 6 disagreement settings, 2 seeds each):**
   - **Low `Γ = 1.4` and `1.5` (`gap = 1.0 d`):** Note 47 diverges as `1/(Γ − 1)` (`pw*_47 = 1.963, 1.571`) and calls all `4/4` runs at `p165` (`Γ = 1.4`) and `p143` (`Γ = 1.5`) sharp; all `4/4` are spread (`rise = 13–16`, `r_gT = +0.34` to `+0.50`), matching `pw_FP = 1.443` and `1.294` (`4–0`).
   - **High `Γ = 3.4`, small `gap = 0.8 d` (2D and 3D):** Note 47 calls `pw = 0.35` spread while `FP` calls it sharp (`pw_FP = 0.376`); all `3/3` clear runs (`1` in 2D, `2` in 3D) are sharp (`rise = 5–7`, `3–0`).
   - **High `Γ = 3.4`, large `gap = 6.4 d` (2D and 3D):** Note 47 calls `pw = 0.31` sharp while `FP` calls it spread (`pw_FP = 0.245`); in 2D both seeds are spread (`rise = 13, 15`, `2–0`), while in 3D `rise` is still sharp (`6, 5`, so Note 47 wins `2–0` on `rise`, even though `r_gT` has already flipped to `+0.55, +0.45` before `rise` reaches `18, 19` at `p035`).
2. **Onset of the `gap/d` shift (`B2` PASS) and positive clearance at `Γ = 3.4`:**
   - At `Γ = 2.0` in 3D, where `φ_L + dstop < φ_0 + 2π`, raising `gap` `4.5×` shifts `cl_kp` by `0.0°` (`97.5° → 97.5°`).
   - At `Γ = 3.4`, where a rigid ball's clearance is negative (`−6.2°`), delayed takeoff keeps real beds at `cl_kp = 35.9°` (2D) and `39.6°` (3D) at `g08`, shrinking by `+11.25°` (2D) and `+7.50°` (3D) at `g64`.
   - `B1` missed its `≤ 10.0°` bar (`12.78°` vs Note 47 `36.95°`) because at `Γ = 1.4–1.5`, the floor-load peak `kp` sits `~23°` after touchdown (`150.6°` vs `173.7°` at `Γ = 1.4`, `131.8°` vs `155.7°` at `Γ = 1.5`), whereas `cl_FP` computes the touchdown clearance `(φ_0 + 2π) − φ_L`.
3. **Second blind replication of the `gap(k) → φ_T(k+1)` memory flip (`B5` PASS):**
   - At `Γ = 1.5`, `p110` (`pw = 1.10 < pw_FP = 1.294`) already has `rise = 12` from the wide elastic pulse (`1.1 rad = 63°`), yet its `gap → takeoff` memory is still stabilizing (`r_gT = −0.58, −0.53`). Crossing `pw_FP = 1.294` to `p143` (`pw = 1.42`) flips `r_gT` to `+0.50, +0.41`, locating the takeoff-collision flip near `pw_FP` across `Γ = 1.4–3.4`.

## 3. Consequences

- **The `X*` half of Piece #5 now has a blind-tested settings-only law** (`4/5` strict pass, beating Note 47 `83.3% vs 60.0%` and `9–2` across 11 clear disagreement runs, with the `~23°` touchdown-to-peak offset at `Γ ≤ 1.5` and the 3D `rise` lag behind `r_gT` documented).
- **Piece #5 as a whole is not yet fully blind-closed from settings:** while `X*` (this note) and `f` from *measured* `dil` (Notes 62–65, 67) are blind-confirmed, predicting `dil` from settings alone (`dil_J4`) failed its Note 67 blind test (`0/5`) and remains to be validated blind alongside the full drift model.
