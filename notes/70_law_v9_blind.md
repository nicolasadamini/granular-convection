# 70 — End-to-end blind test of Law v9 vs Law v8 and Note 53 (`2/5` strict pass)

Note 69 assembled all five physical pieces (Notes 46–68) into `analysis/law_v9.py` with zero refit, noting that the
existing archive mixed in-sample calibration sets (`n62–n65` for `dil_J4`, Notes 01–66 for `dstop`) and that an
out-of-sample blind test of the complete Law v9 was required.

This note tests `analysis/law_v9.py` end-to-end against Law v8 (fitted baseline) and Note 53 (`f = 0.75`, `X*_47`)
on 32 fresh 2D and 3D runs across 10 never-before-run settings inside the convective column domain (`H ≥ W`,
`μw ∈ [0.30, 0.85]`):
- **Part 1 (24 runs = 6 fresh sharp/spread settings × 2 seeds `101, 102`):** drift, `dil_J4`, and `f_J4` across 2D
  and 3D, low and mid `Γ = 1.9–2.7`, widths `W = 15–24`, and fresh `μw` contrasts in both 2D (`W = 24`, `μw = 0.30`
  vs `0.80`) and 3D (`W = 15`, `μw = 0.30` vs `0.85`). All 12 pairs passed the sharp/spread validity cut (zero
  excluded runs).
- **Part 2 (8 runs = 4 fresh `X*` disagreement settings × 2 seeds `101, 102`):** head-to-head `X*_FP` vs `X*_47` at
  `Γ = 1.45` (`gap = 1.2 d`, 2D) and `Γ = 3.3` (`gap = 5.5 d` in 2D; `gap = 0.7 d` in 2D and 3D).

Code and data:
- Pre-registered predictions and frozen scoring script, committed at `57bf262` before any run started:
  `results/note70_predictions.json`, `analysis/law_v9_blind.py`.
- Runs: `runs/n70` (18 runs, 2D) and `runs/n70_3d` (14 runs, 3D, `Ly = 5` periodic); batch logs in `runs/n70.batchlog`
  and `runs/n70_3d.batchlog`.
- Output: `results/law_v9_blind.json`.

## 1. Strict pre-registered scores (`2/5` pass)

| criterion | mark set beforehand | pre-registered result |
|---|---|---|
| V1: Part 1 drift (all 24 runs) beats Law v8 & Note 53, `RMS ≤ ×1.55`, sharp `≤ ×1.30` | all four | **fail on absolute bars**: Law v9 `×1.943` beats Note 53 `×2.176` and Law v8 `×2.438` (sharp: `×1.990` vs `×1.990` and `×2.260`), but exceeds `×1.55` / `×1.30` |
| V2: Part 1 spread drift (12 runs) strictly beats Law v8 & Note 53 | both | **PASS**: Law v9 `×1.896` (med `×0.574`) vs Note 53 `×2.357` (med `×0.518`) and Law v8 `×2.614` (med `×0.375`) |
| V3: Part 1 `dil_J4` `RMS ≤ 0.012`, beats `dil_65` & `dil_v`, `ρ ≥ 0.75`, fresh 2D & 3D `μw` clamping | all | **fail on `0.012` and `0.75` bars**: `RMS = 0.0180` beats `dil_65` (`0.0326`) and `dil_v` (`0.0352`); `ρ = 0.741`; both fresh `μw` clamps pass (`2D W24: 0.0578 vs 0.0245`; `3D W15: 0.1070 vs 0.0239`) |
| V4: Part 1 `f_J4` `≤ log(1.45)` & beats `f_65`, `0.75`; `f(dil)` `≤ log(1.30)` & `ρ ≤ −0.75` | all | **fail on absolute log-RMS bars**: `f_v9` `0.420` (`×1.522`) beats `f_65` (`0.681`, `×1.976`) and `0.75` (`0.820`, `×2.270`), exceeding `log(1.45) = 0.372`; `f(dil)` gives `ρ = −0.804 ≤ −0.75` and `log-RMS = 0.344` (`> 0.262`) |
| V5: Part 2 `X*_FP` beats `X*_47` on clear disagreement runs with `≥ 75%` | all | **PASS**: `7/7 = 100%` for Law v9 vs `0/7 = 0%` for Law v8 (`1` run classed `between`) |

**Part 1 per-setting means (2 seeds each; all 12 pairs valid):**

| setting | `dil` | `dil_v9` | `dil_65` | `f_obs` | `f_v9` | `f_65` | `sh D_obs` (`v9` / `v8`) | `sp D_obs` (`v9` / `n53` / `v8`) |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `2D W16 mw0.40 G1.9` | `0.0123` | `0.0129` | `0.0073` | `0.647` | `0.768` | `0.862` | `0.0267` (`0.0881` / `0.0773`) | `0.3062` (`0.2070` / `0.2099` / `0.0954`) |
| `2D W24 mw0.30 G2.5` | `0.0578` | `0.0475` | `0.0294` | `0.226` | `0.379` | `0.548` | `0.0501` (`0.0911` / `0.1192`) | `0.4817` (`0.1797` / `0.1345` / `0.1413`) |
| `2D W24 mw0.80 G2.5` | `0.0245` | `0.0143` | `0.0292` | `0.526` | `0.746` | `0.551` | `0.2852` (`0.2697` / `0.2417`) | `0.6208` (`0.3433` / `0.3425` / `0.2862`) |
| `3D W15 mw0.30 G2.7` | `0.1070` | `0.0671` | `0.0343` | `0.168` | `0.254` | `0.496` | `0.0235` (`0.0517` / `0.0866`) | `0.3068` (`0.1389` / `0.0821` / `0.1107`) |
| `3D W15 mw0.85 G2.7` | `0.0239` | `0.0191` | `0.0337` | `0.833` | `0.676` | `0.502` | `0.1997` (`0.1812` / `0.1822`) | `0.3157` (`0.2567` / `0.2403` / `0.2318`) |
| `3D W18 mw0.50 G2.1` | `0.0206` | `0.0259` | `0.0281` | `1.091` | `0.589` | `0.563` | `0.1131` (`0.0772` / `0.0870`) | `0.2910` (`0.1672` / `0.1460` / `0.1102`) |

**Part 2 `X*` disagreement runs (2 seeds each):**
- `2D G1.45 g1.2 p150` (`pw = 1.48`, `pw_v9 = 1.366`, `pw_47 = 1.745`): `rise = 14, 14` (`spread`, `2/2` Law v9).
- `2D G3.30 g5.5 p290` (`pw = 0.31`, `pw_v9 = 0.269`, `pw_47 = 0.341`): `rise = 13, 9` (`spread`, `between`; `1/1` clear Law v9).
- `2D G3.30 g0.7 p365` (`pw = 0.36`, `pw_v9 = 0.397`, `pw_47 = 0.341`): `rise = 7, 7` (`sharp`, `2/2` Law v9).
- `3D G3.30 g0.7 p365` (`pw = 0.36`, `pw_v9 = 0.397`, `pw_47 = 0.341`): `rise = 5, 5` (`sharp`, `2/2` Law v9).

## 2. What the blind test establishes and what remains open

1. **Out-of-sample ranking:** across all 32 fresh runs (zero exclusions in Part 1), Law v9 beats both Law v8 and
   Note 53 on every relative comparison tested: overall drift (`×1.94` vs `×2.18` and `×2.44`), spread drift
   (`×1.90` vs `×2.36` and `×2.61`, `V2` PASS), dilation (`0.0180` vs `0.0326` and `0.0352`), spread factor `f`
   (`×1.52` vs `×1.98` and `×2.27`), and `X*` disagreements (`7/7` vs `0/7`, `V5` PASS).
2. **Clean 3D `μw` clamping without excluded controls:** keeping `μw ≥ 0.30` eliminated Note 67's pre-landing
   pedestal (`rise = 3–4` on every 3D sharp control). At fresh `3D W = 15`, raising `μw` from `0.30` to `0.85` cut
   `dil` by `4.48×` (`0.1070 → 0.0239`) and raised `f_obs` by `4.96×` (`0.168 → 0.833`); at fresh `2D W = 24`,
   raising `μw` from `0.30` to `0.80` cut `dil` by `2.36×` (`0.0578 → 0.0245`) and raised `f_obs` by `2.33×`
   (`0.226 → 0.526`).
3. **Why three absolute bars (`V1`, `V3`, `V4`) missed:**
   - **Sharp small-drift sensitivity (`V1`):** the three low-`μw` / low-`Γ` sharp controls had tiny net drift
     (`0.024–0.050 d/cyc`, `E = 0.77–0.86`), amplifying `~0.10` errors in `E` into `×2–×3` drift ratios (`sharp RMS = ×1.99`);
     on the three larger-drift sharp controls (`D_obs = 0.11–0.29`), Law v9 was within `10–32%`.
   - **Unmodeled soft-`kn` lag boost (`V1`, `V2`):** spread runs still sit at median `×0.57` because the baseline
     `×1.4–1.5` lag increase when crossing `X*` is not yet included in `L`.
   - **3D low-`μw` dilation amplitude (`V3`):** `3D W15 mw30` reached `dil = 0.1070` (`dh/v² = 0.226`, already
     above the shared-`A_free = 0.2174` ceiling of `dil_J4`), accounting for most of `dil_J4`'s `0.0180` RMS; `ρ`
     was `0.741` (vs `0.75`).
   - **Low-`Γ` rebound split (`V4`):** `3D W18 mw50 G21` gave `f_obs = 1.091` (`E_sh = 0.291 < E_sp = 0.318`), the
     same low-`Γ` stiff-rebound give-back split noted in Note 53, which lifted `f_dil` log-RMS from `~0.20` to
     `0.344` and `f_v9` to `0.420`.
