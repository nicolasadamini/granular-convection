# 53 — On-plate elastic decompression slip at low Γ: zero-parameter model and blind 2D/3D test

After notes 46–52, the coherent physical model (`note50_Kn06`, `f = 0.75`) trailed law v8 across the 139-run
corpus (`×1.366` vs `×1.319`, `3D ×1.398` vs `×1.317`), with 40% of the total squared log-error gap coming from
just 7 runs at `Γ ≤ 2.3` (`×1.804` vs `×1.536`; lag RMS `×2.091` vs `×1.390`; and `×4.46` lag / `×4.31` drift
across the broader 30-run `Γ = 1.5–2.25` pool in `depth49`, `gx40`, `ex43`, `xstar51`).

Note 49 attributed the low-`Γ` deficit to "pre-takeoff slip." Phase-resolved inspection of the existing runs
shows that on stiff low-`Γ` beds (`X ≤ 0.08`, such as `s_G2`, `d_G2`, `d49_G18_H30`), pre-takeoff slip is
actually **zero** (`0.000 d`). Instead, the excess slip is a single **elastic-column decompression mechanism**
controlled by the round-trip acoustic wave phase `φ_w = 2 H ω / c_D` and the quiet on-plate dwell `j_qs(Γ)`:
- At moderate `φ_w ≈ 0.25–0.45` (deep stiff beds at `Γ = 1.5–2.0`), the impact compression wave reflects off
  the free top and rebounds the core upward *after* landing (`300°–330°`) while post-impact Janssen overburden
  pressure clamps the wall layer, adding `0.03–0.05 d` of downward wall slip (`pUp`) that vanishes at `H = 10`
  and at `Γ ≥ 2.4`.
- At larger `φ_w ≈ 0.55–1.2` (soft or high-`ω` low-`Γ` beds such as `c_G2w4`, `a_w6_G2`, `gx40`, `ex43`,
  `xstar51`), the same elastic decompression wave shifts later in phase and merges into takeoff (`0°–60°`),
  producing pre-takeoff slip (`pre > 0`) and a spring-loaded launch velocity `v_to > 0` that amplifies the
  middle excursion (`ex/gap_ball = 1.3–4.4`, recovering notes 43–44).

Code and data:
- Pre-registered predictions (committed at `a51e68a` before any DEM run started):
  `results/note53_predictions.json`
- Scoring script: `analysis/low_gamma_elastic_slip.py` → `results/low_gamma_elastic_slip.json`
- Fresh blind DEM runs (20 runs, 2 seeds `s11, s12` on every 2D and 3D setting): `runs/lowg53/` (14 runs) and
  `runs/lowg53_3d/` (6 runs).

## 1. Zero-parameter elastic decompression slip model

Adding the elastic decompression slip to Note 49's in-flight lag `L_fl(K_n06)` introduces **zero new fitted
parameters** — every ingredient is reused verbatim from Notes 06, 47, 49, and 50:

$$L_{\text{tot}} = L_{\text{fl}}(K_{\text{n06}}) + \Delta L_{\text{el}}, \qquad \Delta L_{\text{el}} = f_{\text{clamp}}(H, \mu_w, \mu) \cdot j_{\text{qs}}(\Gamma) \cdot \frac{v_{\text{imp}}(\Gamma)}{\omega} \cdot \phi_{\text{eff}}(\Gamma, X, D)$$

where:
- `v_imp(Γ) = (Γ / ω) |cos(φ_ld) − (cos(φ_to) − Δφ_fl / Γ)|` is the exact inelastic-ball impact speed;
- `φ_w = 2 H ω / c_D` is the round-trip elastic wave phase, using Note 47's EMT wave speeds `c_2D = 0.629 √kn`
  and `c_3D = c_2D / √(69/40) = 0.4789 √kn`;
- `φ_eff = φ_w / (1 + φ_w / (2 π j_qs(Γ)))` is the dwell-limited wave phase (reduces to `φ_w` when `φ_w ≪ 2 π j_qs`,
  giving the full round-trip elastic stroke `v_imp · 2 H / c_D`, and saturates smoothly at the quiet on-plate
  dwell `2 π j_qs` when `φ_w` is large);
- `j_qs(Γ)` is Note 06 / Note 49's quiet on-plate dwell fraction (`0.71` at `Γ = 1.5`, `0.51` at `1.8`, `0.39`
  at `2.0`, `0.16` at `2.5`, `0.023` at `3.0`, `0` at `Γ ≥ 3.2`), turning `ΔL_el` off automatically at `Γ ≥ 3`;
- `f_clamp(H, μ_w, μ) = R_hold / (1 + R_hold)` with `R_hold = H² / (6 z_J²)` and `z_J = 2 / (K_0 min(μ_w, μ, 0.35))`
  from Note 50 is the mid-bed Janssen overburden clamping probability (vanishing as `H → 0`, `μ_w → 0`, or `μ → 0`).

Net drift uses Note 50's overburden give-back evaluated at `L_tot`, unchanged:

$$d_{\text{net}} = L_{\text{tot}} \cdot \bigl(1 - [(1 - w) + 0.75\,w]\, E_{\text{n50}}(H/2, H, L_{\text{tot}}, \mu_w, \mu)\bigr).$$

## 2. Pre-registered blind 2D and 3D DEM test (`runs/lowg53`, `runs/lowg53_3d`)

Ten fresh settings (7 in 2D, 3 in 3D, all below `X*` with `X/X* = 0.12–0.95`), two independent seeds (`s11, s12`)
each (20 runs total, `cycles = 100`, `avg_from = 40`, `e = ew = 0.8`). Primary metrics fixed before the runs:
2-seed means of `lag_L` and `drift_L` from `lagrangian.one`. Secondary Eulerian `lag_E_tot` and per-seed
`max/min` scatter ratios are shown alongside.

| setting | dim | Γ | ω | H | kn | μ | `lag_L` (seed ratio) | N53 | N50 | v8 | `drift_L` (seed ratio) | N53 | N50 | v8 | `lag_E` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `lg_kn25e5` | 2D | 1.8 | 2 | 28.5 | 2.5e6 | 0.50 | **0.089** (`×1.28`) | 0.083 | 0.060 | 0.096 | **0.065** (`×1.54`) | 0.045 | 0.032 | 0.047 | 0.115 |
| `lg_kn5e5` | 2D | 1.8 | 2 | 28.5 | 5.0e5 | 0.50 | **0.092** (`×1.74`) | 0.109 | 0.060 | 0.096 | **0.047** (`×2.48`) | 0.059 | 0.032 | 0.047 | 0.139 |
| `lg_kn1e5` | 2D | 1.8 | 2 | 28.7 | 1.0e5 | 0.50 | **0.148** (`×1.10`) | 0.160 | 0.060 | 0.096 | **0.068** (`×1.52`) | 0.088 | 0.032 | 0.047 | 0.182 |
| `lg3d_kn15e5` | 3D | 1.8 | 2 | 27.8 | 1.5e6 | 0.50 | **0.099** (`×1.04`) | 0.094 | 0.059 | 0.095 | **0.075** (`×1.13`) | 0.049 | 0.030 | 0.046 | 0.136 |
| `lg3d_kn12e4` | 3D | 1.8 | 2 | 27.7 | 1.2e5 | 0.50 | **0.146** (`×1.11`) | 0.168 | 0.059 | 0.095 | **0.093** (`×1.10`) | 0.090 | 0.030 | 0.046 | 0.193 |
| `lg_H12_soft` | 2D | 1.8 | 2 | 11.9 | 1.0e5 | 0.50 | **0.044** (`×1.33`) | 0.047 | 0.033 | 0.077 | **0.008** (`×56.6`) | 0.009 | 0.006 | 0.022 | 0.060 |
| `lg_H46_soft` | 2D | 1.8 | 2 | 46.1 | 1.0e5 | 0.50 | **0.436** (`×1.05`) | 0.286 | 0.078 | 0.108 | **0.302** (`×1.11`) | 0.220 | 0.059 | 0.068 | 0.526 |
| `lg_mu15_soft` | 2D | 1.8 | 2 | 28.4 | 1.0e5 | 0.15 | **0.049** (`×1.28`) | 0.090 | 0.058 | 0.096 | **0.001** (`×3.14`) | 0.020 | 0.012 | 0.047 | 0.075 |
| `lg_G16_soft` | 2D | 1.6 | 2 | 33.7 | 1.5e5 | 0.50 | **0.110** (`×1.20`) | 0.143 | 0.036 | 0.062 | **0.049** (`×1.33`) | 0.089 | 0.022 | 0.031 | 0.148 |
| `lg3d_G18_w3` | 3D | 1.8 | 3 | 25.9 | 2.0e5 | 0.50 | **0.058** (`×1.10`) | 0.074 | 0.025 | 0.042 | **0.033** (`×1.12`) | 0.036 | 0.012 | 0.015 | 0.079 |

### Strict evaluation of pre-registered criteria (`1 / 4` passed; `4 / 4` lag halves passed)

- **P1 (2D stiffness knockout at `Γ = 1.8, H ≈ 28.6`): FAIL (lag passes, drift fails).**
  - Lag: monotonic `0.089 < 0.092 < 0.148`, ratio **`×1.67`** (`≥ 1.45` PASS; N50 and v8 predict `×1.00`).
  - Drift: `0.065 → 0.047 → 0.068`, ratio **`×1.05`** (`< 1.45` FAIL; 2D seed scatter on `lg_kn5e5` is `×2.48`).
- **P2 (3D stiffness knockout at `Γ = 1.8, H ≈ 27.8`, 2 seeds each): FAIL (lag and RMS pass, drift ratio fails).**
  - Lag: `0.099 → 0.146`, ratio **`×1.48`** (`≥ 1.40` PASS, >4× larger than the `×1.04–1.11` 3D seed scatter;
    N50 and v8 predict `×1.00`); 3D pair lag RMS **`×1.11`** vs N50 `×2.09` and v8 `×1.36`.
  - Drift: `0.075 → 0.093`, ratio **`×1.25`** (`< 1.40` FAIL, though larger than `×1.10–1.13` 3D seed scatter);
    3D pair drift RMS **`×1.34`** vs N50 `×2.77` and v8 `×1.84`.
- **P3 (Overburden clamping knockout at `Γ = 1.8, kn = 1e5`): PASS.**
  - Depth jump `H46 / H12`: **`×9.87`** (`≥ 3.5` PASS; N50 predicts `×2.36`, v8 `×1.40`). Note `lg_H46_soft`
    (`X/X* = 0.95`) also crossed into spread landing (`rise = 10.5`, `pre = 0.100`), explaining why `lag_L = 0.436`
    exceeded the saturated prediction `0.286`.
  - Low grain-friction clamping knockout `μ = 0.15 / μ = 0.50`: `lag_L` dropped from `0.148` to `0.049`
    (**ratio `0.33`**, `≤ 0.78` PASS; N50 predicts `0.97`, v8 `1.00`), and `drift_L` collapsed from `0.068` to
    `0.001` (`ratio 0.02`). This causally confirms that grain-grain friction `μ` (Janssen overburden clamping)
    controls the low-`Γ` elastic slip.
- **P4 (Overall blind accuracy): FAIL (lag passes cleanly, drift fails due to `lg_mu15_soft = 0.001 d`).**
  - All 10 settings `lag_L` RMS: **Note 53 `×1.314`** (`≤ 1.35` PASS; `×1.304` at measured `H`; `lag_E` `×1.331`)
    vs **Note 50 `×2.345`** and **Law v8 `×1.813`**.
  - Pre-registered 9 settings `drift_L` RMS: **Note 53 `×2.631`** (`> 1.40` FAIL) vs Note 50 `×3.256` and Law v8
    `×3.939`. Almost all of that error comes from the single near-zero `lg_mu15_soft` run (`drift_L = 0.001 d`
    vs predicted `0.020 d`, a `×20` ratio). Diagnostically excluding that single `0.001 d` run (8 settings),
    Note 53 scores **`×1.398` (`med = 1.04`)** vs Note 50 **`×2.657` (`med = 0.42`)** and Law v8 **`×2.029`
    (`med = 0.62`)**.

### Why `drift_L` missed on P1 and P2: post-landing vs pre-landing elastic phase split

Inspecting the phase decomposition (`aPos`, `pUp`, `pre`, and `E_L`) of the stiff vs soft `kn` pairs explains
both `P1` and `P2` drift failures cleanly:

| run | dim | kn | `aPos` | `pUp` (post-land) | `pre` (pre-takeoff) | `lag_L` | `E_L` meas | `E_n53` pred | `drift_L` |
|---|---|---|---|---|---|---|---|---|---|
| `lg_kn25e5` | 2D | 2.5e6 | 0.067 | **0.019** | 0.000 | 0.089 | **0.27** | 0.46 | 0.065 |
| `lg_kn1e5` | 2D | 1.0e5 | 0.107 | 0.035 | **0.007** | 0.148 | **0.54** | 0.45 | 0.068 |
| `lg3d_kn15e5` | 3D | 1.5e6 | 0.062 | **0.042** | 0.000 | 0.099 | **0.24** | 0.48 | 0.075 |
| `lg3d_kn12e4` | 3D | 1.2e5 | **0.120** | 0.018 | **0.021** | 0.146 | **0.36** | 0.46 | 0.093 |

In 3D (where seed scatter is only `×1.04–1.13`), softening `kn` by `12.5×` shifted the elastic decompression
pulse directly from *after* landing (`pUp = 0.042, pre = 0.000` at stiff `kn = 1.5e6`) to *before* landing
(`pUp = 0.018, pre = 0.021, aPos = 0.120` at soft `kn = 1.2e5`), confirming the phase-shift mechanism. However:
- When the elastic decompression happens **after** main landing (stiff `kn`), the rebound slip `pUp` bypasses
  main-landing give-back and undoes part of it, dropping apparent `E_L` to `0.24–0.27` (raising stiff-`kn`
  drift from `0.045–0.049` to `0.065–0.075`).
- When it shifts forward **into takeoff** (soft `kn`), the extra slip arrives *before* main landing and undergoes
  normal Note 50 give-back (`E_L = 0.36–0.54`).

Because the Note 53 formula applied `(1 − E_n50)` equally to all of `ΔL_el`, it predicted `lag_L` accurately
across both regimes (`×1.314` over 10 settings, `×1.11` on the 3D pair) while under-predicting stiff-`kn`
drift and compressing the `drift_L` stiffness contrast.

## 3. Full 139-run corpus, prior blind tests, and frozen extended low-Γ pool

**Which of these numbers are tests.** The model was written after inspecting existing low-`Γ` runs (the
introduction names `s_G2`, `d_G2`, `d49_G18_H30`, `c_G2w4`, `a_w6_G2`, `gx40`, `ex43` and `xstar51`). Scores on
those runs are therefore descriptive, not tests: this covers the 7 corpus runs at `Γ ≤ 2.3`, the 30-run extended
low-`Γ` pool (`depth49`, `gx40`, `ex43`, `xstar51`), and partly `depth49` (which contains `d49_G18_H30`). The only
pre-registered test of note 53 is the 20-run blind suite of section 2. `blind6` (`Γ = 2.4–3.3`, 9 runs) and
`gb50` were not among the inspected runs, so they are fair out-of-sample checks, though not pre-registered for
this note. On the 7 corpus runs at `Γ ≤ 2.3`, note 53 ties law v8 (`×1.535` vs `×1.536`) rather than beating it.


| benchmark | Law v8 (fitted) | Note 50 (`note50_Kn06`) | **Note 53 (zero new params)** |
|---|---|---|---|
| **All 139 corpus (drift)** | `×1.319` | `×1.366` | **`×1.346`** (`2D ×1.354`, **`3D ×1.330`**) |
| **Corpus `Γ ≤ 2.3` (n = 7, drift; in-sample)** | `×1.536` (`3D ×1.656`) | `×1.804` (`3D ×2.236`) | **`×1.535`** (**`3D ×1.591`**) |
| **Corpus `Γ ≤ 2.3` (n = 7, lag; in-sample)** | `×1.390` | `×2.091` | **`×1.359`** |
| **All 139 corpus (lag)** | `×1.183` | `×1.284` | **`×1.210`** |
| **`blind6` (n = 9, drift)** | `×1.250` | `×1.172` | **`×1.114`** |
| **Note 49 `depth49` (n = 9, lag; partly in-sample)** | `×1.504` | `×1.262` | **`×1.127`** |
| **Note 50 `gb50` (n = 9, E RMSE)** | `0.1980` | `0.0767` | **`0.0774`** |
| **Height bands (158 interior / 232 all)** | `0.1133 / 0.1242` | `0.1054 / 0.1111` | **`0.1053 / 0.1110`** |
| **Extended low-`Γ` (`Γ ≤ 2.3`, n = 30 lag / 28 drift; in-sample)** | `×3.345 / ×3.702` | `×4.458 / ×4.307` | **`×1.363 / ×1.346`** |

## 4. What this changes

- **Mechanism confirmed for lag, incomplete for drift:** The zero-parameter elastic decompression term
  `f_clamp · j_qs · (v_imp / ω) · φ_eff` is causally backed in both 2D and 3D by blind `kn` knockouts
  (`×1.67` in 2D, `×1.48` in 3D against `×1.04–1.11` 3D seed scatter) and by the `H` (`×9.87`) and low-`μ`
  (`0.33`) overburden-clamping knockouts, achieving `×1.314` blind lag RMS across all 10 settings (vs `×2.345`
  Note 50, `×1.813` Law v8). The `×1.363` on the 30-run extended low-`Γ` pool is in-sample (those runs shaped
  the model) and only shows that the formula describes the runs it was built from.
  Two caveats on `P3`: `lg_H46_soft` was set at `X/X* = 0.95` and crossed into spread landing, which inflates
  the depth jump; and the low-`μ` drop rests on one setting (2 seeds), measured `0.33` against `0.56` predicted.
- **Coherent model progress:** With zero new fitted parameters, the coherent model improves from `×1.366` to
  `×1.346` on all 139 runs (`3D ×1.398 → ×1.330`; on the 7 in-sample `Γ ≤ 2.3` runs `×1.804 → ×1.535`, a tie with
  Law v8's `×1.536`), improves the out-of-sample `blind6` to `×1.114` (9 runs) and the partly in-sample `depth49`
  to `×1.127`, and leaves Note 50's height bands untouched. It still
  trails Law v8 overall (`×1.346` vs `×1.319`), now split between small-`L` / spread-landing `E_n50` at
  `Γ ≥ 2.8` and the stiff-vs-soft elastic rebound give-back split uncovered here.
- **Overall accounting of Law v8's 5 pieces:** Unchanged — **4 of 5 pieces confirmed, Piece #5 (`X*` and spread
  give-back factor) partial**; the low-`Γ` lag extension is confirmed on lag and partial on drift (`1 / 4` strict
  pre-registered pass).
