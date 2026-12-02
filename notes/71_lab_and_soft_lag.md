# 71 — Frozen Law v9 against published 3D experiments, and diagnosis of the soft-bed lag bias

Two follow-up questions remained after Note 70's end-to-end blind test:

1. **Laboratory benchmark (zero tuning):** How does frozen Law v9 (`analysis/law_v9.py`) compare against
   Law v8 on the two published 3D experiments benchmarked in Note 32 — Yamada & Katsuragi (2014) and
   Garcimartín et al. (2002) — plus the existing 3D cylindrical DEM runs (`runs/cyl/*`)?
2. **Soft-bed lag bias:** Why did Law v9 underpredict spread-bed lag by median ×0.67 (and spread drift by
   ×0.57) on Note 70's soft-spring runs (`kn = 8.5k–45.8k`), while predicting spread lag with median
   ×1.037 (RMS ×1.195) on the 39 stiff-spring spread runs (`kn = 500k–1M`) in the 139-run historical
   corpus?

Scripts:
- `analysis/experiments_v9.py` → `results/experiments_v9.json`
- `analysis/soft_lag_diag.py` → `results/soft_lag_diag.json`

Nothing in `analysis/law_v9.py` is modified here. The 1-parameter soft-bed lag closure proposed in
Section 2 is calibrated strictly on Notes 64–65 and left as a candidate for pre-registered blind
testing in Note 72.

---

## 1. Frozen Law v9 against published 3D experiments (zero tuning)

### 1.1 Yamada & Katsuragi (2014)

Setup (`arXiv:1404.0136`, exact Note 32 grid): glass beads `d = 0.8 mm` (and `0.4 mm`), plexiglass
cylinders `R = 16.5, 37.5, 75 mm` (`W = 2R/d`), `H = 20, 50, 80, 110 mm`, `f = 50–300 Hz`, `Γ = 2–3.5`
(and stated point at `Γ = 4, f = 200 Hz, d = 0.8 mm, H = 50 mm, R = 37.5 mm`: measured `4.9 ± 0.6 mm/s`,
their power-law fit `3.16 mm/s`, `v/√(gd) = 3.6×10⁻³ · S^0.47 · L^0.82`).

Because they measure peak downward wall speed over depth (`v_zmax`), we report both Law v9's mid-depth
prediction (`z = 0.5 H`) and its upper-bed prediction (`z = 0.8 H`) from Piece 4 `E(z)` with zero free
parameters. For `"spread"` landings we evaluate Piece 5B `f_spread(dim=3, W=2R/d, μw, v_imp, H)` with
`ΔL_el = 0` so the comparison isolates spread give-back and Janssen container-radius clamping rather
than injecting an artificial soft spring.

**Stated point (`Γ = 4, f = 200 Hz, d = 0.8 mm, H = 50 mm, R = 37.5 mm`, measured `4.9 ± 0.6 mm/s`, fit `3.16 mm/s`):**

| μw | landing | Law v8 (mm/s) | Law v9 mid-depth (mm/s) | Law v9 `z = 0.8 H` (mm/s) |
|---|---|---:|---:|---:|
| 0.3 | sharp | 0.93 | 1.63 | 1.67 |
| 0.3 | spread | 1.26 | 1.64 | 1.68 |
| 0.5 | sharp | 1.41 | 2.75 | 2.80 |
| 0.5 | spread | 1.91 | 2.75 | 2.80 |

At `μw = 0.5`, Law v9 gives `2.75–2.80 mm/s` (about twice Law v8's `1.41 mm/s` and within 12% of their
fit `3.16 mm/s`, though still below the measured `4.9 ± 0.6 mm/s` because `Γ = 4` lies in the
multi-cycle regime and the experiment reports the wall peak).

**Full grid (`Γ = 2–3.5, f = 50–300 Hz, H = 20–110 mm, R = 16.5–75 mm`, `n = 288` per row):**

| d (mm) | μw | landing | Law v8 med (spread, RMS) | Law v9 mid med (spread, RMS) | Law v9 `0.8 H` med (spread, RMS) |
|---:|---:|---|---:|---:|---:|
| 0.8 | 0.3 | sharp | ×0.25 (×2.18, ×5.41) | ×0.37 (×1.73, ×3.36) | ×0.37 (×1.70, ×3.26) |
| 0.8 | 0.3 | spread | ×0.32 (×1.68, ×3.52) | ×0.38 (×1.70, ×3.17) | ×0.39 (×1.68, ×3.09) |
| 0.8 | 0.5 | sharp | ×0.39 (×2.18, ×3.78) | ×0.60 (×1.66, ×2.12) | ×0.61 (×1.65, ×2.06) |
| 0.8 | 0.5 | spread | ×0.49 (×1.68, ×2.45) | ×0.63 (×1.65, ×2.04) | ×0.64 (×1.64, ×2.01) |
| 0.4 | 0.3 | sharp | ×0.28 (×1.75, ×4.36) | ×0.28 (×1.55, ×3.92) | ×0.28 (×1.55, ×3.88) |
| 0.4 | 0.3 | spread | ×0.30 (×1.60, ×3.76) | ×0.28 (×1.56, ×3.87) | ×0.29 (×1.56, ×3.84) |
| 0.4 | 0.5 | sharp | ×0.42 (×1.75, ×2.99) | ×0.46 (×1.55, ×2.52) | ×0.46 (×1.56, ×2.50) |
| 0.4 | 0.5 | spread | ×0.46 (×1.60, ×2.58) | ×0.46 (×1.56, ×2.50) | ×0.46 (×1.57, ×2.49) |

Law v9 improves on Law v8 in 7 of 8 full-grid slices (and ties/trails slightly only on `d = 0.4 mm, μw = 0.3,
spread`: ×3.87 vs ×3.76). On the `A ≥ 0.05 d` tested-amplitude subset (`n = 348`), Law v9 improves on
Law v8 for sharp landings (`μw = 0.5`: RMS ×2.28 vs ×2.48; `μw = 0.3`: ×3.55 vs ×3.58) and is nearly tied
on spread landings (`μw = 0.5`: ×2.21 vs ×2.18).

**Why Law v9 closes the high-frequency gap (`d = 0.8 mm, μw = 0.5, sharp`):**

- **Frequency trend (`f = 50 → 300 Hz`):** Law v8's median ratio to Yamada's fit drops by a factor of 3.3
  from ×0.61 (`50 Hz`) to ×0.19 (`300 Hz`) as `A` falls below `0.05 d`. Law v9 stays nearly flat across
  the entire range: ×0.65 (`50 Hz`), ×0.64 (`70 Hz`), ×0.61 (`100 Hz`), ×0.59 (`150 Hz`), ×0.58 (`200 Hz`),
  ×0.57 (`300 Hz`) — a 14% variation over a 6× frequency span.
- **Power-law scaling (`v/√(gd) = C · S^a · L^b`):**
  - Yamada & Katsuragi (2014): `3.6 × 10⁻³ · S^0.47 · L^0.82`
  - Law v8 (sharp): `1.34 × 10⁻³ · S^0.90 · L^1.00`
  - Law v9 (mid, sharp): `4.06 × 10⁻³ · S^0.59 · L^0.71`
  - Law v9 (`0.8 H`, sharp): `4.93 × 10⁻³ · S^0.60 · L^0.67`
- **Remaining discrepancies:** Law v9 is still steeper in `Γ` than Yamada's fit (`×0.32` at `Γ = 2.0` to
  `×0.85` at `Γ = 3.5`), and on sharp landings it still lacks an explicit container-radius dependence in `L`
  (`R = 16.5 / 37.5 / 75 mm`: ratio `×0.86 / ×0.61 / ×0.46`). In real `0.8 mm` glass beads under mid-bed
  overburden `P = 150–800 Pa`, Walton Hertzian EMT gives `c_p ≈ 170–230 m/s`, putting `φ_w ≈ 4°–35°` at
  `50–100 Hz` (sharp) and `36°–105°` at `200–300 Hz, H = 50–110 mm` (spread); however, at `f ≥ 150 Hz`
  the impact speed `v_imp` is so small (`dil_J4 < 0.002`) that `f_spread ≈ 1` and sharp and spread speeds
  nearly coincide (`×0.60` vs `×0.63`).

### 1.2 Garcimartín et al. (2002) and 3D cylinder DEM runs

At `d = 0.5 mm, f = 110 Hz, R = 26 mm (W = 104 d), H = 20–70 d, μw = 0.5`:

| Γ | Law v8 sharp `max/min` | Law v9 mid sharp `max/min` | Law v9 upper-1/3 sharp `max/min` | Law v9 upper-1/3 spread `max/min` |
|---:|---:|---:|---:|---:|
| 2.0 | 1.16 | 1.42 | 1.36 | 1.16 |
| 2.5 | 1.09 | 1.26 | 1.23 | 1.38 |
| 3.0 | 1.10 | 1.25 | 1.30 | 1.63 |
| 3.5 | 1.15 | 1.24 | 1.29 | 1.60 |

Law v9 preserves the depth collapse of `v/(Aω·H)` across `H = 20–70 d` to within `23–36%` in the upper
third (sharp), rising smoothly with `Γ` (`×3.4` from `Γ = 2.0` to `3.5`). The collapse is looser than Law
v8's `9–16%` because Law v9's overburden give-back `E(z)` saturates faster at `H = 70 d` than Note 34's
linear `z·Aω/13.5` denominator.

On the 8 existing 3D cylindrical DEM runs (`runs/cyl/*`, Note 17), Law v9 gives RMS ×1.360 (median ×1.213)
vs Law v8's RMS ×1.377 (median ×1.034).

---

## 2. Diagnosis of the soft-bed lag bias

### 2.1 Why the 139-run corpus and Notes 64–70 disagreed

Comparing the 39 spread runs in `results/law_v7_check.json` against the 61 convective spread runs in Notes
64, 65, 67, and 70 resolves the apparent contradiction:

1. **Measurement difference accounts for only part of Note 70's ×0.57 drift ratio.** On Note 70 Part 1,
   per-flight `giveback_slow.flights` takes `largest_drop` on individual noisy flights (median `L_v9/L_obs
   = ×0.568`), whereas cycle-averaged `lagrangian.one` (`×0.694`) and Eulerian `drift_budget.budget`
   (`×0.667`) average across cycles before taking the drop. Even on the identical `drift_budget` metric,
   however, a real ×1.50 physical lag excess remains on soft spread beds.
2. **Stiff vs soft spring stiffness separates the two pools completely:**
   - Every single one of the 39 spread runs in `law_v7_check.json` has `kn = 500,000–1,000,000` (reaching
     `X > X*` via large `H = 40–78` or high `ω = 3–8` at `Γ = 3–4`). On those 39 stiff spread runs, Law v9
     gives `L_v9 / L_obs` median **×1.037**, RMS **×1.195**.
   - Every spread run in Notes 64, 65, 67, and 70 has soft springs `kn = 8,453–105,820` at `Γ = 1.9–2.8`.
     On those 61 runs, Law v9 gives `L_v9 / L_obs` median **×0.72**, RMS **×1.62**.
3. **Phase-resolved Eulerian split (`lg53.measure_eulerian` on Note 70's 12 pairs):**
   Comparing each spread run against its matched sharp partner (positive = larger downward wall lag):
   - `pre` (on-plate pre-takeoff decompression): **`+0.1184 d`**
   - `pUp` (on-plate upward motion after `pre`): **`+0.0220 d`**
   - `aPos` (in-flight ascent): `+0.0078 d`
   - `aNeg` (in-flight descent): `−0.0668 d`
   - Total `lag_E_tot` (including on-plate landing decompression): **`+0.1961 d`**

   Thus the excess lag does **not** happen in flight (`aPos + aNeg = −0.059 d`); it happens on the plate
   during landing/pre-takeoff elastic decompression, in the same physical window as Note 53's `ΔL_el`.
4. **Lateral Janssen clamping suppresses the lag boost just as it suppresses dilation:**
   - At fixed `kn = 45.8k, G = 2.7` in 3D (`n70_3d_W15`): at `μw = 0.30`, `L_sp − L_sh = +0.174 d`; at
     `μw = 0.85`, `L_sp − L_sh = −0.028 d` (zero boost).
   - At fixed `kn = 38.3k, G = 2.6` in 2D (`n65_2d`): at `W = 10, μw = 1.00`, `L_sp − L_sh = +0.01 d`
     (zero boost); at `W = 28, μw = 0.50`, `L_sp − L_sh = +0.43 d`.
   - Even at stiff `kn = 500k` (`H = 59, G = 3.0`), wide `W = 30` shows `+0.169 d` above `L_v9` while
     narrow `W = 14` shows `−0.044 d`.
   - At fixed `kn` and low wall friction `μw = 0.15` (`n67`), the excess shrinks again because a
     frictionless wall (`μw → 0`) cannot hold the wall layer back against the decompressing bulk.

### 2.2 Candidate 1-parameter physical closure (for blind testing in Note 72)

Combining the four physical ingredients above gives one boundary-condition-exact term:

$$\Delta L_{\text{sp}} = C_{\text{sp}} \, w_{\text{spread}} \, f_{\text{clamp}}(H, \mu_w, \mu) \, \Delta H_{\text{el}} \, \text{dil}_{J4} \, \sqrt{j_{\text{qs}}(\Gamma)}$$

where $\Delta H_{\text{el}} = H \, v_{\text{imp}} / c_D$ is the 1D Saint-Venant elastic impact compression
stroke of the bed, $f_{\text{clamp}}(H, \mu_w, \mu)$ is Note 50's overburden wall-clamping factor,
$\text{dil}_{J4}$ is Note 67's Janssen-clamped spread dilation, and $j_{\text{qs}}(\Gamma)$ is Note 06's
on-plate quiet-dwell fraction. This form vanishes in all four physical limits: sharp landings
($w_{\text{spread}} \to 0$), frictionless walls ($\mu_w \to 0 \Rightarrow f_{\text{clamp}} \to 0$), narrow
clamped boxes ($L_D \mu_w / W \gg 1 \Rightarrow \text{dil}_{J4} \to 0$), and high-$\Gamma$ no-dwell
cycles ($j_{\text{qs}} \to 0$).

Calibrating the single constant $C_{\text{sp}}$ strictly on Notes 64 and 65 (`n = 34` convective spread
runs) gives $C_{\text{opt}} = 67.2$; freezing $C_{\text{sp}} = 67.0$ and evaluating across all existing
datasets (descriptive retrospective check, **not** yet a blind test):

| Dataset | n | Status | Law v9 RMS (med) | Law v9 + `ΔL_sp` RMS (med) |
|---|---:|---|---:|---:|
| Notes 64+65 spread lag (`db`) | 34 | calibration | ×1.641 (×0.70) | ×1.245 (×1.01) |
| Note 67 spread lag (`db`) | 15 | retrospective | ×1.480 (×0.87) | ×1.367 (×1.16) |
| Note 70 spread lag (`db`) | 12 | retrospective | ×1.752 (×0.67) | ×1.222 (×1.02) |
| Note 70 spread drift (`gs`) | 12 | retrospective | ×1.896 (×0.57) | ×1.223 (×0.95) |
| 139-corpus stiff spread lag | 39 | retrospective | ×1.195 (×1.04) | ×1.203 (×1.06) |
| Full 139-corpus drift | 139 | retrospective | ×1.320 (×1.00) | ×1.320 (×1.02) |
| `blind6` drift | 9 | retrospective | ×1.121 (×0.96) | ×1.113 (×0.96) |

It also tracks the non-monotonic 3D depth scan at fixed `G = 2.6, φ_w = 45°, ΔH_el = 0.64 d` (`n64_3d`:
`H = 14 / 22 / 32 d`, observed `L_sp = 0.406 / 0.572 / 0.550` vs `L_v9 = 0.246 / 0.318 / 0.376` and
`L_cand = 0.456 / 0.571 / 0.631`).

Because `n67`, `n70`, and the 139-run corpus were inspected while diagnosing this bias, the numbers above
are strictly descriptive. Whether `ΔL_sp` generalizes to genuinely unseen soft-bed settings will be tested
in Note 72 under pre-registration alongside the Hertz-Mindlin contact-law test.
