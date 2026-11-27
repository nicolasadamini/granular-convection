# 48 — Two-part model for the give-back length ℓ0 = 13.5: flight cage-breaking and Janssen wall hold

**Summary.** The local give-back law of note 34, E(z) = 1 / (1 + z·Aω / 13.5), leaves one fitted number (ℓ0 = 13.5) and predicts that E(z) does not depend on wall friction μw. Causal phase-switched friction tests in `sim/dem.c` (`mu_land`, `muw_land`; archived in `runs/ko48_land`) show that landing give-back is governed by two separate mechanisms: one already locked in during flight, and one acting during the stop:

    E(z) = E_cage(z) · E_hold(z)
         = [ 1 / (1 + (z / H) · lag_ode / (d / 2)) ] · [ (1 − exp(−z / z_J)) / (z / z_J) ]

with Rankine–Janssen wall-layer screening length

    z_J = λ / (K_a(φ) · μ_eff),   K_a = (1 − sin φ) / (1 + sin φ),   tan φ = μ_s = min(μ, 0.35),   μ_eff = min(μw, μ_s).

Here λ = 2 d is the measured wall shear-layer width (notes 04 and 43) and μ_s = 0.35 is the standard literature plateau for the quasi-static internal friction of frictional disks and spheres (μ ≥ 0.3; MiDi 2004, da Cruz et al. 2005, Peyneau & Roux 2008). Because K_a(φ)·tan(φ) sits near its flat maximum 1/(3√3) = 0.192 across μ_s ∈ [0.30, 0.70], z_J stays near **11.35 d** for all μ, μw ≥ 0.35 in both 2D and 3D without fitting a new number on convection data.

- **Pre-registered blind test** (`results/note48_predictions.json`, committed at `65ef865` before running 12 new 2D and 3D simulations in `runs/gb48` and `runs/gb48_3d`): **4 of 4 criteria pass**, and the model is closer than note 34 on **7 of 7 settings** (overall RMSE `0.0986` vs `0.1533`). At fixed Aω = 2.00, raising μw from 0.35 to 1.00 drops E_L by **0.291 in 2D** and **0.186 in 3D** (`0.516 → 0.331` vs predicted `0.488 → 0.337`), whereas note 34 predicted no change. Note that the four criteria mainly tested the sign and size of these shifts against a zero-shift rival; absolute errors still reach `0.15` on `gb_mid_mw035` and `0.19` on `gb_hiom_H43`.
- **Combined model (notes 46–48) vs law v8:** replacing law v8's fitted blocks gives **about the same accuracy with fewer fitted numbers** — slightly worse on all 139 runs (`rms ×1.36` vs `×1.32`) and on all 232 height bands (`0.129` vs `0.124`), tied on the 158 interior bands (`0.1136` vs `0.1133`) and on drifts ≥ 0.05 (`×1.21` vs `×1.22`), and slightly better on the 9-run `blind6` set (`×1.21` vs `×1.25`, inside the `×1.16` seed scatter of note 30).

Scripts: [`analysis/giveback_l0.py`](../analysis/giveback_l0.py) → [`results/giveback_l0.json`](../results/giveback_l0.json), and [`analysis/knockouts_46_48.py`](../analysis/knockouts_46_48.py) → [`results/knockouts_46_48.json`](../results/knockouts_46_48.json).

---

## 1. Causal knockouts (`runs/ko48_land`, `sim/dem.c`)

To see why single-mechanism theories failed in notes 34–39, we added optional landing-window friction flags (`mu_land`, `muw_land`, active over bins 36–47 and 0–3) and snapshot-drop support (`snap`, `vimp_drop`, `g_drop`) to `sim/dem.c`. All runs are archived in `runs/ko48_land` and verified by `analysis/knockouts_46_48.py`:

1. **480-bin stop timing (`runs/finestop`):** Because the wall layer lagged by −lag during flight, it hits the floor first (11–25 of 480 bins ahead of the bulk). All of the give-back occurs between wall impact and bulk stop, equal at every height to `gb(z) = v_imp · (t_stop_bulk(z) − t_stop_wall(z))`. Note 35's kn-independent stop-front speed (73–216 d/√(d/g)) is a Rankine–Hugoniot compaction shock `c = v_imp / ε_dil`, not an elastic wave.
2. **Width and flat-bed start:** E does not depend on box width W = 6–60 d. Starting from a flat settled bed (`runs/ko48_land/tr_w2_ref`), E stays near 0 while packing rises (φ_0 = 0.785 → 0.807) and jumps to its steady value (0.38) in cycles 10–14 as soon as φ_0 reaches jamming (0.809), while the top surface is still flat (heap = +0.02 d). Heaping is not needed; jamming incompressibility is.
3. **Lateral profile:** Across x at mid-height (`runs/ko48_land/swap_ref05`), row 0 (x ∈ [0, 1 d]) carries lag = 0.509 d, gb = 0.215 d, drift = 0.294 d (E = 0.42), while row 1 (x ∈ [1, 2 d]) gives back 87% (drift = 0.023 d) and x > 2 d recovers 76–100%. Almost all permanent drift is trapped in the single row touching the wall.
4. **Switching all friction off at landing (`mu_land = 0`, `muw_land = 0`, identical flight):** Even with zero wall and grain friction during landing, E(z) still drops sharply when the flight lag is large (`runs/ko48_land`, plus a fresh verification run `verify_ld0` from `sim/dem.c`):

| frictionless-landing run (`mu_land = muw_land = 0`) | Γ, ω, μw, H | lag_L | E_L | E_cage pred |
|---|---:|---:|---:|---:|
| `ld0_w2_g2` | 2, 2, 0.5, 28.2 | 0.159 | 0.95 | 0.86 |
| `ld_mw0_mu00` | 3, 2, 0.5, 28.8 | 0.375 | 0.70 | 0.72 |
| `verify_ld0` (fresh `sim/dem.c` check) | 3, 2, 0.5, 29.0 | 0.376 | 0.69 | 0.72 |
| `ld0_w2_mw150` | 3, 2, 1.5, 28.7 | 0.595 | 0.55 | 0.57 |
| `ld0_w2_H58` | 3, 2, 0.5, 56.5 | 0.613 | 0.65 | 0.68 |
| `ld_mw0_mu00_w1` | 3, 1, 0.5, 29.5 | 1.301 | 0.27 | 0.39 |

   Dropping a real pre-landing snapshot (`runs/ko48_land/snap_w1.txt`, `w1d_v10_mu0`) onto a floor at small speed v_imp = 1.0 with μ = μw = 0 reproduces the height decay (1.06 → 0.62 → 0.53 → 0.42 → 0.17), showing that the first mechanism is already set by the grain positions before impact. Doubling H from 29 to 57 d at zero landing friction (`ld0_w2_H58`) leaves E_L = 0.65 (instead of 0.24 with friction on).
5. **Landing-only friction sweeps (identical flight μ = μw = 0.5, Γ = 3, ω = 2, H ≈ 29 d; `runs/ko48_land`):**
   - Varying `mu_land` (with `muw_land = 0.5`): E_L = 0.823 (0.00), 0.629 (0.10), 0.499 (0.15), 0.489 (0.25), 0.356 (0.35), 0.338 (0.50).
   - Varying `muw_land` (with `mu_land = 0.5`): E_L = 0.605 (0.00), 0.476 (0.02), 0.449 (0.08), 0.392 (0.20), 0.338 (0.50), 0.440 (1.50; not reproduced, see below).
   - Both μ and μw at landing are needed to hold the wall layer down. If `mu_land = 0`, wall grains spin freely and get squeezed upward by the landing bulk (v_w = +0.31, E_L = 0.823). If `muw_land = 0`, the wall layer is also squeezed upward (v_w = +0.21, E_L = 0.605). With both active, v_w stays ≤ 0 and the stop-time gap `t_stop_bulk(z) − t_stop_wall(z)` shrinks with height z, saturating above μ, μw ≈ 0.35.
6. **Which simulator made these runs.** Of the 23 archived runs in `runs/ko48_land`, only `verify_ld0` was made with the committed `sim/dem.c`. The other 22 come from earlier builds that did not write the landing-friction setting into their `.meta` files: for example `lmu2_015`, `lmu2_035` and `lmw3_150` have identical `.meta` files, and the `ld0_*` runs switched the wall friction off with `wph1/wph2` (wall friction on only from 30° to 270°). Their run names are the only record of the landing setting. Fresh controls with the committed `sim/dem.c` (same seed, time step and settings as `verify_ld0`, landing setting recorded in `.meta`; checked by `analysis/knockouts_46_48.py`):

| control run | landing setting | E_L fresh | E_L archived |
|---|---|---:|---:|
| `verify_ref` | none (μ = μw = 0.5) | 0.344 | 0.338 (`swap_ref05`) |
| `verify_ld0` | `mu_land = muw_land = 0` | 0.690 | 0.700 (`ld_mw0_mu00`) |
| `verify_lmu015` | `mu_land = 0.15` | 0.534 | 0.499 (`lmu2_015`) |
| `verify_lmw000` | `muw_land = 0` | 0.587 | 0.605 (`ld_mw0_mu05`) |
| `verify_lmw150` | `muw_land = 1.5` | 0.356 | 0.440 (`lmw3_150`) |

   Four of five agree within 0.035. The rise at `muw_land = 1.5` is not reproduced: the fresh run stays at the reference value, which fits the saturation above μw ≈ 0.35 better. The flight lag of these controls stays within 0.376–0.432 (reference 0.419), so the landing window (bins 36–47 and 0–3, which also covers the first bins of the takeoff push) changes the flight only slightly.

### Rejected hypotheses
1. *Inward corner motion during landing:* inward shift happens during flight, not landing.
2. *Pure landing-friction hold without flight cage-breaking:* ruled out by `ld_mw0_mu00_w1` (E_L = 0.27 at zero landing friction).
3. *Impact speed or gravity during landing:* ruled out by snapshot drops at v_imp = 1.0, g = 0, μ = μw = 0.
4. *Surface heaping / history:* ruled out by `tr_w2_ref` (full E = 0.38 with a flat top surface).
5. *Differential flight dilation ε_w − ε_b:* across 42 sharp 2D and 3D runs, `(ε_w − ε_b) H / lag ≈ 1.00` identically (mass conservation).
6. *Inertial-number dilatancy:* wrong sign in ω.
7. *Simple 3μ plateau shift at landing:* ruled out by `runs/q36` (μ = 0.20 at μw = 0.50 still has E = 0.75 despite 3μ = 0.60 > μw).
8. *Single-parameter 1/(1 + z·lag/c):* off by ×2.2 across lag = 0.28 → 1.30 d.

---

## 2. The two-part model

### Part 1: In-flight steric cage survival E_cage(z)
During flight, a wall grain slips past its bulk neighbour by a pair slip s_pair. Trajectory tracking on `runs/ko48_land` shows that grains slipping by less than d/2 stay inside their steric cage and snap back up on frictionless compaction, whereas grains crossing the equator saddle (s_pair > d/2) undergo a permanent neighbour swap.

In a disordered bed (uniform random starting offset in [−d/2, +d/2]), crossing a saddle of half-period d/2 is a constant-hazard Poisson process with survival exp(−s / (d/2)). Across wall grains, individual slips are roughly exponential (measured sd/mean ≈ 1.0) with local mean s_bar(z) ≈ (z/H)·lag_ode (matching the measured bottom-to-top rise s_pair/lag = 0.35 → 0.65 and the one-row jump 1 − exp(−d/λ) = 0.393 at λ = 2 d). Averaging exp(−s/(d/2)) over p(s) = (1/s_bar)·exp(−s/s_bar) gives:

    E_cage(z) = 1 / (1 + (z / H) · lag_ode / (d / 2)).

On the 20 interior bands of the 5 frictionless-landing runs (pure Part 1), this gives **RMSE = 0.0858, bias = +0.018**.

### Part 2: At-landing Rankine–Janssen wall-layer hold E_hold(z)
During landing, every slice dz' between the floor (0) and height z pushes upward to close the wall-bulk lag. To reach height z, the push from z' travels distance z − z' along the frictionally clamped wall layer of thickness λ = 2 d, attenuating as exp(−(z − z') / z_J). Integrating from 0 to z and dividing by the frictionless push gives the Janssen column average:

    E_hold(z) = (1 / z) · ∫_0^z exp(−(z − z') / z_J) dz' = (1 − exp(−z / z_J)) / (z / z_J).

Shear can slip either at the wall (μw) or inside the granular shear band (internal friction μ_s = tan φ), so μ_eff = min(μw, μ_s). With Rankine active ratio K_a = (1 − sin φ)/(1 + sin φ):

    z_J = λ / (K_a(φ) · μ_eff).

Across the published quasi-static range of frictional disks and spheres (μ_s = 0.30 → 0.38), K_a·tan φ varies by less than ±5%, locking z_J at **11.35 d** (for λ = 2 d, μ_s = 0.35) in both 2D and 3D.

Why note 34's 1/(1 + z·Aω/13.5) looked right: at small Aω (small lag), E_cage ≈ 1 and E_hold dominates; at large Aω (large lag), E_cage pulls E(z) down further. Over Aω = 1–3 at μw = 0.5, the product looks similar to 1/(1 + z·Aω/13.5), while also predicting that higher μw lowers E by increasing lag_ode.

---

## 3. Pre-registered blind DEM test (`runs/gb48`, `runs/gb48_3d`)

Predictions were committed in `results/note48_predictions.json` (commit `65ef865`) before running 12 new simulations (2D: 5 settings × 2 seeds, 120 cycles; 3D: 2 settings × 1 seed, 100 cycles; all sharp landings, rise = 2–4 bins):

| setting | dim | H | μw | Aω | lag_L (`ode`) | E_L meas | Note 48 pred | Note 34 pred | closer |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `gb_mid_mw035` (n=2) | 2D | 19.7 | 0.35 | 2.00 | 0.437 (0.416) | **0.627** | 0.474 | 0.409 | Note 48 |
| `gb_mid_mw100` (n=2) | 2D | 19.9 | 1.00 | 2.00 | 0.915 (1.062) | **0.336** | 0.326 | 0.409 | Note 48 |
| `gb_sh_mw035` (n=2) | 2D | 15.4 | 0.35 | 2.73 | 0.713 (0.671) | **0.530** | 0.440 | 0.401 | Note 48 |
| `gb_sh_mw090` (n=2) | 2D | 15.4 | 0.90 | 2.73 | 1.479 (1.595) | **0.320** | 0.283 | 0.401 | Note 48 |
| `gb3_mw035` (n=1) | 3D | 18.3 | 0.35 | 2.00 | 0.474 (0.404) | **0.516** | 0.488 | 0.423 | Note 48 |
| `gb3_mw100` (n=1) | 3D | 18.4 | 1.00 | 2.00 | 0.773 (1.036) | **0.331** | 0.337 | 0.423 | Note 48 |
| `gb_hiom_H43` (n=2) | 2D | 42.8 | 0.50 | 0.63 | 0.078 (0.074) | **0.233** | 0.418 | 0.500 | Note 48 |

**Scorecard: 4 / 4 criteria passed**
- **P1 (2D mid μw shift):** ΔE = +0.291 ≥ +0.08 (Note 48: +0.148; Note 34: 0.000) — pass.
- **P2 (2D shallow μw shift):** ΔE = +0.211 ≥ +0.08 and E(0.90) = 0.320 < 0.36 (Note 48: +0.156, 0.283; Note 34: 0.000, 0.401) — pass.
- **P3 (3D μw shift):** ΔE = +0.186 ≥ +0.07 (Note 48: +0.151; Note 34: 0.000) — pass.
- **P4 (high-ω deep + overall RMSE):** E_L = 0.233 < 0.459 and overall RMSE `0.0986` vs Note 34's `0.1533` — pass.

Notice the honest caveat on P1–P4: the pre-registered criteria mainly tested the direction and size of the shifts against note 34's zero-shift prediction. Absolute errors are small in 3D (0.028 and 0.006) and on `gb_mid_mw100` (0.010), but reach 0.15 on `gb_mid_mw035` and 0.19 on `gb_hiom_H43`.

---

## 4. Combined model (notes 46–48) across the full corpus

| model | 158 interior bands (2D / 3D) | all 232 bands (2D / 3D) | all 139 runs (med / rms) | |drift| ≥ 0.05 (115) | |drift| ≥ 0.15 (80) | `blind6` (9) |
|---|---:|---:|---:|---:|---:|---:|
| Law v8 (notes 27, 34) | `0.1133` (`0.128 / 0.085`) | `0.1242` (`0.137 / 0.099`) | `×1.00 / ×1.32` | `×1.22` | `×1.16` | `×0.94 / ×1.25` |
| Notes 46+47 + Note 34 (ℓ0 = 13.5) | `0.1133` (`0.128 / 0.085`) | `0.1242` (`0.137 / 0.099`) | `×0.98 / ×1.34` | `×1.21` | `×1.18` | `×0.92 / ×1.24` |
| **Combined (notes 46–48, z = H/2)** | **`0.1136` (`0.126 / 0.089`)** | **`0.1293` (`0.142 / 0.105`)** | **`×0.99 / ×1.36`** | **`×1.21`** | **`×1.18`** | **`×0.96 / ×1.21`** |
| Combined (notes 46–48, 0.2–0.8H avg) | `0.1136` (`0.126 / 0.089`) | `0.1293` (`0.142 / 0.105`) | `×0.96 / ×1.36` | `×1.22` | `×1.20` | `×0.93 / ×1.23` |

In plain words: the combined model does **about as well as law v8 with fewer fitted numbers** — slightly worse on the full 139-run set (`×1.36` vs `×1.32`) and on all 232 height bands (`0.129` vs `0.124`), tied on the 158 interior bands and big drifts, and slightly better on the 9-run `blind6` set (within the `×1.16` seed scatter of note 30).

---

## 5. Honest calibration: what is backed, what is partial, and what inputs remain

The combined model is **not** strictly parameter-free. It still relies on:
- measured geometric/kinematic inputs: wall-layer width λ = 2 d (notes 04, 43) and bulk speed share v_scale = 0.82 (note 43);
- an earlier fitted stress law: K_fl = 0.064 at Γ = 3, and K_fl(Γ) = 0.0215·(Γ − 1)^1.5 (note 06);
- a literature value: internal friction plateau μ_s = 0.35 for frictional disks/spheres;
- two un-derived O(1) factors: the 1/4 prefactor in X_0 (note 47) and the 0.75 spread-landing factor (note 27; 0.5 works about as well).

Status across the five pieces of law v8 (3 backed by blind tests, 2 partial):

| # | law v8 piece | current model | status and open limits |
|---|---|---|---|
| 1 | Flight gap g(Γ)·A | Inelastic bouncing ball (notes 05, 18) | Exact kinematics. Breaks on soft deep beds at Γ ≈ 2 where the middle outruns the bottom (notes 42–44). |
| 2 | Friction share κ(μw) (3 params) | Rolling-wedge `min(1/2, (2/π) arctan(min(μw, 3μ)))` (note 46) | **Backed by blind test** (3/4 criteria, RMSE 0.038 vs 0.138). Open: 3D saturates near 0.37 instead of 0.50; alone inside law v8 needs 0.76 factor. |
| 3 | Depth `0.89 (H/30)^0.25` (2 params) | Wall-layer momentum ODE `f_ode(H, μw, μ, Γ)` (note 47) | **Partial**: passed only 1/4 blind criteria with fixed K_fl; restoring note 06's K_fl(Γ) fixed Γ = 2 post-hoc and still needs a fresh blind test. |
| 4 | Crossover X* (`0.12` / `0.09`) + `0.75` | EMT 2D/3D ratio √(69/40) = 1.313 and `X0(D)/(Γ − 1)` (note 47) | **Ratio and Γ-form backed by blind test** (2/2 criteria, 8/9 overall, 5/6 head-to-head; 318/328 = 97.0% on the repo). Prefactor 1/4 and spread factor 0.75 stay empirical. |
| 5 | Give-back length ℓ0 = 13.5 | Flight cage survival `E_cage(z)` × Janssen hold `E_hold(z)` (this note) | **μw dependence backed by blind test** (4/4 shift criteria, 7/7 closer than note 34), **amplitude partial**: deep high-ω (`gb_hiom_H43`, 0.233 vs 0.418) decays faster than the 1/z Janssen tail, and full-cycle low μ < 0.25 (`runs/q36`, `runs/rw46`) unjams to E = 0.75–1.01 vs 0.46–0.63. |
