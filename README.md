# granular-convection

**A predictive five-piece physical theory of wall-driven granular convection in two and three dimensions**, developed with custom 2D/3D discrete-element simulations, causal in-cycle interventions, pre-registered blind validation suites, and zero-tuning benchmarks against published 3D laboratory experiments.

- **Manuscript (PDF):** [paper/main.pdf](paper/main.pdf) (source in [paper/main.tex](paper/main.tex), APS Physical Review E `revtex4-2`)
- **Standalone model:** [analysis/convection_law.py](analysis/convection_law.py) (zero repo-internal dependencies; dimensionless and SI-unit API)
- **Full research summary:** [FINDINGS.md](FINDINGS.md) and 75 chronological lab notes in [notes/](notes/)
- **Citation & license:** [CITATION.cff](CITATION.cff) · [LICENSE](LICENSE) (MIT)

![Global drift parity and out-of-sample blind validation](paper/figures/fig3_corpus_and_blind.png)

## Key results

Net downward wall drift per cycle splits into flight lag $L$ built during ascent/flight and landing give-back share $E$ returned at floor impact: $D = L(1 - E)$. Five coupled physical pieces predict $D$ from settings alone ($\Gamma, \omega, \mu_w, \mu, H, W\text{ or }R, k_n$, 2D/3D, linear or Hertz–Mindlin contact):

| Benchmark | Metric | Law v8 (fitted) | Law v9 (frozen) | Law v9+ (refined) |
|---|---|---:|---:|---:|
| Retrospective 139-run 2D/3D archive | Drift RMS (median) | ×1.319 (1.00) | ×1.320 (1.00) | ×1.298 (0.98) |
| Retrospective 3D cylinders (`n = 8`) | Drift RMS | ×1.377 | ×1.360 | ×1.252 |
| Held-out `blind6` (`n = 9`, Note 28) | Drift RMS | ×1.250 | ×1.121 | ×1.146 |
| Blind soft linear beds (`n = 12`, Note 72 Part B; suite `1/6` strict) | Drift RMS | ×2.210 | ×1.711 | ×1.299 |
| Blind Hertz–Mindlin at `k_ov` (`n = 16`, Note 73; suite `3/6` strict) | Drift / Lag RMS (`X*`) | ×1.656 | ×1.366 / ×1.191 (13/13) | ×1.366 / ×1.191 (13/13) |
| Blind restitution sweep `e ∈ [0.50, 0.95]` (`n = 12`, Note 73) | Drift RMS | — | ×1.146 | ×1.146 |
| Blind 3D spread beds (`n = 4`, Note 75; suite `2/4` strict) | `dil` / Drift RMS | — | 0.031 / ×2.575 | 0.016 / ×1.086 |
| Blind low-`μ` grains (`μ ≤ 0.20`, `n = 6`, Note 75) | Give-back RMSE | — | 0.166 | 0.086 |
| Yamada & Katsuragi (2014) (zero tuning) | Full-grid RMS | ×3.78 | ×2.12 | ×2.12 |

All pre-registered predictions (`results/*_predictions.json`) were committed in git before executing the corresponding simulations; strict pass/fail scores for every blind suite (including failed developmental tests such as Note 67 `0/5`) are reported in [paper/main.pdf](paper/main.pdf) (Table III) and [FINDINGS.md](FINDINGS.md).

## Quick start

### 1. Predict convective wall drift for any 2D/3D bed
```bash
pip install -r requirements.txt
python3 analysis/convection_law.py --dim 3 --Gamma 3.0 --omega 2.0 --H 25 --W 15 --muw 0.5 --kn 5e5
python3 analysis/convection_law.py --verify
```

### 2. Reproduce all paper tables and figures (no raw simulations needed, < 5 s)
```bash
python3 analysis/paper_benchmark.py      # regenerates results/paper_summary.json
python3 paper/make_figures.py            # regenerates paper/figures/fig1..fig5 (.pdf and .png)
make -C paper pdf                        # compiles paper/main.pdf (requires TeX Live + revtex4-2)
```

### 3. Compile and run the 2D/3D DEM simulators
```bash
cc -O3 -march=native -ffast-math -o sim/dem sim/dem.c -lm
cc -O3 -march=native -ffast-math -o sim/dem3d sim/dem3d.c -lm
python3 sim/batch.py runs/demo --common "N=600 W=20 cycles=200 avg_from=40 kn=5e5 tcdiv=20 muw=0.5 muf=0.5" "s_ref" "s_G2 Gamma=2"
```

## Layout
| path | what |
|---|---|
| `paper/` | Physical Review E manuscript (`main.tex`, `refs.bib`, `main.pdf`, `Makefile`), figure generator (`make_figures.py`), and publication figures (`figures/fig1..fig5.{pdf,png}`) |
| `analysis/convection_law.py` | standalone self-contained implementation of the unified 5-piece physical model (frozen Law v9 and refined Law v9+, dimensionless and SI-unit APIs, `--verify` parity self-test) |
| `analysis/paper_benchmark.py` | reproduces every quantitative table in the paper directly from committed `results/*.json` → `results/paper_summary.json` |
| `LICENSE`, `CITATION.cff`, `requirements.txt` | MIT license, GitHub citation metadata, and minimal Python dependencies |
| `sim/dem.c` | 2D soft-disk DEM: spring–dashpot (or optional Hertz–Mindlin `hertz=1`, note 72) + Cundall–Strack friction, rotation, shaken box, phase-gated wall friction (`wph1/wph2`), landing-window friction (`mu_land/muw_land`), heavy top lid (`top_mult`), snapshot drop (`snap`, `vimp_drop`, `g_drop`), frozen spin (`Ifac`), rough walls (`rwall`), tilted walls, intruder, drop test (`drop=h`); phase × height accumulators; `.wallc` stuck/sliding wall contacts |
| `sim/dem3d.c` | 3D soft-sphere DEM: same contact law (incl. optional `hertz=1`, note 72), side walls in x, periodic depth y, Verlet lists; same output formats (note 16); `R=` for a vertical cylinder of radius R instead (note 17); `drop=h` drop test (note 38) |
| `sim/couette_kappa.c` | 2D zero-gravity planar Couette cell at fixed φ used to check the 1/2 rolling ceiling of κ and rough-wall break (note 46) |
| `sim/couette3d.c` | 3D zero-gravity planar Couette cell (same contact law as `sim/dem3d.c`) used to check the lower 3D rolling ceiling of κ (note 49) |
| `sim/slab1d.c` | 1-DOF unilateral elastic slab on a vibrating plate, negative test for the 1/4 prefactor of X* (note 47) |
| `sim/batch.py` | runs many configurations in parallel (resumable); `--sim dem3d` for 3D |
| `analysis/lib.py` | loaders; roll flux Ψ; wall-layer drift; stroboscopic velocity fields |
| `analysis/field.py`, `phase.py`, `phasemap.py` | field plots, phase-resolved wall forces and slip |
| `analysis/summary.py` | table of Ψ, upwelling, layer width, mean wall traction, wall drift |
| `analysis/memory_model.py` | first (soft-regime) memory model, rejected |
| `analysis/flight_budget.py` | zero-parameter check of the flight friction budget |
| `analysis/bball.py` | rigid bouncing-ball kinematics, flight memory integrals I_C(Γ), I_V(Γ) |
| `analysis/slip_model.py` | stiff-regime slip model vs simulations |
| `analysis/intruder.py` | intruder trajectories vs "rides the convection" prediction |
| `analysis/scaling.py` | law v1 (straight-line N_f fit), kept for comparison |
| `analysis/stress.py` | stress tensor, temperature, contacts by phase × height (needs `.stress`) |
| `analysis/breathing.py` | in-flight stress vs the bed's re-expansion: momentum identity, R (note 06) |
| `analysis/scaling2.py`, `scaling2_core.py` | law v2: derived N_f(H, Γ), drift law vs the sweep |
| `analysis/wall_layer.py` | wall-layer model (notes 07, 08), driven by measured or predicted bulk motion; vs law v2 |
| `analysis/shear_band.py` | rows across the half-width with stick-slip at the wall; landing cap for measured inputs (note 10) |
| `analysis/drift_budget.py` | cut-free split of the drift: lag built in flight vs share given back at landing (note 11) |
| `analysis/compare3d.py` | 3D runs against their 2D twins: drift, lag, give-back, law v2 (note 16) |
| `analysis/cylinder.py` | cylinder runs against Yamada & Katsuragi, Garcimartín, law v2 and the two-length rule (note 17) |
| `analysis/flight_lag.py` | flight lag against the inelastic bouncing gap: κ(μw), law v4 against law v2 on all runs (note 18) |
| `analysis/width.py` | 2D box-width series: drift, lag, give-back by height, two-length rule (note 18) |
| `analysis/blind.py` | blind test: law v4p predictions committed before the runs (`results/blind_predictions.json`) against runs/blind (note 18) |
| `analysis/depth.py` | depth series H = 10–78 d at ω = 2 and 3: give-back by height, z vs z/H collapse, how the bed meets the floor, H/A check (note 19) |
| `analysis/cap.py` | give-back cap test (predictions in `results/cap_predictions.json`) and the capped give-back fit G_max = k/H (note 20) |
| `analysis/landmap.py` | where the landing turns from sharp to spread: pre-registered ω and stiffness series (`results/landmap_predictions.json`), every Γ = 3 run sorted by X = H·ω/√kn, law v5 against law v6 (note 22) |
| `analysis/gb3d.py` | give-back of sharp 3D landings against depth (predictions in `results/gb3d_predictions.json`); law v6 and two cap forms on every 3D run (note 24) |
| `analysis/blind3.py` | blind tests of law v6: `blind3.py blind3`, `blind4` (3D) or `blind5` (2D, kn per run) compares `results/<set>_predictions.json`, committed before the runs, with runs/<set> (notes 23, 25, 26) |
| `analysis/lagrangian.py` | lag and give-back measured on the grains from `.pstrobe` frames (`sim/dem` or `dem3d` with `pstrobe_every=K`, K = 1, 5 or 7: no common factor with a bed period of 2 or 3; K = 1 with 100 cycles is the quick mode of note 35), against the Eulerian split (note 27) |
| `analysis/law_v7_check.py` | law v6, v7 (note 26) and v8 (note 27) on every run with a tracked drift |
| `analysis/blind6.py` | blind test of law v8 (note 28): `results/blind6_predictions.json` against `runs/blind6`, with the lag and give-back measured on the grains |
| `analysis/grain_pool.py` | law v8's lag and give-back share against every valid grain budget (`lagrangian.json` incl. `runs/lagr_k5`, and blind6), with a refit (note 29) |
| `analysis/seed_scatter.py` | seed-to-seed scatter of the drift and of the give-back share, seven 2D settings × three seeds (`runs/seeds2d`, note 30) |
| `analysis/experiments_v8.py` | law v8 at the conditions of Yamada & Katsuragi 2014 (against their fit and one stated value) and of Garcimartín et al. 2002 (depth collapse), note 32 |
| `analysis/giveback_profile.py` | the give-back share by height band on the sharp grain budgets → `results/giveback_profile.json`, note 34 |
| `analysis/theory_giveback.py` | note 34: local give-back law E(z) = 1/(1 + z·Aω/ℓ0), its band mean vs law v8, drift scores, lag by height, Coulomb-block lag model, height profile of the wall speed, Yamada peak correction |
| `analysis/stop_front.py` | runs with `pnph=480`: when each height stops at landing and when its give-back starts → `results/stop_front.json`, note 35 |
| `analysis/muwH_test.py` | the μw·H lag test (predictions in `results/muwH_predictions.json`) → `results/muwH_test.json`, note 35 |
| `analysis/friction_windows.py` | quick runs grouped by setting (wall-friction windows, μ, floor, e): lag, give-back, drift, give-back by height → `results/friction_windows*.json`, note 36 |
| `analysis/left_behind.py` | per run: share of the bottom layer left on the floor in flight, floor load in late flight, impact bin and peak, lag, E, drift → `results/left_behind.json` (predictions: `results/left_predictions.json`), note 37 |
| `analysis/skips.py` | per recorded cycle: skipped or flown, flight height, stretch, free-fall rate g_eff, takeoff delay against an inelastic ball; per run: skipped share, pattern, lag-1 correlation of flight heights → `results/skips.json`, note 38 |
| `analysis/ball_models.py` | ball on a sinusoidal plate with restitution e, or inelastic with a settle time τ: skipped share, flight-height correlation, height, note 38 |
| `analysis/drop_test.py` | drop tests (`sim/dem`/`dem3d` with `Gamma=0 drop=h`, `runs/drop38`): impact speed, rebound of the centre of mass and of the bottom half → `results/drop_test.json`, note 38 |
| `analysis/landing_time.py` | drop-test stopping time vs H/√kn in 2D and 3D (`runs/drop39`); one landing-time threshold against law v8's X rule on `results/landmap.json` → `results/landing_time.json` (predictions: `results/landing_time_predictions.json`), note 39 |
| `analysis/gamma_threshold.py` | landing type by the floor load's rise time (Γ-independent), lag, give-back and drift for `runs/gx40` (Γ = 2, 2.5, 3) → `results/gamma_threshold.json` (predictions: `results/gamma_threshold_predictions.json`), note 40 |
| `analysis/cycle_giveback.py` | per-cycle lag and give-back, the give-back with each cycle's lag measured on its own (E_agg) → `results/cycle_giveback.json`, note 41 |
| `analysis/flight_gap.py` | measured flight gap vs the inelastic ball's, lag vs law v8's lag → `results/flight_gap.json`, note 41 |
| `analysis/early_lag.py` | wall-layer vs bulk displacement in the box frame before takeoff, the bed's stretch, lag in excess of law v8 → `results/early_lag.json`, note 42 |
| `analysis/wall_pull.py` | wall normal force in flight, slip profile across the width → `results/wall_pull.json`, note 43 |
| `analysis/band_excursion.py` | lag vs the excursion of the bed's middle → `results/band_excursion.json`, note 43 |
| `analysis/excursion_blind.py` | blind test of the excursion rule on `runs/ex43` → `results/excursion_blind.json`, note 43 |
| `sim/chain.c` + `analysis/column_model.py` | 1D chain of layers on the plate (repulsive spring–dashpot contacts), calibrated on the 2D drop tests, predicts the middle's excursion over the bottom's → `results/column_model.json`, note 44 |
| `analysis/hidden_state.py` | same settings, different seeds: packing, contacts, order and flight height against lag and give-back → `results/hidden_state.json`, note 45 |
| `analysis/compaction_time.py` | does compaction lead or follow the give-back, cycle by cycle in `runs/bi37` → `results/compaction_time.json`, note 45 |
| `analysis/kappa_rolling_wedge.py` | rolling-wedge model for κ(μw, μ), scored on pre-registered blind runs `runs/rw46` and `runs/rw46_3d` (predictions `results/kappa_rw_predictions.json`), existing sweeps, and all 139 + `blind6` runs → `results/kappa_rolling_wedge.json`, note 46 |
| `analysis/depth_and_xstar.py` | wall-layer momentum ODE for `(H/30)^0.25` (+ `0.89`) and EMT 2D/3D + `X*(Γ, D)` landing crossover, scored on pre-registered blind runs `runs/depth47`, `runs/xstar47`, `runs/xstar47_3d` (predictions `results/note47_predictions.json`), `runs/drop39`, all 139 + `blind6`, and all 328 clear landings → `results/depth_and_xstar.json`, note 47 |
| `analysis/giveback_l0.py` | two-part model for `ℓ0 = 13.5` (flight cage survival `E_cage(z)` × Rankine–Janssen wall hold `E_hold(z)`), scored on pre-registered blind runs `runs/gb48` and `runs/gb48_3d` (predictions `results/note48_predictions.json`), 158 and 232 height bands, and combined model across all 139 + `blind6` runs → `results/giveback_l0.json`, note 48 |
| `analysis/depth_gamma_and_3dkappa.py` | fresh blind test of the depth ODE with note 06's `K_fl(Γ)` in 2D and 3D (`runs/depth49`, `runs/depth49_3d`, predictions `results/note49_predictions.json`), 3D out-of-plane rolling ceiling `2 − π/2` for `κ`, `sim/couette3d.c` probe, and 139-run + `blind6` corpus check → `results/depth_gamma_and_3dkappa.json`, note 49 |
| `analysis/giveback_overburden.py` | overburden-weighted Janssen give-back model for `ℓ0`, scored on pre-registered blind runs `runs/gb50` and `runs/gb50_3d` (predictions `results/note50_predictions.json`), causal knockouts `runs/ko50_gb`, 158 and 232 height bands, 28 varying-`μ` runs, and 139-run + `blind6` corpus → `results/giveback_overburden.json`, note 50 |
| `analysis/xstar_floquet_and_p2.py` | delayed-takeoff Floquet ansatz `2 H ω / c_D = Δφ_crit(Γ)` vs `X_0/(Γ − 1)` and Period-2 high-flight give-back collapse (reporting both pre-registered `E_L` and per-cycle `E_agg`, plus `f = 0 / 0.50 / 0.75 / 1.00`), scored on pre-registered blind runs `runs/xstar51` and `runs/xstar51_3d` (predictions `results/note51_predictions.json`), causal knockouts `runs/ko51_xstar`, all 450 clear repo landings, and coherent 139-run + `blind6` corpus → `results/xstar_floquet_and_p2.json`, note 51 |
| `analysis/spread_factor_stiff.py` | pre-registered blind stiff-`kn` (`kn ≥ 4.5e5`) test separating `f = 0, 1/2, 0.75, 1` on 6 pairs in 2D and 3D (`runs/spread52`, `runs/spread52_3d`, predictions `results/note52_predictions.json`), reporting per-cycle `E_agg` (primary), cycle-averaged `E_L`, model drift RMS, and bias-free pair-calibrated drift RMS → `results/spread_factor_stiff.json`, note 52 |
| `analysis/low_gamma_elastic_slip.py` | zero-parameter on-plate elastic decompression slip `f_clamp · j_qs · (v_imp/ω) · φ_eff` at low `Γ`, scored on pre-registered 2D and 3D blind runs `runs/lowg53` and `runs/lowg53_3d` (2 seeds per setting, predictions `results/note53_predictions.json`), full 139-run + `blind6` corpus, Note 49–50 regressions, and frozen 30-run extended low-`Γ` pool → `results/low_gamma_elastic_slip.json`, note 53 |
| `analysis/return_map.py` | two-stage return map for Piece #5 (ball stage `φ_T → ℓ`, memory stage `ℓ → φ_T(k+1)`, composite slope) measured cycle by cycle on every run with `.pstrobe` frames, scored against `results/note54_predictions.json`; `--v1` is the declared quality-cut pass → `results/return_map.json`, `results/return_map_v1.json`, note 54 |
| `analysis/landing_scatter.py` | landing scatter vs takeoff jitter and the `X*` crossover on fresh 2D runs with visible flights at `Γ = 1.6–3.0` (`runs/n55`, `runs/n55b`, predictions `results/note55_predictions.json`), using note 54's return-map measure → `results/landing_scatter.json`, note 55 |
| `analysis/omega_pairs.py` | `ω` pairs at fixed `X`, `Γ`, `H` with ideal flight gaps of 1.2 and 4.8 d (`runs/n56`, predictions `results/note56_predictions.json`): takeoff-jitter ratio, landing class and jitter-to-scatter factor → `results/omega_pairs.json`, note 56 |
| `analysis/chain_jitter.py` | note 44's 1D elastic chain (`sim/chain.c`, new `cycles` mode) driven on the `X/X*_47 × Γ` grid, with an `ω` pair and a damping sweep: takeoff jitter, landing scatter, floor-load rise (predictions `results/note57_predictions.json`) → `results/chain_jitter.json`, note 57 |
| `analysis/giveback_landing.py` | spread give-back factor `f` against the landing phase (`h = 1 − cos ℓ` model, per-cycle lag and landing) on fresh 2D/3D pairs `runs/n58`, `runs/n58_3d` (predictions `results/note58_predictions.json`), plus the post-hoc check of give-back credited to cycles without their own takeoff → `results/giveback_landing.json`, note 58 |
| `analysis/giveback_flight.py`, `analysis/giveback_flight_posthoc.py` | give-back booked per flight (on-plate midpoint to midpoint) on `runs/xstar51*`, `runs/spread52*`, `runs/n58*` (predictions `results/note59_predictions.json`): per-flight vs per-cycle `E_high/E_low` and `E_agg`, Jensen `f_J`; post hoc pooled `f`, bootstrap noise and one- vs two-cycle flights → `results/giveback_flight.json`, `results/giveback_flight_posthoc.json`, note 59 |
| `analysis/giveback_slow.py`, `analysis/giveback_slow_posthoc.py` | give-back per side wall and per half of the run, with wall-layer packing and contacts, on 114 runs and 45 seed pairs (predictions `results/note60_predictions.json`); post hoc block bootstrap, trend between halves and setting-level `f` against two-cycle flights → `results/giveback_slow.json`, `results/giveback_slow_posthoc.json`, note 60 |
| `analysis/f_w2_blind.py` | blind test of `f = 1 − 0.578 w2` and `w2(settings)` on fresh 2D/3D pairs `runs/n61`, `runs/n61_3d` (predictions `results/note61_predictions.json`) → `results/f_w2_blind.json`, note 61 |
| `analysis/f_dilation.py` | `f` against the spread bed's dilation over its sharp partner: `fit` (in-sample, → `results/f_dilation_fit.json`) and `score` (blind test of `f = exp(−20.44 dil)` and `dil(settings)` on `runs/n62`, `runs/n62_3d`, `runs/n62m`, predictions `results/note62_predictions.json` → `results/f_dilation_blind.json`), note 62 |
| `analysis/dil_inertial.py` | what sets the spread bed's dilation: `fit` (in-sample, → `results/dil_inertial_fit.json`) and `score` (blind depth test of `dil = 49.1 v²/H³` against `0.0627 v²/H` and note 62's law on `runs/n63`, `runs/n63_3d`, predictions `results/note63_predictions.json` → `results/dil_inertial_blind.json`), note 63 |
| `analysis/fdil_decomp_and_drift.py` | lag vs absolute give-back decomposition of `f(dil)` across notes 51–63 and drift verification on notes 62–63 and the 139-run corpus → `results/fdil_decomp_and_drift.json`, notes 62–63 review |
| `analysis/dil_energy_blind.py` | blind test of frozen `dil = 0.0627 v²/(g H)` and `f = exp(−1.2816 v²/(g H))` across fresh 2D/3D depths, container width `W` clamping, and the give-back-drop mechanism on `runs/n64`, `runs/n64_3d` (predictions `results/note64_predictions.json` → `results/dil_energy_blind.json`), note 64 |
| `analysis/dil_width_muw_blind.py` | causal `μw × W` test of side-wall clamping on spread dilation and blind validation of `dil_W = c_D v² max(0, W − 10)/H` across fresh 2D/3D widths (`W = 14, 15, 22, 36 d`, `rise_clean`) on `runs/n65`, `runs/n65_3d` (predictions `results/note65_predictions.json` → `results/dil_width_muw_blind.json`), note 65 |
| `analysis/xstar_collision_blind.py` | blind test of `X*(Γ, gap, D)` as impact-wave collision with takeoff (`2.1 φ_w = Δφ_clear`), causal `gap/d` clearance shrinkage in 2D/3D, and the `gap(k) → φ_T(k+1)` memory flip on `runs/n66`, `runs/n66_3d` (predictions `results/note66_predictions.json` → `results/xstar_collision_blind.json`), note 66 |
| `analysis/dil_janssen_unified_blind.py` | blind 2D/3D test of the 3-parameter unified Janssen dilation law `dil_J4 = 0.2174 (v²/H)/(1 + (L_D μw/W)²)` and the first causal `μw` sweep in 3D on `runs/n67`, `runs/n67_3d` (predictions `results/note67_predictions.json` → `results/dil_janssen_unified_blind.json`), note 67 |
| `analysis/xstar_ballistic_fp_blind.py` | settings-only blind 2D/3D test of `X*(Γ, gap, D)` from the pure-gravity delayed-takeoff ballistic fixed point (`2.1 φ_w = Δφ_clear_FP`), head-to-head vs note 47 across `Γ = 1.4–3.4`, on `runs/n68`, `runs/n68_3d` (predictions `results/note68_predictions.json` → `results/xstar_ballistic_fp_blind.json`), note 68 |
| `analysis/law_v9.py` | standalone 5-piece settings-only physical model (`predict_v9(dim, Gamma, omega, muw, mu, H, W, kn)`) assembling Notes 46–68 with zero refit, scored across all 139 corpus runs, `blind6`, height bands, Notes 62–67 spread suites (in-sample vs blind split), and all 989 clear repo landings → `results/law_v9_full_corpus.json`, note 69 |
| `analysis/law_v9_blind.py` | end-to-end pre-registered blind test of Law v9 vs Law v8 and Note 53 on 32 fresh 2D/3D runs (`runs/n70`, `runs/n70_3d`, predictions `results/note70_predictions.json` → `results/law_v9_blind.json`), note 70 |
| `analysis/experiments_v9.py` | zero-tuning comparison of frozen Law v9 vs Law v8 against Yamada & Katsuragi (2014), Garcimartín et al. (2002), and the 8 `runs/cyl/*` 3D DEM runs → `results/experiments_v9.json`, note 71 |
| `analysis/soft_lag_diag.py` | phase-resolved Eulerian diagnosis of the soft-bed spread lag boost (stiff 139-corpus vs soft Notes 64–70) and calibration of the 1-parameter candidate closure `ΔL_sp` on Notes 64–65 → `results/soft_lag_diag.json`, note 71 |
| `analysis/hertz_v9_blind.py` | pre-registered blind 2D/3D test of frozen Law v9 under Hertz–Mindlin nonlinear contact (`hertz=1`, `runs/n72_hertz*`) and Note 71's 1-parameter soft-bed lag closure `ΔL_sp` (`hertz=0`, `runs/n72_lag*`, predictions `results/note72_predictions.json` → `results/hertz_v9_blind.json`), note 72 |
| `analysis/hertz_kov_and_restitution.py` | pre-registered blind 2D/3D test of frozen Law v9 under Hertz–Mindlin contact using analytical overburden stiffness `k_ov = 0.75 kn^(2/3) H^(1/3)` (`runs/n73_hertz*`) and a restitution sweep `e = ew ∈ {0.50, 0.80, 0.95}` (`runs/n73_rest*`, predictions `results/note73_predictions.json` → `results/hertz_kov_and_restitution.json`), note 73 |
| `analysis/four_gaps_diag.py` | archive diagnosis and candidate zero-parameter / porosity-scaled refinements for four remaining physics gaps (finite-width Janssen silo overburden in Piece 4, 2D/3D packing-fraction scaling of `A_free`, low-`Γ` stiff rebound audit, and `μ ≤ 0.25` frictional cage-locking) → `results/four_gaps_diag.json`, note 74 |
| `analysis/four_gaps_blind.py` | unified 26-run pre-registered blind 2D/3D DEM test of Note 74's refinements (`runs/n75_2d`, `runs/n75_3d`, predictions `results/note75_predictions.json` → `results/four_gaps_blind.json`), note 75 |
| `analysis/knockouts_46_48.py` | reproducible check of every causal knockout cited in notes 46–48 (`runs/ko46_pre`, `runs/ko47_h10`, `runs/ko47_lid`, `runs/ko47_g25`, `runs/ko48_land`, `sim/couette_kappa.c`, `sim/slab1d.c`) → `results/knockouts_46_48.json` |
| `analysis/blind2.py` | blind test of law v5: predictions committed before the runs (`results/blind2_predictions.json`) against runs/blind2 (note 21) |
| `analysis/giveback_height.py` | the same split by height above the floor; decay length ℓ; two-length rule (note 15) |
| `analysis/wall_contacts.py` | stuck vs sliding wall contacts per phase, from the DEM's `.wallc` output (note 10) |
| `sim/column.c`, `analysis/column_compare.py` | layered column model of the bed (note 07, does not reproduce the DEM; kept as a negative result) |
| `notes/01`–`0x` | problem statement and step-by-step results |
| `runs/` | raw simulation outputs per batch (not in git, 220 MB: regenerate with `sim/batch.py`; batch logs are kept) |
| `results/` | figures and JSON summaries |

## Reproduce
```bash
cd sim && cc -O3 -march=native -ffast-math -o dem dem.c -lm && cc -O3 -march=native -ffast-math -o dem3d dem3d.c -lm && cd ..
python3 -m venv .venv && .venv/bin/pip install numpy scipy matplotlib
.venv/bin/python sim/batch.py runs/sweep --common "N=600 W=20 cycles=200 avg_from=40 kn=5e5 tcdiv=20 muw=0.5 muf=0.5" "s_ref" "s_G2 Gamma=2"
.venv/bin/python analysis/slip_model.py runs/sweep/s_ref runs/sweep/s_G2 --ref s_ref
```
Units: grain diameter d = 1, g = 1, grain mass 1, time sqrt(d/g). kn ≥ 5e5 is the realistic
(stiff) regime; softer grains give an over-fluidised bed (note 04).
