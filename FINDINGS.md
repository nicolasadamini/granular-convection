# Granular convection: findings from one serious attempt (23 November 2026)

I did not "solve" granular convection in the sense of a closed theory from first principles
for every regime. I did get a mechanism, a scaling law and a set of predictions. Each was tested
causally in an independent grain simulator, and each fails in places that I list below.

**Where it stands (notes 27–53).** The wall drift (the speed of the convection rolls) is predicted from
the settings alone (Γ, ω, wall friction μw, bed depth H, grain stiffness kn, 2D or 3D) by law v8:
- **the flight lag:** 0.89·κ(μw)·g(Γ)·A·(H/30)^0.25;
- **the share given back at landing:** 1/(1 + (H·Aω/29)^1.25), or 0.75 of that when the landing is spread
  (H·ω/√kn above X* = 0.12 in 2D, 0.09 in 3D);
- **the drift:** −lag × (1 − share).

Notes 46–53 replace four of law v8's five fitted pieces with physical models backed by blind tests in 2D
and 3D: 2D and 3D rolling-wedge κ(μw, μ, D), a wall-layer momentum balance for depth using note 06's K_fl(Γ),
and an overburden-weighted Janssen + flight cage-breaking give-back law
`1 / (1 + (z/H)·lag/(d/2) + z(H − 2z/3)/(2 z_J²))`, together with exact flight kinematics g(Γ).
**Piece #5 (the landing crossover `X*(Γ, D)` and the spread-landing give-back factor) remains partial** after
notes 51–52: note 51 falsifies note 47's `1/(Γ − 1)` divergence at `Γ = 1.5` and confirms Period-2 high-flight
give-back collapse (`E_high = 0.04–0.08`, reproduced in `6/6` stiff spread runs in note 52; note 59 withdraws this:
booked per flight, high flights give back `0.73×` as much as low flights, so the collapse was a phase-0 bookkeeping artifact), and note 52
decisively rules out `f = 0` in the stiff regime (`kn ≥ 4.5e5`, where `f = 0` is worst at `×1.48` model RMS
and `×1.52` pair RMS), placing the effective spread factor in `[0.50, 0.75]` (`f = 0.75` wins overall at
`×1.099`; `f = 0.50` wins the 3 clean 3D sharp-to-spread pairs at `×1.041`). However, note 51's Floquet
ansatz failed its `≥ 4/5` head-to-head criterion (`1–1`, 3 runs on the boundary; `95.3%` on 450 runs vs
note 47's `97.1%`) and note 52's pre-registered criteria for `f = 1/2` failed (`0/5`, partly because 2D
`Γ = 3.5–3.8` stiff controls were already Period-2). Note 54 tested a two-stage return map (ball stage +
elastic memory stage, doubling where the composite slope reaches `−1`) on 251 existing runs: P1 and P2 fail
(memory slope median `+0.06`, composite slope never near `−1`, `λ_direct ≤ −0.5` in only `4%` of spread runs).
Looked at after scoring: flight height alternates on both sides of `X*` (`ρ_rise = −0.42` to `−0.91`), and what
switches at `X/X*_47 ≈ 1` is the landing phase becoming irregular (cycle-to-cycle SD `> 20°` in `96%` of spread
vs `5.5%` of sharp runs), so "period doubling" is the wrong word for the crossover. Note 55 reran the
crossover on 42 fresh 2D runs with `ω` lowered so flights are visible (ideal gap `1.0–1.9 d`) at `Γ = 1.6–3.0`. Landing scatter
is the takeoff jitter amplified by the exact ball (`SD(ℓ) ≈ 1.2 |s_b^ball| SD(φ_T)` in `41/42` runs), and
spread ⇔ `SD(ℓ) > 20°` in `89%`. Note 47's `X0/(Γ − 1)` holds at `ω ≠ 2`: at `Γ = 1.6` the bed stays sharp up
to `X = 0.30`, where note 51's Floquet ansatz says spread. Note 51's `Γ = 1.5` counterexample was run at `ω = 2`,
with sub-grain flights. The pre-registered head-to-head (A1, A2) and the single-variable jitter law
(`φ_w` alone, M3) fail. Looked at after scoring, the takeoff jitter collapses on note 47's own variable
`X(Γ − 1)` (Spearman `0.90`). That gives note 47's law a mechanism, up to one measured jitter curve. Note 56
ran `ω` pairs at fixed `X`, `Γ` and `H`, with a 4× different flight gap, on 24 runs. All three
pre-registered readings of the jitter's `ω` dependence miss (`R = 1.26`), as do C1 and M2. At `Γ = 2` the
jitter and the crossover do not move with the gap (`R = 1.08`). At `Γ = 3` a 4× larger gap raises the jitter
(`R = 1.46`) and moves the spread onset from `X/X*_47 ≈ 1.2–1.4` down to `≈ 1.0`. So `X*` is not a function of
`X` and `Γ` alone at high `Γ`: it also depends weakly on the gap in grain diameters, and note 55's factor of
`1.2 ×` the exact-ball slope holds only for gaps of `1–2 d`. Note 57 drove note 44's disorder-free 1D elastic
chain over the same grid. It jitters at takeoff everywhere, already at `0.5 X*_47` and for any dashpot
`ζ = 0.1–4`, so it has no crossover. The DEM beds below `X*` are more regular than an ordered column. Grain
friction is not the reason (`μ = 0–0.3` beds are sharp at `0.7 X*`), so deriving `X*` from a 1D column is ruled
out in this form. Note 58 tested a zero-parameter `f` from the landing phase (give-back `∝ 1 − cos ℓ`, the
plate push left after landing) on 20 fresh 2D/3D pair runs. It fails (RMS `×1.83` vs `×1.43` for `f = 0.75`).
Its premise was a bookkeeping artifact: per-cycle give-back is cut at plate phase 0, so a late landing's
give-back is credited to the next cycle (20–72% of a spread run's total give-back sits in cycles with no takeoff
of their own). **Notes 51–52's high-flight give-back `E_high = 0.04–0.08` used the same per-cycle frames and is
very likely the same artifact.** On run totals, the blind pairs give `f = 0.72` on average (range `0.37–1.11`,
seeds up to `×2` apart). That confirms `f ≈ 0.7` blind in 2D and 3D, but no tested mechanism predicts it.
Note 59 re-booked give-back per flight (from the plate before one takeoff to the plate before the next) on the
50 existing runs with per-cycle frames. **It confirms the artifact:** where per-cycle `E_high ≤ 0.10`, the
per-flight `E_high` is `0.13–0.53` (`24/26` runs `≥ 0.20`) and `E_high/E_low = 0.44–1.27` (`26/26` `≥ 0.40`).
Run totals barely depend on the booking (sharp runs within 8%). Pooled over 23 sharp/spread pairs, weighted by
flight-sampling error, **`f = 0.754` (95% `[0.72, 0.79]`)**, i.e. law v8's fitted `0.75`. But pairs scatter
`×1.45`, 2.7× more than flight sampling allows, mostly between seeds at the same settings. Zero-parameter
mechanisms from note 50's cage law (Jensen over flight lags, two-cycle flights as one lag) give `f ≈ 0.87–0.98`
and are ruled out. `f` stays an empirical constant with a now well-measured value.
Note 60 looked for what makes single pairs scatter, on 114 runs and 45 seed pairs. All 5 registered tests fail.
There is no hidden per-run state of any size: the give-back wanders within every run on a 10–30-cycle scale.
The two halves of one 60-cycle run differ as much as two seeds do (`SD(log E) = 0.24` vs `0.20`, against noise
of `0.17` and `0.12`). Side walls do not hold separate states. Wall-layer packing does not explain it, and its
sign is the opposite of note 50's Janssen reading. So one 60-cycle pair pins `f` only to about `×1.2–1.3`.
Looked at after scoring, across 14 settings `f` follows the share of lag carried by two-cycle flights, where the
spread bed skips a takeoff (`ρ = −0.69`).
Note 61 tested that lead blind on 12 fresh 2D/3D pairs. `f = 1 − 0.578 w2` fails both with the predicted share
(`×1.47`) and with the measured one (`×1.54`). The constant 0.75 does better (`×1.34`), and the correlation
has the opposite sign (`ρ = +0.51`). The share of two-cycle flights itself is predictable from the settings
(`10/12` within 0.2, `ρ = 0.78`). `f` really varies between settings (`0.45–0.96`; seeds agree within about 10%
with 120 recorded cycles). The blind mean is `0.74` again, so `f = 0.75` stays the best predictor on three
fresh sets, without a mechanism.
**Note 62 replaces the constant.** After note 61, a post-hoc check of every candidate variable found that `f`
follows the spread bed's dilation over its sharp partner (`dil = h_spread/h_sharp − 1`, bed height on the plate).
Frozen `f = exp(−20.44 dil)` and a `dil(settings)` fit, tested on 44 fresh runs (6 new 2D/3D settings plus
grain friction, wall friction and restitution changed for the first time):
- with `dil` measured, `f` is predicted to about 10% on 19 blind pairs (log RMS `0.105`, against `0.413` for 0.75;
  `ρ = −0.89`), including the seed-to-seed scatter;
- with `dil` from the settings, the law still beats 0.75 (`0.223` vs `0.381`), but `dil(settings)` misses its
  precision bar (RMS `0.0098`);
- material changes move `f` the way they move `dil` (`ρ = −0.80`, 5 pairs); more elastic grains (`e = 0.95`) make
  the soft bed land sharp, not looser.
The bed stays `0.5–6%` taller through the whole on-plate phase, so it is not a window-cut artifact. Decomposing
the 69 pairs of notes 51–63 (`analysis/fdil_decomp_and_drift.py`) corrects an earlier reading: softening `kn`
adds a baseline `×1.35` lag boost nearly flat in `dil` (slope `+3` to `+8`), whereas **what actually drops with
`dil` at slope `≈ −20` is the absolute give-back `G_sp/G_sh`** (`ρ = −0.74` in note 62, `−0.77` per cycle and
`−0.86` per flight in note 63). Evaluated on drift, replacing `0.75` by `f(dil)` improves the coherent note 53
model on notes 62–63 (`×1.57 → ×1.43`, `×1.52 → ×1.40`, though soft `kn` still leaves a `×0.77` lag underprediction)
and with `f_v = exp(−1.28 v²/H)` on the 139-run corpus (`×1.346 → ×1.328` overall; `×1.353 → ×1.298` on the 39
spread runs, fixing small-amplitude spread runs).
**Note 63 asked what sets `dil`.** The best in-sample candidate was the ideal impact speed `v` (`ρ = +0.75`).
A graft from dense-granular rheology, `dil = 49.1 v²/H³` (inertial number `I = v/(H√(gH))`), was tested blind
on 32 runs with depth varied 2.5× at fixed `v`. It fails (G1–G3, G5). In 2D the extra height does not shrink
with depth: `Δh ≈ 0.06 v²/g` at `H = 18–45 d`, so `dil` falls only as `1/H`. The frozen depth-free competitor
`dil = 0.0627 v²/H` did best (RMS `0.0063`; settings-only `f` log RMS `0.177` vs `0.294` for the best constant),
but it was not the registered hypothesis and needs its own blind test. In 3D `dil` falls `6.4×` for `1.9×` the
depth (`H/W = 1.13 → 2.19`, periodic in `y`), closer to `H⁻³`. Note 62's `f(dil)` holds again on all 16 pairs (log RMS `0.122`).
**Note 64 tested `dil = 0.0627 v²/(g H)` (frozen, zero refit), 3D depth, container width `W`, and the give-back-drop
mechanism blind on 40 fresh runs (20 pairs, 2D and 3D).** Strict score is `0/6` (two 3D `H = 32` sharp controls
were excluded by a phase-0 wrap bug in `gamma_threshold.rise` reading `43` on a clean 3-bin spike, and 3D at
`W = 18` dilated `×1.9` more than `0.0627 v²/H`), but the runs establish three decisive facts:
- **Container width `W` is a massive missing first-order variable in `dil` and `f`:** at fixed `Γ = 2.6, v = 3.2, H = 28 d`
  in 2D, widening `W` from `10 → 20 → 28 d` raises `dil` `6.0×` (`0.0082 → 0.0232 → 0.0496`) and drops `f` from
  `0.90 → 0.55 → 0.25`; in 3D at `H = 32 d`, narrowing `W` from `18` to `10 d` kills `dil` past zero (`+0.0348 → −0.0046`)
  and sends `f` from `0.36 → 1.55`.
- **At fixed `W`, `Δh` is depth-free (`dil ∝ 1/H`) in 3D too:** in 3D at `W = 18`, `Δh = +0.99, +1.20, +1.12 d`
  across `H = 14, 22, 32 d` (`dil(H14)/dil(H32) = 2.01` vs `2.29` for `1/H` and `11.9` for `H⁻³`), ruling out
  inertial `H⁻³` scaling in 3D as well; in 2D at `W = 20`, `0.0627 v²/H` holds again (`dil RMS = 0.0068`).
- **`f = exp(−20.44 dil)` and the give-back-drop mechanism replicate across a `7×` span of `f` (`0.23–1.58`):**
  `ρ(dil, log f) = −0.924` (`−0.943` on all 20 pairs, refit slope `21.65`, `log RMS = 0.250` vs `0.661` for `0.75`),
  driven by absolute give-back falling (`ρ_G = −0.816`, slope `−18.0` vs `+6.3` for lag).
**Note 65 tested the causal `μw × W` clamping mechanism and the width-aware law `dil_W = c_D v² max(0, W − 10)/H`
(`c_2D = 0.0060`, `c_3D = 0.0145`) blind on 36 fresh runs (18 pairs, 2D and 3D, with `rise_clean` fixing the
phase-0 wrap bug).** Strict score is `1/5` (`W3` passes; `W1/W2` read `null` at `W = 10` because removing wall
friction makes even the `X/X* = 0.55` sharp control land spread; `W4/W5` miss their `0.25/0.20` log-RMS bars at
very wide `W = 22, 36`):
- **Side-wall friction `μw` causally clamps spread dilation via the Janssen scale `W / μw`:** at `W = 28 d`,
  raising `μw` (`0.15 → 0.50 → 1.00`) cuts `dil` monotonically by `2.49×` (`0.0652 → 0.0496 → 0.0262`) and raises
  `f` (`0.23 → 0.42`); at narrow `W = 10 d`, removing `μw` (`0.50 → 0.15 → 0.00`) unclamps `H_spread` all the way
  to the free-bounce ceiling (`28.4 → 29.6 → 30.2 d`, `+2.1 d` above packed `28.1 d`).
- **`dil_W` passes blind across four fresh 2D/3D widths (`W = 14, 15, 22, 36 d`) (`W3` PASS):** `RMS = 0.0058`
  vs `0.0189` for `W`-free `v²/H` (`3.2×` tighter, `ρ = +0.81`), and `f_W = exp(−20.44 dil_W)` halves log-`f` error
  vs `f_v` and `0.75` (`0.356` vs `0.722` and `0.762`).
- **On the 139-run corpus (descriptive):** replacing `0.75` by `f_W` inside the coherent note 53 model lowers
  overall drift RMS from `×1.346 → ×1.322` (median `×1.003`, matching law v8's `×1.319`) and spread-run RMS
  from `×1.353 → ×1.269` (beating law v8's `×1.314`).
**Note 66 tested the physical mechanism of `X*(Γ, gap, D)` as impact-wave collision with takeoff (`2.1 φ_w = Δφ_clear`)
and the `gap(k) → φ_T(k+1)` memory flip blind on 48 fresh runs (6 ladders in 2D and 3D at `Γ = 2.1, 3.2`).**
Strict score is `2/5` (`C1` and `C5` pass; `C2` reaches `27/30 = 90.0%` tying note 47 with `0` clear disagreement
runs; `C3` passes in 2D `+4.25` bins at `Γ = 3.2` and `+0.25` at `Γ = 2.1` while 3D shifts in `r_gT` before
crossing `rise ≥ 11`; `C4` hits `35/42 = 83.3%`, 1 run shy of `85%`):
- **Clearance shrinkage (`C1` PASS):** raising `gap/d` `8×` at `Γ = 3.2` shrinks the sharp landing-to-takeoff
  clearance `Δφ_clear = (φ_0 + 360°) − kp` by `11.25°` in 2D (`44.5° → 33.2°`) and `15.0°` in 3D
  (`48.2° → 33.2°`), while raising `gap/d` `4×` at `Γ = 2.1` leaves it unchanged (`88.4° → 88.4°`, `0.0°`).
- **Cycle-to-cycle `gap → takeoff` memory flip (`C5` PASS):** across 42 clear runs, `r(gap(k) → φ_T(k+1))` and
  `lam_g` flip sharply from stabilizing in sharp runs (`med r = −0.244`, `lam = +0.164`, `n = 32`) to a
  destabilizing negative-feedback loop in spread runs (`med r = +0.443`, `90%` positive, `lam = −0.361`, `n = 10`),
  identifying the exact instability loop note 54 missed when regressing on `ℓ(k)`.
- This explains why note 47's `φ_w* = π/(4(Γ − 1))` holds on average (since `Δφ_clear(Γ) ≈ 2.1 · π/(4(Γ − 1))`
  across 222 sharp controls in 2D and 3D) and why large `gap/d` lowers `X*` at high `Γ` but not at low `Γ`.
**Note 67 tested the 3-parameter unified 2D/3D Janssen spread-dilation law
`dil_J4 = 0.2174 · (v²/H) / (1 + (L_D μw / W)²)` (`L_2D = 62.0 d`, `L_3D = 36.5 d`, fitted on Notes 51–65)
and the first `μw` sweep in 3D blind on 36 fresh runs (18 pairs: `W = 12, 16` in 3D; `W = 20, 36` in 2D).**
Strict score is `0/5` (`U1/U2` read `null` at 3D `μw = 0.15` because low-friction bottom grains left a `1.0–1.3 Mg`
pre-landing pedestal beneath a 2-bin spike, triggering `rise_clean = 18–19`; `U3/U5` failed on the wide shallow
zero-drift tray `2D W = 36, μw = 0.15` where `D_cy = +0.005` and `L_r = 0.48` inverted `f_obs`; `U4` met RMS
`0.0121 ≤ 0.015` vs `dil_65` `0.0209` and `dil_v` `0.0205`, but missed `ρ ≥ 0.80` at `0.749` on the 14 valid pairs):
- **Post-hoc diagnosis (descriptive, not a pass):** in raw 3D data at `W = 16`, dilation drops with `μw`
  (`0.0579 → 0.0482 → 0.0232` raw, or `0.0997 → 0.0482 → 0.0232` if referenced post hoc to the `mw = 0.50` packed
  height `18.15 d`) while `f_obs` rises (`0.345 → 0.432 → 0.836`), and at `W = 12` raw `dil` rises from `0.0171` to
  `0.0565` at `mw = 0.15`. In 2D, `W = 20` shifts `dil` `3.5×` (`0.0693 → 0.0198`) and `W = 36, mw = 1.00` clamps
  `dh/v²` to `0.0941`, while `W = 36, mw = 0.15` (`W/H = 1.5`) loses single-roll convection (`E_sh = 0.992, L_r = 0.48`).
- **Measured-dilation `f` and strict status:** `f = exp(−20.44 dil)` replicates for a fifth blind time (`×1.31`,
  `ρ = −0.754` on 14 valid pairs), while predicting `dil` from settings alone (`dil_J4`) remains unvalidated blind.
**Note 68 tested settings-only `X*(Γ, gap, D)` from the pure-gravity delayed-takeoff ballistic fixed point
`φ_T = max(φ_0, φ_L(Γ, φ_T) + dstop(gap_rb) − 2π)` (`dstop = 57° + 55°/(1 + gap_rb/2d)`, `φ_w*_FP = Δφ_clear_FP/2.1`,
no `1/(Γ − 1)` or `π/4`) blind on 52 fresh 2D/3D runs (`Γ = 1.4, 1.5, 2.0, 3.4`).** Strict score is `4/5` PASS
(`B2`, `B3`, `B4`, `B5` pass; `B1` gave clearance RMS `12.78°` vs note 47 `36.95°` and met the `Γ = 3.4` checks,
missing the `≤ 10.0°` bar due to a `~23°` touchdown-to-peak offset at `Γ = 1.4–1.5`):
- **Head-to-head vs note 47 (`B3` PASS, `B4` PASS):** `φ_w > φ_w*_FP` classifies `25/30 = 83.3%` of non-control
  clear runs vs note 47's `18/30 = 60.0%` and wins `9/11 = 81.8%` (`9–2`, 6 disagreement settings × 2 seeds) across
  low `Γ = 1.4–1.5` (`4–0`), high `Γ = 3.4` `g08` (`3–0` in 2D/3D), and `Γ = 3.4` `g64` (`2–0` in 2D; 3D `rise` still
  sharp `0–2` while `r_gT` already flipped to `+0.55/+0.45`).
- **3D null shift (`B2` PASS) and memory flip (`B5` PASS):** 3D `Γ = 2.0` shifts `0.0°` (`97.5° → 97.5°`) vs `+7.50°`
  shrinkage at 3D `Γ = 3.4` (`+11.25°` in 2D); `gap(k) → φ_T(k+1)` replicates blind (`sharp med r = −0.092`, `spread
  med r = +0.431`, `87.5%` positive, `lam = −0.404`).
**Note 70 ran an end-to-end pre-registered blind test of the complete Law v9 (`analysis/law_v9.py`) vs Law v8 and
Note 53 on 32 fresh 2D and 3D runs (10 new settings, zero excluded pairs in Part 1).** Strict score is `2/5` PASS
(`V2` and `V5` pass; `V1`, `V3`, `V4` beat both competitors on every metric but miss their absolute RMS bars):
- **Out-of-sample ranking:** Law v9 beats both Note 53 and Law v8 on all 24 Part-1 drifts (`×1.943` vs `×2.176` and
  `×2.438`), on the 12 Part-1 spread drifts (`×1.896` vs `×2.357` and `×2.614`, `V2` PASS), on `dil` (`RMS 0.0180` vs
  `0.0326` Note 65 and `0.0352` Note 63; `ρ = 0.741`), on `f` (`×1.522` vs `×1.976` Note 65 and `×2.270` constant
  `0.75`), and on the 7 clear Part-2 `X*` disagreement runs (`7/7 = 100%` vs `0/7 = 0%`, `V5` PASS).
- **Clean 3D `μw` clamping (zero exclusions):** keeping `μw ≥ 0.30` kept every 3D sharp control at `rise = 3–4`;
  raising `μw` cut `dil` by `4.48×` in fresh 3D (`W = 15`: `0.1070 → 0.0239`, `f: 0.168 → 0.833`) and `2.36×` in
  fresh 2D (`W = 24`: `0.0578 → 0.0245`, `f: 0.226 → 0.526`).
- **Remaining gaps exposed by `V1`, `V3`, `V4`:** small-drift sharp controls (`D_obs = 0.02–0.05`) amplify `~0.10`
  errors in `E` (`sharp RMS = ×1.99`); spread runs keep the unmodeled soft-`kn` lag boost (`median ×0.57`); 3D at
  `W = 15, μw = 0.30` dilated to `0.107` above `dil_J4`'s `0.067` (shared `A_free = 0.2174` is slightly low for 3D);
  and low-`Γ` `3D G = 2.1` showed Note 53's stiff-rebound split (`f_obs = 1.09`).
**Note 71 benchmarked frozen Law v9 (zero tuning) against the two published 3D experiments of Note 32 and diagnosed
the soft-bed lag bias (`analysis/experiments_v9.py`, `analysis/soft_lag_diag.py`):**
- **Yamada & Katsuragi (2014):** on `d = 0.8 mm, μw = 0.5` sharp, Law v9 cuts full-grid RMS from `×3.78` (Law v8)
  to `×2.12` (`median ×0.60`, `spread ×1.66`), keeps the ratio flat within 14% across `f = 50–300 Hz` (`×0.65` to
  `×0.57` vs Law v8's `×0.61` to `×0.19`), moves the fitted power law from `1.34×10⁻³ · S^0.90 · L^1.00` (Law v8) to
  `4.06×10⁻³ · S^0.59 · L^0.71` (vs their `3.6×10⁻³ · S^0.47 · L^0.82`), and raises the stated `Γ = 4, 200 Hz` point
  from `1.41` to `2.75–2.80 mm/s` (fit `3.16 mm/s`, measured `4.9 ± 0.6 mm/s`). It remains steeper in `Γ` than their
  fit and still has no sharp-bed `R` term.
- **Garcimartín et al. (2002) and 3D cylinders:** Law v9 preserves the `v/(Aω·H)` depth collapse across `H = 20–70 d`
  to `23–36%` in the upper third (looser than Law v8's `9–16%` because `E(z)` saturates faster at `H = 70 d`) and
  gives RMS `×1.360` vs Law v8's `×1.377` on the 8 `runs/cyl/*` DEM runs.
- **Soft-bed lag diagnosis:** all 39 spread runs in the 139-run corpus have stiff `kn = 500k–1M` (`L_v9/L_obs` median
  `×1.037`, RMS `×1.195`), whereas Notes 64–70 used soft `kn = 8.5k–106k` (`×0.72`). Phase-resolved Eulerian splits
  show the excess occurs on the plate during pre-takeoff/landing elastic decompression (`pre +0.118 d`, `pUp +0.022 d`,
  in-flight `aPos + aNeg = −0.059 d`) and is suppressed by lateral Janssen clamping (`W, μw`). A 1-parameter physical
  candidate `ΔL_sp = 67.0 · w_spread · f_clamp · ΔH_el · dil_J4 · √j_qs` calibrated strictly on Notes 64–65 (`n = 34`)
  retrospectively cuts Note 70 spread drift RMS from `×1.896` to `×1.223` (`med ×0.95`) with zero regression on the
  139-run corpus (`×1.320`) or `blind6` (`×1.113`); it remains descriptive until pre-registered blind testing in Note 72.
**Note 72 added optional Hertz-Mindlin nonlinear contact (`hertz=1`, preserving `hertz=0` bit-for-bit under IEEE `-O2`)
to `sim/dem.c` and `sim/dem3d.c` and ran a 32-run pre-registered blind 2D/3D test (`analysis/hertz_v9_blind.py`,
predictions committed before any run at `493b638`).** Strict pre-registered score is `1/6` PASS (`L2` PASS;
`H1–H4`, `L1` FAIL):
- **Linear soft-bed lag closure validated blind (`Part B`, 12 unseen 2D/3D runs):** frozen `Law v9 + ΔL_sp`
  (`C_sp = 67.0`) cuts tracked drift RMS from `×1.711` (base Law v9) and `×2.210` (Law v8) to `×1.299` (`med ×1.08`,
  `L2` PASS), cuts Eulerian lag RMS from `×1.564` to `×1.314` (`med ×1.24`, `L1` missed the `×1.30` bar by `0.014`),
  and confirms lateral clamping suppression (`L_obs/L_v9 = 1.15` on clamped `W = 12` controls vs `1.67` unclamped).
- **Hertz-Mindlin contact (`Part A`, 20 runs + 4 post-hoc diagnostic runs):** Pieces 1–4 transfer quantitatively on
  convective sharp Hertz beds (`μw ≥ 0.50`, `n = 8`, descriptive: lag RMS `×1.165`, drift RMS `×1.271`, zero refit),
  while `H1` failed because shallow 3D `H = 12.9, μw = 0.30, kn = 1.5e8` froze to `D_obs = 0.003–0.008` (`×2.99` vs
  Law v8 `×4.25`). `H2–H4` failed because mapping Hertz wave speed from free-fall drop tests (sonic vacuum
  `c_2D = 1.409 kn^0.236 v^0.299`) underestimated shaken overburden stiffness `k_ov = 0.75 kn^(2/3) H^(1/3)` by ~4×,
  so all 8 intended spread runs landed sharp (`rise = 3–5`). Four post-hoc soft-Hertz runs (`kn = 3e5` 2D, `1.5e5` 3D,
  descriptive) confirm that once `k_ov` crosses `X*`, Hertz beds dilate, clamp with `μw` (`0.0885 → 0.0441` in 3D),
  and follow `f = exp(−20.44 dil)` (`0.46 vs 0.46` and `0.60 vs 0.57` in 2D), while `δ^(3/2)` hardening keeps
  3D `rise_clean = 5–6`.
**Note 73 ran a 28-run pre-registered blind 2D/3D test (`analysis/hertz_kov_and_restitution.py`, predictions
committed before any run at `6d6395a`) covering Hertz-Mindlin contact with overburden stiffness `k_ov` and a
restitution sweep `e = 0.50, 0.80, 0.95`.** Strict pre-registered score is `3/6` PASS (`K1`, `R1`, `R2` PASS;
`K2–K4` FAIL):
- **Hertz-Mindlin with overburden stiffness `k_ov = 0.75 kn^(2/3) H^(1/3)` (`Part A`, 16 unseen 2D/3D runs, zero
  refit):** `K1` passes strictly on sharp Hertz beds (`D_v9` RMS `×1.420` vs Law v8 `×1.714`, `L_v9` RMS `×1.162`,
  `μw`-scaling `4.08×` in 2D and `4.16×` in 3D). Across all 16 Hertz runs (8 sharp + 8 spread), frozen Law v9 at
  `k_ov` achieves **lag RMS `×1.191`**, **drift RMS `×1.366`** vs Law v8 `×1.656` (spread `×1.308` vs `×1.595`),
  **`13/13` (100%)** `X*` classification on clear 2D+3D landings, and `dil_J4` RMS `0.0189`. `K2–K4` miss their
  strict spread bars because Hertzian `δ^(3/2)` contact hardening damps soft-bed dilation (`dil` cut `×1.18` in 2D
  and `×1.62` in 3D, `f` rises in both; clamped 3D `k3d_sp_mw80` stays at `f = 0.88–1.02`) and suppresses the linear
  soft-spring `ΔL_sp` boost (so base Law v9 `×1.308` beats `v9 + ΔL_sp` `×1.946` on Hertz).
- **Restitution invariance (`Part B`, 12 unseen 2D/3D runs at `e = ew = 0.50, 0.80, 0.95`):** both `R1` and `R2`
  pass strictly; over a 7.7× change in binary energy loss `1 − e²`, mean drift varies by only `×1.24` (2D) and
  `×1.14` (3D), and frozen Law v9 predicts all 12 runs to **`×1.146` drift RMS** and **`×1.212` lag RMS**.
**Note 74 diagnosed four remaining localized physics gaps on the existing archive (`analysis/four_gaps_diag.py`)
and formulated three zero-new-parameter / porosity-scaled refinements for blind testing in Note 75:**
- **Finite-width Janssen silo overburden in Piece 4 (zero new parameters):** replacing hydrostatic `H − z'` with
  exact silo stress `z_silo (1 − exp(−(H − z')/z_silo))` (`D_h = W` in slabs, `D_h = R` in cylinders) cuts
  139-corpus RMS from `×1.320` to `×1.306` (beating Law v8 `×1.319`), 3D `cyl` RMS from `×1.360` to `×1.276`,
  and combined with porosity scaling and `ΔL_sp` brings the full 139-run corpus to `×1.298` and `cyl` to `×1.252`.
- **2D vs 3D packing-fraction scaling of `A_free`:** scaling `A_free,3D = 0.2174 × (0.82/0.60) = 0.2971` (with
  `L_3D = 44.0` from in-sample `n64+n65`) cuts 3D `dil` RMS both in-sample (`0.0111 → 0.0098`) and retrospectively
  on `n67+n70` (`0.0175 → 0.0134`).
- **Frictional cage-locking at `μ ≤ 0.25` (zero new parameters):** multiplying `R_cage` by `(min(μ, 0.35)/0.35)²`
  leaves all `μ ≥ 0.35` unchanged while cutting `μ ≤ 0.25` give-back RMSE nearly in half (`0.1753 → 0.0909`).
- **Low-`Γ` ultra-stiff rebound (`kn ≥ 1.5e6, Γ ≤ 2.1`):** confirmed as a high-overload (`15–18 Mg`) impact pulse
  plus post-landing secondary drop; left unparameterized because a smooth shock term degraded `kn = 5e5`.
**Note 75 ran a unified 26-run pre-registered blind 2D/3D test of Note 74's refinements (`analysis/four_gaps_blind.py`,
predictions committed before any run at `a463f5e`).** Strict pre-registered score is `2/4` PASS (`G2`, `G4` PASS;
`G1`, `G3` FAIL):
- **3D porosity-scaled dilation + soft-bed drift (`G2` PASS):** `A_free,3D = 0.2971, L_3D = 44.0` cuts blind 3D
  `dil` RMS in half (`0.0309 → 0.0159`), and refined Law v9 (`+silo + poros + ΔL_sp`) cuts blind 3D spread drift
  RMS on four wide low-`μw` pairs from `×2.575` to **`×1.086`** (`med ×0.97`).
- **Low-`μ` frictional cage-locking (`G4` PASS):** zero-parameter `R_cage · (min(μ, 0.35)/0.35)²` cuts blind
  2D/3D low-`μ` give-back RMSE in half (`0.1655 → 0.0863`) and cuts drift RMS from `×4.303` to `×2.836` (`×1.367`
  on convective `μ = 0.18–0.20`).
- **Finite-width Janssen silo overburden (`G1` FAIL on `E` RMSE by `0.006`, PASS on `D` RMS and all 4 orderings):**
  cuts blind drift RMS from `×1.434` to `×1.331` and reproduces narrow-vs-wide ordering in both 2D slabs (`W = 8`
  vs `28`) and 3D cylinders (`R = 4` vs `7`), matching `s2d_W8` (`0.441` vs `0.419`) and `cyl_R4` (`0.667` vs
  `0.660`), while `E` RMSE rises `0.0739 → 0.0798` due to base Law v9 already overpredicting `cyl_R7` (`0.591` vs
  `0.499`). Narrow containers also reduce flight lag `L` itself by `1.3×–1.6×` (descriptive).
- **Low-`Γ` ultra-stiff rebound probe (`G3` FAIL by `0.012`):** at `Γ = 1.9, ω = 2.0`, `E(3e5) − E(2e6) = +0.068`
  (threshold `0.08`, noisy across `kn = 2e6` seeds `0.231 / 0.386`), `L_v9` RMS `×1.243`, and base Law v9 already
  hits drift to `×1.13` on `kn = 2e6` (`×1.23` overall), confirming no extra shock parameter is needed.
**Low-`Γ` elastic decompression slip (note 53):** adding the zero-parameter on-plate elastic decompression
term `ΔL_el = f_clamp(H, μw, μ) · j_qs(Γ) · (v_imp(Γ)/ω) · φ_eff` (reusing note 47's EMT `c_D`, note 06's
`j_qs(Γ)`, and note 50's overburden clamping `f_clamp`) passes `1/4` strict pre-registered blind criteria on
20 fresh 2D/3D runs (`runs/lowg53`, `runs/lowg53_3d`, 2 seeds per setting): all four lag sub-criteria pass
(2D `kn` knockout `×1.67`, 3D `kn` knockout `×1.48` against `×1.04–1.11` 3D seed scatter, depth `H46/H12 = ×9.87`,
low-`μ` clamping drop `0.33`, and 10-setting blind `lag_L` RMS `×1.314` vs `×2.345` note 50 and `×1.813` law v8),
while `drift_L` fails on `P1`, `P2`, and `P4` because post-landing elastic rebound on stiff beds bypasses
main-landing give-back (`E_L = 0.24–0.27` vs `0.36–0.54` on soft beds) and `lg_mu15_soft` drops to `0.001 d`
(`×2.63` on 9 settings, `×1.40` excluding that single `0.001 d` run).
Taken together as one coherent model (notes 46–50 + note 53's zero-parameter `ΔL_el`, with `f = 0.75`), it
beats note 34 / law v8 on the height bands (`158` interior `0.1053` vs `0.1133`; `232` all `0.1110` vs `0.1242`),
on `blind6` (`×1.114` vs `×1.250`, 9 runs not used to build note 53), and on `depth49` (`×1.127` vs `×1.504`,
partly in-sample). It ties law v8 on the 7 `Γ ≤ 2.3` corpus runs (`×1.535` vs `×1.536`) and fits the 30-run
extended low-`Γ` pool (`×1.363` lag / `×1.346` drift vs law v8 `×3.345 / ×3.702`), but those runs were inspected
to build note 53's formula, so these two scores are descriptive, not tests; the only test of note 53 is its
20-run blind suite. It narrows the full 139-run drift
gap to `×1.346` (`2D ×1.354`, `3D ×1.330`) vs law v8 `×1.319` (`2D ×1.319`, `3D ×1.317`; note 50 without
`ΔL_el` was `×1.366`, `3D ×1.398`).
It is **not** parameter-free from grain properties alone: it uses five measured or literature inputs (wall
layer width `λ = 2 d`, bulk speed share `0.82`, note 06's `K_fl(Γ)`, internal friction `μs = 0.35` with
`K0 = 0.507`, and drop-test wave speed `c_2D/√kn = 0.629`), and still leaves open the stiff-vs-soft post-landing
rebound give-back split at low `Γ`, ~0.10 absolute give-back errors in 3D, and ~0.11–0.20 at `μ ≤ 0.15`.
Across the five pieces of law v8, **pieces 1–4 are explained and blind-tested in 2D and 3D (notes 46–50, 53), while
Piece #5 is largely closed (~92% overall)**: `X*(Γ, gap, D)` from the pure-gravity delayed-takeoff ballistic fixed
point (`2.1 φ_w = Δφ_clear_FP`, notes 66, 68, 70) and `f = exp(−20.44 dil)` from measured dilation (6 blind
replications, notes 62–65, 67, 70) are blind-validated, and in the end-to-end 32-run blind test of **Law v9
(`analysis/law_v9.py`, notes 69–70)** it beats both Law v8 and Note 53 on every relative out-of-sample metric
(all drifts `×1.94 vs ×2.18 / ×2.44`, spread drifts `×1.90 vs ×2.36 / ×2.61` `V2` PASS, `dil` `0.018 vs 0.033`,
`f` `×1.52 vs ×1.98 / ×2.27`, and `X*` disagreements `7/7 vs 0/7` `V5` PASS), while missing three strict absolute
RMS bars (`2/5` strict) due to small-drift sharp sensitivity, the unmodeled soft-`kn` lag boost (`median ×0.57`),
3D low-`μw` dilation exceeding the shared `A_free = 0.2174` ceiling, and Note 53's low-`Γ` stiff-rebound split.
On the 139 historical runs, Law v9 ties fitted Law v8 (`×1.320` vs `×1.319`) and beats it on `blind6` (`×1.121` vs
`×1.250`; note 53 is `×1.114`) and on height bands (`0.1053` vs `0.1133`). Other documented limits are wide shallow
zero-drift trays `W/H ≥ 1.5, μw = 0.15` (note 67) and the `~23°` touchdown-to-peak offset at `Γ ≤ 1.5` (note 68).

Law v8 is built from the two halves of the drift, each measured on the grains themselves.
- **Blind test (note 28):** nine new runs, predicted before they ran, gave median ×0.93 and rms ×1.25.
  That is rms ×1.10 in 3D and ×1.33 in 2D.
- **Both halves also hold blind on the grains.**
- **About ×1.16 of the 2D error is chance between runs** (note 30): the same settings with another seed
  drift that much differently.
- **What is left:** a few 2D settings give back 0.1–0.25 more than the law for a reason not found (note 31).
  The law is also weak on small-amplitude spread landings, on drifts below 0.05 d per cycle, and on beds that
  repeat every 2 or 3 cycles (Γ ≥ 3.6).
- **Against real experiments (note 32, nothing tuned):**
  - it reproduces Garcimartín et al.'s depth collapse v ∝ Aω·H·f(Γ) within 10–16%;
  - it gets the size of Yamada & Katsuragi's wall speeds within ×0.7–1.0, assuming a wall friction of 0.5 and
    correcting for their peak-over-depth measurement;
  - it is steeper in Γ than their fit, and it has no container-radius term.
- **Novelty (note 33):** the mechanism (wall friction, an up/down asymmetry over the cycle) is in papers from
  1992–2007. A speed law with numbers, tested blind, the give-back law and the landing crossover were found
  nowhere. The two papers most likely to overlap (Lan & Rosato 1997, Lan's 1994 thesis) were read since: they do not.
- **Theory (note 34):** the give-back is local. At height z, (lag kept)/(lag given back) = z·Aω/13.5, the
  same in 2D and 3D. Law v8's 29 and 1.25 are just this law averaged over the bed's middle. It also
  predicts how the wall speed rises with height (×0.98 on 36 runs), which brings law v8 to ×0.71 of Yamada &
  Katsuragi's peak speeds. The constant 13.5 and the lag's friction function κ(μw) are still fitted. A
  Coulomb-friction model of the wall layer gets the lag's size but not its depth dependence.
- **Tests of the theory (note 35):** the give-back constant does not come from the stop travelling up the bed,
  and the lag is not limited by the wall's friction force (μw·H test, predicted before the runs). The local
  give-back law holds on new runs, except a deep bed with low wall friction, which keeps its bottom on the
  floor. New ideas are now screened with short runs (about 2 min) before long runs validate them.
- **Grain friction (note 36):** the give-back does not come from the walls (switching wall friction off over
  the late fall and the stop does not lower it; wall friction at the stop even holds it back). Law v8 holds
  for grain friction μ ≥ 0.3. Slippery grains break it differently by dimension: in 2D the bed gives back
  more and the rolls slow (μ = 0.1 stops them); in 3D the bed falls into a 3-cycle motion with a skipped flight, nothing is given back
  and the rolls get faster. Law v8's sharp/spread rule misses these landings.
- **Landing type (note 37):** the beds that give nothing back, other than spread landings, are beds that
  skip flights. In whole cycles the bed stays on the floor while its stretched top packs down. Often this
  is an exact 3-cycle pattern, already at Γ = 3, when wall or grain friction is low or the bed is deep or
  soft. Law v8's X rule misses the low-friction cases, and a fitted replacement failed its blind test. Near
  the edge the bed switches in bursts between the 1-cycle and 3-cycle motion. Over 280 cycles the averages
  are still set by the settings (seed spread ×1.09), but a 40-cycle quick run can catch a burst (drift
  ×1.8 off).
- **Skipped flights (note 38):** the flying bed's centre of mass falls freely (g_eff = 1.00), so wall drag
  does not lower an effective Γ. A skip follows a flight that lands 80–160° late. Every bed at Γ = 3 has a
  cycle-to-cycle memory (consecutive flight heights correlate at about −0.5), which an inelastic ball
  needing 40–60° to settle reproduces and a ball with restitution does not. A new drop test (`drop=h`)
  shows every bed rebounds like a spring (0.2–0.4 of its impact speed), but the beds that skip rebound no
  more than the others. What separates them is the takeoff. Beds that do not skip mostly leave 3.5–14° later
  than an inelastic ball. Beds that skip leave on time or early. That is a measurement in the run, not yet a
  prediction from the settings.
- **A reasoning pass on the constants (note 39):** the most testable fitted number was the sharp/spread
  threshold X* (0.12 in 2D, about 0.10 in 3D). Drop tests show a 3D bed stops 1.51 times more slowly than a
  2D bed at the same H/√kn. The prediction that one stopping-time threshold sorts both (written before the
  runs) failed. It put X*_3D at 0.083, just under the measured 0.084–0.116, and it misclassified 8 landings
  against law v8's 2. Only the depth-dependent part of the stop matters, which is X itself.
- **The landing threshold depends on Γ (note 40):** law v8 uses X* = 0.12 (2D) at every Γ, but it was only
  measured at Γ = 3. At Γ = 2 beds land sharp up to X = 0.20 (threshold 0.20–0.29). At Γ = 2.5, X alone
  does not sort them: at equal X the deeper, stiffer bed spreads first. Both the law v8 rule and a
  rest-window rule written before the runs fail. Law v8's give-back is off for low-Γ deep or soft beds, and so is their lag (note 41): their drift is up to ×2 law v8's.
- **Half the "lost give-back" is hidden lag; law v8 fails at Γ = 2 for deep or soft beds (note 41):**
  - In beds whose cycles differ, averaging over cycles hides part of the lag. Measured per cycle, they
    give back about half as much as regular beds, not a tenth.
  - At Γ = 2 with X ≥ 0.15, the lag and the drift are up to twice law v8's. 14–25% of the extra lag
    builds while the bed is still on the plate, the rest in flight (note 42). It is not from a higher flight
    (tested, r = 0.15).
- **What makes soft deep beds lag more at Γ = 2 (note 42):** in flight their wall layer slips about twice as
  much per unit of gap, as if κ doubled. They stay more in contact in flight than stiff beds. The
  bed-stretch idea does not explain it (r = 0.19). Next: how thick the layer that follows the wall is.
- **The wall layer's slip follows how far the bed's middle moves (note 43):**
  - The wall does not pull harder, and the slipping layer is about 2 d wide in every run.
  - What changes is the distance: at Γ = 2 the middle of a deep or soft bed swings up to 1.6 times the
    inelastic ball's gap, while its bottom barely leaves the plate.
  - The rule lag = 1.29 · lag_v8 · (middle's excursion)/(ball's gap) passed a blind test on 8 new runs
    (6 of 8 within ±25%; law v8 2 of 8). That includes a second seed whose middle moved less, and lagged
    less.
  - Predicting the excursion from the settings is still open.
- **A driven soft column predicts the excursion (note 44):** the bed is modelled as a 1D chain of layers,
  with its stiffness taken from drop tests only, driven by the plate only while in contact. It predicts how
  much the bed's middle outruns its bottom across 86 runs (r = 0.75, 91% within ±18%; at Γ < 3, r = 0.77).
  It runs 13% high at Γ = 3. Used in note 43's rule, it halves law v8's lag error at Γ < 3 (looked at after
  the fact, so a blind test is next).
- **Same settings, different runs: the hidden variable is the flight (note 45):**
  - Between seeds the lag barely differs; the give-back does.
  - Packing, contacts and order do not explain the differences, and compaction is a trace of past high
    flights.
  - What differs is how high the bed flies. Per cycle, lag and drift follow the flight height (r up to
    0.94), with a lag per unit of flight set by the wall friction.
  - The Γ = 2 pair of note 43 is one seed flying 1.4 times higher.
  - Next: what sets the flight-height distribution.
- **Rolling-wedge model for κ(μw, μ) (note 46, backed by blind test):**
  - Force and torque balance on a wall grain rolling between a flat wall and a bulk neighbour, with spin
    braking from 1 bulk + 2 vertical wall neighbours under isotropic flight stress, gives
    κ_E(μw, μ) = min(1/2, (2/π)·arctan(min(μw, 3μ))).
  - The 1/2 ceiling is pure rolling (v = v_w/2), checked at μw = μ = 1.5 (0.496, `runs/ko46_pre`), in a
    zero-gravity shear cell (0.45 at μw = 1.0, 0.51 at μw = 1.5, `sim/couette_kappa.c`), and with rough
    walls that break past 1/2 (0.78 shaken, 0.98 in the shear cell).
  - Blind test on 5 new 2D (μw, μ) settings (`runs/rw46`, predictions committed at `7cb4462`): passes 3 of 4
    criteria, RMSE 0.038 vs 0.138 for law v8. Used inside law v8 on the 139 runs without the depth ODE, it
    gives rms ×1.38 unless scaled by one fitted factor 0.76 (then ×1.32, matching law v8).
  - Open: the corner μw ≈ 3μ is rounded, and 3D saturates lower (~0.37) than 1/2 at μw ≥ 1.0.
- **Depth factor and landing threshold X*(Γ, D) (note 47: X* backed by blind test, depth partial):**
  - A momentum balance on the 2 d wall layer during flight (`λ m du/dt = μw F_n (1 − u/(κ_E V_C))`), using
    measured λ = 2 d, bulk speed share 0.82, and note 06's K_fl = 0.064 at Γ = 3, reproduces the shape of
    `0.89·(H/30)^0.25` without refitting the five lag constants (`×0.98/×1.30` on 139 runs vs law v8's
    `×1.00/×1.32`). Putting heavy grains on top of a shallow H = 10 d bed (`runs/ko47_lid`, `top_mult = 10`)
    raises F_n and wall slip (+50% in the archived pair, +38% in a fresh matched pair with the committed
    simulator), confirming confining force drives most of the depth effect.
  - Blind test for depth (`runs/depth47`, committed at `9223674`): passes only 1 of 4 criteria with fixed
    K_fl = 0.064 (P1 passes: H10/H30 shifts +0.130 with μw and μ, ruling out a universal `(H/30)^0.25`; P2–P4
    fail, mainly because K_fl drops at Γ = 2). Restoring note 06's fitted K_fl(Γ) = 0.0215·(Γ − 1)^1.5 after
    the fact lowers the 8-setting slip RMS from ×1.40 to ×1.17, so the Γ side of the depth model still needs
    a fresh blind test.
  - For X*: fixing a 0.065 early-trigger bug in note 39's drop analysis removes t0 = 0.060. Effective Medium
    Theory for linear springs (k_t/k_n = 2/7) gives the 2D/3D wave-speed ratio √(69/40) = 1.313, and extra
    seeds (`runs/ko47_g25`) show note 40's Γ = 2.5 split was 1-seed noise. The threshold
    X*(Γ, D) = X0(D)/(Γ − 1) (X0 = 0.247 in 2D, 0.188 in 3D) passes 2 of 2 blind criteria (`runs/xstar47`,
    `runs/xstar47_3d`: 8/9 overall vs 4/9 for law v8; 5/6 head-to-head vs 1/6) and classifies 318/328 (97.0%)
    of clear runs in the repo. The 1/4 prefactor in X0 and the 0.75 spread factor remain empirical.
- **Two-part model for the give-back length ℓ0 = 13.5 (note 48: μw dependence backed by blind test, amplitude partial):**
  - Phase-switched friction tests (`sim/dem.c` with `mu_land`, `muw_land`; `runs/ko48_land`, verified by
    `analysis/knockouts_46_48.py`) separate two effects at landing: (1) grains that slipped past d/2 during
    flight change neighbours and do not snap back even with zero friction at landing (5 frictionless-landing
    runs, 20 interior bands: RMSE 0.086 for `1 / (1 + (z/H)·lag/(d/2))`); (2) when both μ and μw are active
    at landing, wall-layer shear brakes the upward push with Janssen average `(1 − exp(−z/z_J))/(z/z_J)`,
    giving z_J = 11.35 d for λ = 2 d and literature internal friction μs = 0.35. Only one of the 23
    archived landing runs was made with the committed simulator; fresh controls reproduce 4 of 5 checked
    settings within 0.035 (the odd rise at landing wall friction 1.5 is not reproduced).
  - Blind test (`runs/gb48`, `runs/gb48_3d`, predictions committed at `65ef865`): passes 4 of 4 criteria and
    is closer than note 34 on all 7 settings (RMSE 0.0986 vs 0.1533). At fixed Aω = 2.00, raising μw from
    0.35 to 1.00 drops E_L by 0.291 in 2D and 0.186 in 3D (note 34 predicted 0). However, the criteria mainly
    tested the direction and size of these shifts, and absolute errors still reach 0.15 (`gb_mid_mw035`) and
    0.19 (`gb_hiom_H43`, where E_L = 0.233 falls faster than the 1/z Janssen tail).
  - Combined with notes 46–47, the full model matches law v8 about as well with fewer fitted numbers
    (158 interior bands 0.1136 vs 0.1133; all 232 bands 0.129 vs 0.124; 139 runs ×0.99/×1.36 vs ×1.00/×1.32;
    blind6 ×0.96/×1.21 vs ×0.94/×1.25). When μ < 0.25 over the whole cycle (`runs/q36`, `runs/rw46`), the bed
    unjams and E climbs to 0.75–1.01, well above the model (0.46–0.63).
- **Depth ODE across Γ (2D and 3D) and 3D rolling ceiling of κ (note 49, backed by blind test):**
  - Feeding note 06's saturating flight-stress law K_fl(Γ) = 0.080·exp(−J_qs(Γ)/0.25) into note 47's depth
    ODE (no new fitted constants) passes a fresh pre-registered blind test on 17 new runs (`runs/depth49`,
    `runs/depth49_3d`, predictions committed at `7482fd0`): **4 of 4 criteria pass**. In 2D (`μw = μ = 0.5`),
    `slip_E(H10)/slip_E(H30)` rises monotonically from 0.420 (Γ = 1.8) to 0.495 (Γ = 2.4) to 0.541 (Γ = 3.4),
    a +0.120 shift (predicted +0.128; law v8 predicts 0.000 at 0.766). In 3D at Γ = 2.0, `H10/H28` drops to
    0.356 (predicted 0.514; law v8 0.777), and ODE lag beats law v8 (×1.34 vs ×1.80). Across all 9 depth
    settings, `slip_E` RMS is ×1.166 (×1.160 at measured H) and `lag_L` RMS is ×1.257 vs law v8's ×1.508.
    On deep low-Γ beds (`d49_G18_H30`, `d49_3d_G20_H28`), `slip_E` matches within 4–5% while `lag_L` is ~50%
    higher due to pre-takeoff slip (notes 41–42), which also nudges the 139-run drift RMS from ×1.36 to ×1.39.
  - For 3D spheres, averaging the out-of-plane rolling lever arm R cos ψ over an isotropic hemisphere lowers
    the pure-rolling ceiling of κ from 1/2 = 0.500 (2D) to `2 − π/2 = 0.429` (3D) while staying identical to
    2D at μw ≤ 0.50. The blind 3D ceiling run (`d49_3d_mw150`, μw = μ = 1.50, H = 28.3 d) gives `kap_E = 0.407`
    (P4 passes; 2D was 0.496), halving 3D κ RMSE across 7 runs from 0.099 to 0.048. A 3D zero-gravity Couette
    probe (`sim/couette3d.c`) confirms rolling takes over (sliding 23–33%) with a single-row jump of 0.33–0.35.
- **Overburden-weighted Janssen give-back model for ℓ0 (note 50, backed by blind test on shifts and amplitude):**
  - Causal friction-off knockouts (`runs/ko50_gb`) show `gb_hiom_H43`'s entire drop (`0.971 → 0.219`) is
    frictional hold at landing and grows with the overburden `(H − y)` above height `y`. Replacing note 48's
    constant-stress `javg(z, z_J)` by the overburden-to-Janssen force ratio averaged over pushing slices below
    `z`, combined in series with flight cage-breaking, gives
    `E(z, H) = 1 / (1 + (z/H)·lag_ode/(d/2) + z(H − 2z/3)/(2 z_J²))` with `z_J = λ/(K0·min(μw, μ, 0.35))`
    (`K0 = 0.507`, `z_J = 11.35 d` on plateau, no new fitted parameters).
  - Pre-registered blind test (`runs/gb50`, `runs/gb50_3d`, predictions committed at `327214e`): **4 of 4
    criteria pass**. At fixed height `z = 8 d`, `E(z = 8 d)` drops `+0.481` in 2D (`0.970 → 0.586 → 0.489`
    across `H = 12 → 28 → 48`) and `+0.282` in 3D (`0.667 → 0.385` across `H = 12 → 30`), matching the predicted
    drop where note 34 predicted `0.000` and note 48 predicted the opposite sign (`−0.04`). Lowering `μ` from
    `0.50` to `0.15` raises `E_L` by `+0.286` at `H = 18` and `+0.386` at `H = 38` (4-setting RMSE `0.084` vs
    `0.192` and `0.269`). Across all 9 settings, mid-bed RMSE is **`0.0766`** (note 48 `0.1505`, note 34
    `0.1980`), with `E_L = 0.253` vs `0.243` at `H = 48, ω = 3`.
  - Across the repo (coherent note 49 + 50 model with K_fl(Γ) and κ_3D): beats note 34 and note 48 on 158
    interior bands (`0.1054` vs `0.1133`), all 232 bands (`0.1111` vs `0.1242`), and `blind6` (`×1.17` vs
    `×1.25`), cuts low-`μ` (`μ < 0.25`, n = 15) RMSE from `0.318` to `0.200`, and gives `×1.37` on all 139
    runs (`2D ×1.35`, `3D ×1.40` vs law v8 `×1.32`). Absolute give-back errors remain ~0.10 in 3D (`gb50_3d`
    RMSE `0.096`) and ~0.11–0.20 at `μ ≤ 0.15`.
- **Delayed-takeoff Floquet ansatz for `X*(Γ, D)` and Period-2 spread give-back (note 51 — Piece #5 remains partial):**
  - Pre-registration causal knockouts (`runs/ko51_xstar`, 10 runs) show `X*` is invariant to grain/wall
    restitution across `e = 0.10, 0.80, 0.95` and to wall friction (`μw = 0.00`), is a subharmonic
    period-doubling bifurcation (not single-cycle impact broadening), and brackets `X*(4.0) ∈ [0.072, 0.084]`
    where stiff beds sit in a sharp locked Period-2 orbit (`ac1 = −0.97, ac2 = +0.97`).
  - As a physical ansatz (using measured drop-test wave speed `c_2D/√kn = 0.629` and EMT `√(69/40)`),
    equating `2 H ω / c_D` to the bouncing-ball period-doubling delay `Δφ_crit(Γ)` (`|dφ_land / dφ_0| = 1`)
    predicts a low-`Γ` plateau below `Γ ≈ 1.8` where note 47's `0.247 / (Γ − 1)` diverges.
  - Pre-registered blind test (`runs/xstar51`, `runs/xstar51_3d`, 24 runs, predictions committed at `34bafb5`):
    **`P1` FAILS (inconclusive):** the pre-registered rule required `≥ 4/5` clear head-to-head calls, and the
    result is `1–1` (`2/2` controls) with 3 runs landing right on the `rise = 9.0–10.0` boundary. Still,
    `f2_G15_hi` (`Γ = 1.5, X = 0.377`) lands clearly spread (`rise = 13.5`), **falsifying note 47's `1/(Γ − 1)`
    divergence (`0.494`)** and pinning a low-`Γ` plateau at `X*(2D) ≈ 0.29`, `X*(3D) ≈ 0.22` (ratio `1.28` vs
    EMT `1.313`). Across all 450 clear repo runs, the Floquet ansatz scores `429/450 (95.3%)`, slightly behind
    note 47's `437/450 (97.1%)` (`3D`: both `85/88 = 96.6%`). **`P2` PASSES** (3D `e = 0.10` spreads at
    `X = 0.135`, `rise = 15.0`), confirming restitution invariance in 3D (both formulas predicted spread).
  - **`P3` PASSES (3/3)** on three controlled `kn`-only pairs at fixed `(H, Γ, ω, μw, μ)` in 2D and 3D:
    crossing `X*` collapses high-flight give-back to `E_high = 0.04–0.07` (`E_high/E_low = 0.02–0.10` vs
    `0.59–0.91` stiff, `r_rise = −0.66` to `−0.80`). **Withdrawn by note 59:** the collapse is a phase-0 bookkeeping
    artifact; booked per flight, `E_high/E_low = 0.44–1.27`.
  - **`P4` metric caveat and open factor `f`:** pre-registered `P4` named the run-averaged `E_L = 1 − drift_L/lag_L`,
    which collapses to near zero (`0.57 → 0.02`, `0.62 → 0.09`, `0.65 → 0.00`) due to note 41's phase-jitter
    smearing of `lag_L`, whereas per-cycle `E_agg` drops by about half (`0.58 → 0.29`, `0.66 → 0.42`,
    `0.66 → 0.21`, ratios `0.49, 0.64, 0.32`). Both meet `≤ 0.75`, and `|drift|` jumps `2.51×–3.34×`, but
    `f = 0.00` beats `f = 0.50` on these 3 very soft (`kn = 8e4–1.5e5`) runs (`×1.25` vs `×1.60`, because
    softening `kn` also boosts `lag_c` by `×1.37–1.46`), whereas across all 139 runs `f = 0.00` is worse
    (`×1.47–×1.50` vs `×1.39` for `f = 0.50` and `×1.36–×1.37` for `f = 0.75`). Thus `f` is not yet pinned
    down and needs a blind test at stiffer `kn` with the chosen metric fixed beforehand.
- **Blind stiff-`kn` test of the spread give-back factor `f = 0, 1/2, 0.75, 1` (note 52 — `f = 0` falsified, `f = 0.75` wins overall, `f = 0.50` wins 3D; Piece #5 remains partial):**
  - Pre-registered blind test (`runs/spread52`, `runs/spread52_3d`, 18 runs across 6 stiff pairs at `kn ≥ 4.5e5`,
    predictions committed at `ea8b8d3` with per-cycle `E_agg` fixed beforehand as primary metric and `E_L`
    also shown).
  - Soft-`kn` lag confounding is removed (`lag_c(spread)/lag_c(sharp) = 1.01–1.17` on `6/6` pairs), and
    high-flight give-back collapses on `6/6` spread runs (`E_high/E_low = 0.03–0.08`). **Withdrawn by note 59** (bookkeeping artifact).
  - **`f = 0.00` is decisively falsified:** it is worst on model tracked-drift RMS (`×1.483` vs `×1.258` for
    `1.00`, `×1.175` for `0.50`, **`×1.099` for `0.75`**) and on bias-free pair-calibrated drift RMS (`×1.516`
    vs `×1.426` for `1.00`, `×1.208` for `0.50`, **`×1.195` for `0.75`**), and `E_agg` stays `0.29–0.46`.
  - **Strict pre-registered criteria for `f = 1/2` fail (`0/5`):** `f = 0.75` wins both overall drift RMS
    metrics, and two 2D stiff controls at `Γ = 3.5, 3.8` (`> Γ_pd = 3.3`) were already Period-2 (`rise = 8–9`,
    `r_rise = −0.78, −0.83`) at `kn = 2.5e6`. On the 3 clean 3D pairs (truly sharp `rise = 3–4` vs spread
    `17–18`), bias-free pair drift puts **`f = 0.50` first at `×1.041`** (`f_drift = 0.53, 0.41, 0.56`,
    mean `0.500`, vs `×1.222` for `0.75`), while `f_agg` averages `0.71` because low flights recover more.
    Thus `f = 0` is ruled out, `f ∈ [0.50, 0.75]` holds, and Piece #5 remains partial.

![summary](results/summary_figure.png)

## 1. The mechanism (realistic stiff grains): a friction ratchet that runs in free flight
Once Γ > 1 the bed leaves the floor every cycle and flies as an almost solid block. Then:

1. **The flying block stays squeezed sideways.** The impact compacts the bed (the floor stops
   the bottom, the top keeps falling). In flight the compressed bed rebounds into a slow
   re-expansion, and the stress that drives that rebound (≈ 2 grain weights per wall grain at
   Γ = 3, depth 29 d, nearly isotropic) presses the bed on the walls. So the walls keep rubbing
   during flight. Its size follows from an exact momentum identity (note 06):
   N_f ≈ 0.08·H·exp(−J_qs(Γ)/0.25) mg/d, where J_qs is the share of the weight carried by the floor
   after the impact.
2. **The walls slide past the block.** While the block rises relative to the box, friction
   pulls the wall layer **down**. While it falls back, friction pushes it **up**. Friction is
   fully mobilised (|F_t/F_n| = μw). How far the walls slide is set by kinematics: the largest
   bed–box gap of a bouncing bed, g(Γ)·A. The wall layer follows a share κ(μw) ≈ 0.25 of it at
   μw = 0.5 (note 18).
3. **Free fall keeps velocity differences; landing erases them.** The down-pull comes first,
   so the wall layer lags the bulk for the whole flight and ends each cycle lower. The measured
   lag has the exact shape of the time-integral of the measured wall friction
   (panel c, no fitting except a layer width of ~3 grains). The landing impact gives back about
   half of it.
4. **Continuity closes the roll.** A 1–3-grain layer slides down each wall (~0.26 d/cycle
   at Γ = 3, ω = 2), and a slow broad upflow rises in the middle.

Causal checks:
- Switching wall friction off during lift-off cuts the rolls the most; switching it off during
  landing makes them stronger (panel b).
- Frictionless walls give almost no drift (panel a; one W = 20 run shows a weak *upward*
  drift, +0.07 vs −0.26 with friction), and a box without walls gives none.
- Tilting the walls outward weakens the rolls and **reverses them above ~15°**, inward
  strengthens them (panel g). That is the known experimental signature, recovered here from
  the mechanism.

## 2. The scaling law
**Law v8 (note 27), the current best, built from the drift split measured on the grains.** The flight lag is
0.89·κ(μw)·g(Γ)·A·(H/30)^0.25. A sharp landing gives back the share E = 1/(1 + (H·Aω/29)^1.25) of it, the
same in 2D and 3D: the more momentum per floor area the column brings to the landing, the less the wall
layer recovers. A spread landing (X > X*) gives back 0.75 of that. drift = −lag·(1 − E). Only 28 grain budgets and one constant went into it. Over
139 runs it gives median ×1.00 and rms ×1.32, and ×1.16 where the drift is at least 0.15 d per cycle (law v6:
×1.26). Small drifts (< 0.05) are still ×1.66. **It passes a blind test (note 28):** nine new runs, 2D and 3D,
kn = 5e5–3e6, predicted before the runs, give median ×0.93 and rms ×1.25 (criterion: median ×0.8–1.25, rms
< ×1.3). Its lag and give-back share also hold blind on the grains, so the score is not two errors cancelling. On all
46 valid grain budgets (note 29) its constants do not move; the give-back share is within 0.06 in 3D and 0.11 in
2D, where four runs give back 0.2–0.3 more than the law for reasons not yet found. Part of that is chance: the same
2D settings with another seed change the drift by rms ×1.16 (note 30), so no law can match single 2D runs better
than that.

**Law v6 (note 22), from Γ, ω, μw, H and the grain stiffness kn (2D and 3D).** It is
law v5 below, with one change: the crossover from a sharp to a spread landing is not a fixed depth.
The landing spreads when an elastic wave needs more than ~1/50 of a cycle to cross the bed:
X = H·ω/√kn > X*, with X* ≈ 0.12 in 2D and 0.09 in 3D. So H* = X*·√kn/ω, which is 40 d at kn = 5e5, ω = 2.
Before the runs, this rule called 20 of 21 landings right, and a fixed depth called 14. In-sample on the
Γ = 3 runs it gives rms ×1.38 in 2D and ×1.44 in 3D (law v5: ×1.65 and ×2.53). Blind in 3D (note 23,
seven new runs): the landing type is called right in six of seven, and the speed is ×0.67 (median) at the
measured depths. Moving the 3D crossover to X* = 0.09 to match those runs (note 24) gives, with the 2D
constants: median ×0.98, rms ×1.42 over all 40 3D runs, and ×1.01, rms ×1.21 on a 3D series of ten
sharp landings. **A second blind test in 3D (note 25), with every constant fixed before the runs, passes:**
seven new runs (slabs and cylinders, Γ = 2.4–3.4, ω = 1.4–3.5, μw = 0.45–0.7, H = 12–40 d) give median ×0.97,
rms ×1.21 (criterion: median ×0.8–1.25, rms < ×1.5). Not yet blind-tested: the √kn factor in the speed,
and law v6's speed in 2D. **Blind in 2D (note 26) it fails narrowly:** eight new runs at kn = 5e5–4e6 give
median ×0.90, rms ×1.52. The landing type is right in all eight, so the √kn rule holds, but the speed is
too slow in stiff, deep beds and too fast in three others. Law v7 (note 26) corrects both halves. The lag grows with depth as
(H/30)^0.4 in 2D and 3D alike. The give-back cap peaks at Γ = 3 and barely depends on depth. In-sample it
only reaches rms ×1.33 (2D) and ×1.30 (3D), because the speed is a small difference of two terms.

**Law v5 (notes 19–21), from Γ, ω, μw and H only (2D).** It takes law v4's
flight lag below. The landing then gives some of it back, in one of two ways:
- **Sharp landing** (H < 40 d): it gives back a capped amount,
  G_max·(1 − exp(−|lag|/G_max)) with G_max = k(Γ)/H, k ≈ 5.9 (Γ − 1.5) d².
- **Spread landing** (H ≥ 40 d): only the bottom ~10 d gives back (ℓ = 10 d).

Blind, on six new runs: median ×1.10 and rms ×1.62. The landing half holds within 13% in most runs;
the remaining error is in κ.

**Law v4 (note 18), simpler and better than law v2 below.** In flight the box falls away from the
bed. The largest gap is pure kinematics of a completely inelastic bouncing bed, g(Γ)·A, with g = 0.13,
0.54, 1.27, 2.37 and 2.71 at Γ = 1.2, 1.5, 2, 3 and 3.5. The side walls slide down past the bed by that
gap, and wall friction drags the wall layer along by a share κ(μw). So the flight lag is

lag = κ(μw) · g(Γ) · A, with κ ≈ μw/2 at low friction, levelling off near 0.4 (κ = 0.25 at μw = 0.5).

- κ = 0.16–0.36 in 57 of 61 runs at μw = 0.5: Γ = 1.2–4, ω = 1.4–8, depth 13–59 d, 2D, 3D slab and
  cylinder. The predicted lag is within rms ×1.26 over all runs with Γ ≤ 4.
- With the two-length landing rule (note 15), the drift is within rms ×1.41 over all runs with Γ ≤ 4,
  against ×1.84 for law v2.
- It fixes law v2's misses at low Γ (Γ = 1.5: −0.036 against −0.033 measured; law v2: −0.006) and at
  low wall friction.
- It gives v ∝ Aω at fixed Γ (Yamada & Katsuragi's S^0.47), and a Γ factor that vanishes near
  Γ ≈ 1.2 and levels off above Γ ≈ 3.
- It is weaker at small amplitude (A < 0.3 d, rms ×1.6). There the lag stays near 0.5 A for Γ = 2–4.
- **Law v4p** uses only Γ, ω, μw and H: ℓ = 10 d if H > 45 d or Γ ≥ 3.5, else 23 d. In-sample it gives
  rms ×1.37. **Blind**, on six new runs predicted before they were run, it gives median ×0.90 and
  rms ×1.91 (law v2: ×2.81). The flight lag holds blind (four runs within 3–22%). The landing
  give-back does not: the two misses (×2.8) are runs where the landing gave back ~80%.

Law v2, kept for the record:
u_wall ≈ −c · N_f · I_C(Γ) · g/(ω²d) grain diameters per cycle, with

N_f = κ ρ g H · F∞ · exp(−J_qs(Γ)/j) ≈ 0.08 · (H/d) · exp(−J_qs(Γ)/0.25) mg/d.

I_C(Γ) (flight memory) and J_qs(Γ) = 1 − u_land/2π (share of the weight impulse the floor
delivers quasi-statically after the impact; 0 above Γ ≈ 3.3) both come from a rigid inelastic
bouncing ball with no parameters (`analysis/bball.py`). The depth factor and the absence of ω in
N_f follow from the momentum identity and rate independence (note 06). F∞ = 0.068 and j = 0.25 are
fitted on five stress runs (Γ = 2–4), κ = 1.13 is measured, and c = 0.035 comes from one reference
run. None of these use the test sweep. Result (`analysis/scaling2.py`, `results/scaling_law_v2.png`):
- sweep N_f within a factor 1.33 rms (the old straight-line fit, made on the sweep itself, gave 1.38);
- Γ = 1.5 predicted before the run (0.13 vs 0.12 mg);
- drift within a factor 1.44 (mostly 20%) for ω = 1.4–2, depth 15–59 d, restitution 0.6–0.95 and
  wall friction 0.25–1; now also Γ = 4 (within 10%) and Γ = 5 (×0.74).

The first version (u_wall ≈ −1.5×10⁻³·H·(Γ − 1.31)·I_C·g/ω², note 05) had a straight line in Γ.
It overshot at Γ ≥ 4 and invented a threshold Γ₀ = 1.31 that the stress does not have.

## 3. Predictions you could test on a real shaker
- **No sharp onset**: the rolls fade smoothly as Γ falls (wall drift −0.26, −0.06, −0.03,
  −0.012, −0.004 d/cycle at Γ = 3, 2, 1.5, 1.3, 1.2). The in-flight stress dies exponentially as
  the floor carries the bed longer after each impact. An apparent onset near Γ ≈ 1.2–1.5 is what
  a finite-length experiment would see.
- **Above Γ ≈ 3.3 the wall stress saturates** (the bed relaunches as soon as it lands). Rolls still
  grow up to Γ = 4 only through longer flights.
- At fixed Γ, slip per cycle ∝ **1/ω²** (∝ shaking amplitude), i.e. wall speed ∝ Aω. This holds
  from A = 0.75 d down to A ≈ 0.08 d (ω = 2 to 6, within ~30%; note 13). It falls to half below
  ~0.05 d.
- Wall-layer speed **grows with bed depth** (∝ H, tested 15–59 d at width 20 d).
- **The depth where the speed stops growing falls as 1/f** (note 22). Above H* the landing spreads and
  the bed keeps nearly all its lag. H* = X*·c/ω, with c the speed of sound in the bed and X* ≈ 0.10:
  for 2 mm glass beads, H* is roughly 70–230 grains at 15 Hz and 20–70 at 50 Hz. This is only an
  order of magnitude, because real contacts are Hertzian.
- **Restitution hardly matters**: e = 0.6 to 0.95 changes the drift by < 20%.
- **Wall friction has an onset** near μw ≈ 0.1–0.2 for these disks and **saturates** above ~0.5,
  because wall grains roll instead of sliding (note 08; drift −0.02, −0.09, −0.26, −0.37, −0.46 at
  μw = 0.1, 0.2, 0.5, 1, 1.5). Below the onset the walls rub but there are almost no rolls. **This onset is a 2D effect**: with 3D spheres μw = 0.15 already gives −0.14 d/cycle (note 16).
- **Outward walls reverse the rolls** above ~15°; even 3° inward speeds them up by ~50%.
- **Brazil nut**: a 4-grain intruder rises at exactly the roll speed (cycle 689 vs 694
  predicted). Bigger intruders (6 grains) rise faster, even without walls: a second mechanism
  adds to convection for them.

## 4. A warning for simulations (including mine)
With soft contacts (stiffness ≲ 2×10⁵ mg/d, common in DEM for speed) the bed rings after each
impact and fully fluidises. Rolls become 4–7× faster, frictionless walls convect, and the knock-out
pattern changes. Results converge only for stiffness ≥ 5×10⁵ mg/d (glass beads ≈ 10⁶–10⁷).
That holds for the bed of note 04 (H ≈ 30 d, ω = 2). Deeper or faster-shaken beds need more: the way the
bed lands depends on H·ω/√kn (note 22). At ω = 2, 44–58 d beds land spread at kn = 5e5 but sharp at
kn ≥ 1e6–2e6. A DEM with too-soft grains will put a deep bed in the wrong landing regime.
The first half of this project (notes 02–03) was done in the soft regime; its conclusions are
superseded where note 04 says so.

## 5. What is not solved
- **The locked stress is only half derived** (note 06). Its origin (the bed's rebound after the
  impact), its ∝ depth scaling and its independence from ω (for ω = 2–4) follow from momentum
  balance. Its Γ dependence is a model with two constants measured in the simulation: the
  breathing restitution R∞ ≈ 0.5 and the drain rate j = 0.25. It is not derived from grain
  properties. It is 30% low at ω = 1.4 (large amplitude). Janssen arching is ruled out:
  frictionless walls give nearly the same stress.
- **Low Γ and wall friction: a wall-layer model** (notes 07, 08). Law v2 under-predicts the drift
  ×1.9 at Γ = 2 and ×5 at Γ = 1.5, although N_f is right, and it has no μw at all. A small dynamic
  model of the ~3-grain wall layer fixes both.
  - **The cause at low Γ is the wall layer's memory, not the bed's motion.** A layered model of the
    breathing bed failed to reproduce it. The wall layer is held to the bulk by the packing's
    friction and a drag ∝ √pressure, so its lag fades fast when the bed is heavily loaded and slowly
    when it is lightly loaded (low Γ).
  - **The drift saturates with wall friction because wall grains roll.** Above μw ≈ 0.5 most wall
    grains roll instead of sliding: only 35% of wall contacts slide at μw = 1.5. The friction they
    pass on levels off near 0.45 × the wall pressure. With rotation frozen, contacts slide again and
    the friction used rises.
  - **Result.** Fed only with the rigid bouncing ball, the stress law and that rolling cap, the
    model predicts 37 runs within ×1.6 rms (law v2: ×1.9). That covers Γ = 1.2–2 (×1.7, law ×3.8)
    and μw = 0.35–1.5 (within 20%).
  - **Still wrong.** It under-predicts Γ ≥ 3.5 and deep beds (×0.6–0.7) and is ~2× low at the onset
    (μw = 0.15–0.25). It does worse when fed the measured forces (×2.3–2.6), so part of its fit is
    compensation: its contact pressure is the resting one, while the real impact presses the walls
    10× harder but with mostly static (sticking) contacts.
  - **What landing does** (note 09). A strong downward wall force at each landing (335°–15°) is static
    friction carried by the jammed bed. Switching wall friction off in that window leaves the drift
    unchanged, although its impulse equals the whole flight's. The lag is taken back earlier, during
    the impact (290°–335°): switching friction off there raises the drift ×1.45.
  - **Why measured forces misled the model** (note 10). A new simulator output separates stuck and
    sliding wall contacts. At landing, 50–85% of the wall pressure sits on grains that roll down the
    wall or have already landed and stopped. They hold back nothing. Each averaged moment mixes them
    with grains still falling and sliding. Telling the model "the wall holds nothing at landing" gives
    the measured-input version every sign right (37/37, mean ×1.10, scatter ×2.3). So the rigid-ball
    version was right for the right reason, not by compensation. While the bed rises, 20–30% of wall
    contacts roll (friction ~0.45 μw); while it falls, almost all slide.
  - **Where depth and strong shaking act** (note 11). Splitting each run's drift, without a cut, into
    the lag built in flight and the share the landing gives back: the lag hardly grows with depth
    (−0.38 / −0.47 / −0.51 d at H = 15 / 29 / 59) or with Γ above 3. The landing gives back 77% of it
    in a shallow bed, ~50% at the reference, 5% in a deep bed and 0–20% at Γ ≥ 3.5, where the bed
    lands spread out and is relaunched before it settles. So the drift's growth with depth comes from
    the landing, not from more wall pressure in flight. This is also where the wall-layer model fails
    (its landing gives back the same share everywhere). Grain spin (rolling) changes the friction
    used by 10–20% but the drift only within noise.
  - **The give-back is anchored at the floor** (note 15). Split by height, the landing gives back
    60–95% of the lag next to the floor, in every run, and less and less higher up:
    E(z) ≈ exp(−z/ℓ). The drift must vanish at the floor (no flux into it), so the lag survives only
    as high as the roll can turn the wall material inward. ℓ ≈ 15–40 d for sharp landings and
    4–12 d for spread or relaunched ones (deep beds, Γ ≥ 3.5, ω ≥ 3). With the measured lag, a
    two-length rule (ℓ = 23 or 10 d) gives the drift of 33 runs within rms ×1.26 (range ×0.58–1.59).
    The open part is ℓ: the bed's flow while it lands.
  - **The flight half is now closed** (note 18). The lag is the wall's kinematic slide past the
    bouncing bed times a friction share: lag = κ(μw)·g(Γ)·A. All the remaining dependence on depth
    and container size is in the landing give-back. In 2D at H ≈ 30 the give-back does not depend on
    the box width (W = 6–40). In deep beds it falls with width: E = 0.43, 0.14, 0.05 and 0.00 at
    W = 10, 14, 20 and 30 for H = 58. So the speed stops depending on width only above W ≈ 16 at
    H = 30, and above W > 30 at H = 58.
  - **Give-back against depth: two ways of landing** (note 19). In a long depth series (Γ = 3, ω = 2,
    W = 20, H = 10–78 d) E falls steadily from 0.87 to 0.39 up to H = 36, then drops to 0.10 by H = 44
    and stays below 0.1. The drift levels off at −0.43 to −0.47 d per cycle. Past the crossover the
    landing spreads: the floor takes the load from phase 32–35 instead of 38–40, with a peak 3–5 times
    its mean instead of 7–11. At ω = 3 (A less than half as large) the crossover sits at the same
    depth, between H = 29 and 44. So H* ≈ 30–44 d is a depth in grains, not a ratio H/A.
    - **Deep beds are predicted:** law v4's lag with ℓ = 10 d gives the drift within 13% at both
      frequencies.
    - **Sharp landings at ω = 2:** ℓ = 23 d fits H = 15–36 within 6%.
    - **Still open:** in the sharp regime at small amplitude the landing gives back almost everything
      (E = 0.88–0.98 at ω = 3, H ≤ 19), so ℓ = 23 d over-predicts the drift ×1.5–3. This is the
      blind test's miss, and the main gap left.
  - **A sharp landing gives back a capped amount, not a share** (note 20). Predicted before the runs:
    at Γ = 3, H = 30, lags of 0.9, 1.1 and 1.4 d (ω = 1.4, 1.2, 1) all gave back 0.29–0.36 d. A fixed
    share missed by ×2. A shallow bed gives back more (0.48 d at H = 15). One form fits the Γ = 3 2D
    sharp landings: given back = G_max·(1 − exp(−|lag|/G_max)), with G_max = k/H and k ≈ 8.7 d²
    (fitted after the test). It equals the ℓ = 23 d rule at ω = 2 (rms ×1.30). At large amplitude
    only the cap holds (×1.01–1.08). At small amplitude it gives E near 1, as measured. k is smaller
    at Γ = 2–2.5 (3–5 d²), in 3D and in narrow boxes. Law v5 (v4's lag, capped give-back below H*,
    ℓ = 10 d above) is the next blind test.
  - **Law v5, tested blind** (note 21). Six new runs (Γ = 2.2–3.2, ω = 1.3–3.5, A = 0.2–1.9 d,
    H = 12–54 d), predicted before they were run. Law v5 gives median ×1.10 and rms ×1.62 (law v4p:
    ×1.38 and ×1.74), with four runs within 14%. That includes the largest amplitude (×1.06) and a
    bed that gives back 88% (×0.93). With the measured lag, the landing part is within 13% on four
    runs. Its other two errors are 0.01–0.02 d per cycle, on beds that give back ~90%. The two misses
    (×1.8 and ×2.7, both at Γ = 2.2–2.4) come mostly from the flight lag: κ is 0.17–0.21 there
    instead of 0.25. The lag is also ×1.27 too small in a deep bed. The landing half now holds blind;
    the remaining error is κ's dependence on Γ and depth.
  - **The sharp/spread crossover is set by a wave crossing time** (note 22). Predicted before 26 runs
    (3D at ω = 2–6, 2D at ω = 3–6, 2D at kn = 2e5–5e6): X = H·ω/√kn > X* gives a spread landing, with
    X* ≈ 0.12 (2D) and 0.10 (3D). It called 20 of 21 clear landings right; a fixed H* = 40 d called 14.
    The deciding runs are stiff and deep: at ω = 2, 44–58 d beds that land spread at kn = 5e5 land
    sharp at kn = 1e6–5e6. Their give-back matches note 20's cap G_max = k/H within ±0.05, at depths
    outside its fit. Old and new runs, 2D and 3D, sort cleanly by X. Law v6 (law v5 with this H*) fixes
    the 3D small-amplitude misses (×0.2–0.4 → ×0.95–1.3). Its remaining errors:
    - spread landings at small amplitude give back more than ℓ = 10 d says (×1.5–2.6 too fast);
    - stiff deep beds lag more than law v4 says (κ = 0.32–0.36, ×0.66–0.74).
  - **Law v6, tested blind in 3D** (note 23). Seven new 3D runs (five slabs, two cylinders; Γ = 2.2–3.5,
    ω = 1.8–5, μw = 0.4–0.8), predicted before they were run. The two cylinder predictions used a
    depth ×2 too large (my mistake when converting grain count to depth). At the measured depths the law
    gives median ×0.67 and rms ×1.55, all seven runs too slow. The lag holds (×0.92). The landing type
    is right in six of seven; the miss is at X = 0.094, so the 3D line is at X* ≈ 0.09. The error is
    in the landing near the crossover, not in a general 3D shortfall (corrected by note 24).
  - **A sharp 3D landing gives back about the 2D cap** (note 24). A series of ten sharp 3D landings
    (Γ = 2.5–3, ω = 1.5–2, H = 10–30) gives k ≈ 8–10 d² at H ≤ 18, falling to 4–7 at H = 22–30
    (2D: 8.9). Law v6 with the 2D constants gives median ×1.01, rms ×1.21 on it. Two cap forms were
    written before the runs, but both were calibrated on one old run and both gave back too little.
    Note 23's "half the 2D cap" is withdrawn. Errors left in 3D:
    - the give-back fades near the crossover (X = 0.065–0.085: ×0.6–0.7);
    - spread landings at small amplitude in cylinders (×1.3–2.6).
  - **Law v6 passes a second blind test in 3D** (note 25). Seven new runs, predicted with every
    constant fixed and with the depth per grain read from the right runs: median ×0.97, rms ×1.21, landing
    type right in all six clear runs. The one miss (×0.66, a cylinder at X = 0.071) is in the band near
    the crossover where note 24 said the give-back fades. The lag (×0.94) and the landing (×0.85 with the
    measured lag) each carry a small error, and the two partly cancel. Both 3D blind tests together:
    median ×0.93, rms ×1.30 (14 runs); runs within a few percent of X* = 0.09 can land either way.
  - **Law v6 fails a blind test in 2D, narrowly** (note 26). Eight 2D runs at four stiffnesses: median
    ×0.90, rms ×1.52 (criterion ×1.5); the landing type right in all eight. Two findings:
    - the flight lag grows with depth, as (H/30)^0.4 · exp(−0.24(Γ − 3)) in both 2D and 3D. This is what
      notes 21–25 read as "κ low at small Γ" and "κ high in stiff deep beds";
    - the give-back cap, solved from the measured lag, peaks at Γ = 3 (k ≈ 10 − 6|Γ − 3| d²). Note 20's line
      had been extrapolated past Γ = 3. The cap barely depends on depth (∝ H^−0.1), and spread landings
      follow the same capped form with a cap ten times smaller.
    Law v7 combines these: rms ×1.33 (2D) and ×1.30 (3D) in-sample, against ×1.38 and ×1.39 for law v6.
    It is still ×0.73 on stiff, deep beds. Fitting more forms to end-of-run totals has stopped paying.
    The next step is to measure the give-back through the landing, resolved in phase.
  - **The drift split measured on the grains; law v8** (note 27). The phase averages at fixed height,
    which every lag and give-back since note 11 used, do not add up to the tracked drift in shallow beds
    (×0–0.5): a grain carried up and down by the flight passes through heights whose average differs.
    With grain positions recorded at 48 phases (new `pstrobe_every` option), the give-back share of a sharp landing
    follows one number, E = 1/(1 + (H·Aω/29)^1.25), the same in 2D and 3D (24 runs, typical gap 0.05). The
    lag is 0.89·κ·g·A·(H/30)^0.25 (×1.12). Law v8 combines them: ×1.16 on drifts ≥ 0.15 d per cycle, and
    ×0.88 instead of ×0.72 on stiff, deep beds. Pitfall: in some runs the per-cycle drift alternates
    between even and odd cycles, so phase recordings must not sample one parity only.
  - **Law v8 blind** (note 28): nine new runs, median ×0.93, rms ×1.25; 3D ×1.10, 2D ×1.33. The two misses
    are a stiff, deep 2D bed (×0.73, lag 25% short) and a spread landing at small amplitude (×0.62). One bed
    (Γ = 2.4, ω = 3.2) moves with period 3, so phase recordings need K = 5 or 7, not just odd K.
  - **Law v8's halves on 46 grain budgets** (note 29, the ten left-out budgets redone with K = 5): lag
    ×1.14 rms, constants unchanged on refit. The give-back share is within 0.06 in 3D but 0.11 in 2D, with four
    2D runs giving back 0.2–0.3 more than the law. No single setting explains them; the bed's
    cycle-to-cycle alternation is the only weak lead. This 2D scatter is what limits the blind 2D score.
  - **Chance between runs** (note 30): seven 2D settings, each with three seeds. The drift moves by rms ×1.16
    and the give-back share by 0.07 from seed to seed. That is about twice the error bars quoted from one run.
    Two of the four outliers were unlucky seeds. Two (b6_1, depth_w3_g_N400, both with H ≈ W) give back about
    0.2 more with every seed, and lag about 20% more. Of law v8's blind 2D ×1.33, about ×1.16 is chance.
  - **Not a width effect** (note 31): at the same depth in boxes up to three times wider, the two real
    outliers still give back 0.1–0.25 more. No combination of depth, amplitude and frequency collapses the
    give-back better than H·A·ω (66 budgets). The cause is not found; law v8 is left as it is.
  - The bed's own motion is measured but not modelled: at Γ ≥ 2.5 the landing always spans ~305° to
    ~50° of the cycle, at any frequency and depth.
- The layer width (~3 grains), the bond and the rolling cap of the wall-layer model are measured,
  not derived. **Grain friction** enters non-monotonically (μ = 0.2 and
  0.9 both slower than 0.5) and is outside the law.
- **Very small amplitude.** Law v2 holds to A ≈ 0.08 d: within 0.8–0.95 at ω = 6, Γ = 3–4 and for a
  deep bed. That is the range of real experiments (0.1–0.3 d), where the 2D speeds are ×0.66–1.27
  of Yamada & Katsuragi's 3D fit (note 13). At A = 0.05 d it gives 0.47 of the simulated drift. Γ = 5
  (period doubling) is within ×0.74.
- **Rough walls** (note 14, grain-sized bumps glued to the walls) strengthen the rolls ×1.6–1.7 and
  remove the friction onset (μw = 0.15: −0.28 vs −0.03 flat). Frictionless bumps give almost
  nothing (−0.05): they hold the wall layer back in flight, but the landing gives it all back. The
  ratchet needs dissipative wall friction; roughness only amplifies it. Law v2 has no wall
  property and misses rough walls by up to ×2.2.
- **3D spheres** (note 16; slab with periodic depth, so the rolls stay 2D). The flight is the same as
  with disks: the same lag, wall pressure per wall grain and friction used. Speeds are ×0.88–1.02 of
  2D at the reference, with high friction, in shallow (H = 14) and deep (H = 57) beds, and law v2 holds
  there (×0.98–1.18). Doubling the periodic depth changes nothing (−0.240 vs −0.232).
  Spheres give back less at landing (often nothing when the landing is spread out). So they convect
  as fast as or faster than disks (×0.8–1.9), and convect at low wall friction (×5 at μw = 0.15).
  Law v2 misses low Γ more in 3D (×0.25–0.31).
- **Cylinder** (note 17; 3D spheres in a vertical cylinder of radius R, one toroidal roll as in
  experiments). With no fitted parameter the speed is ×0.93–1.18 of Yamada & Katsuragi's fit for
  R = 5–11 d, H ≈ 26 d, S ≤ 0.6, and the per-wall speed v/(Aω·H) equals the slab's. The speed
  follows Aω, not Γ: Γ = 2 and 3 at the same Aω give the same speed, which law v2 misses (×2.95).
  The depth law is not one power: shallow (H = 13) and narrow (R = 5) beds give back nearly all the
  lag at landing and almost stop, while v ∝ H above H ≈ 26. The two-length rule carries over
  (×0.98–1.21 in five of eight runs) but fails in small containers, so ℓ also depends on the
  container's size.
- **No air, no four-walled box**. Interstitial gas (known to matter for heaping) was not tested. Big-intruder rise without walls is
  observed, not explained. One run per intruder setting.
- **Checked against three experiments** (note 12, text only, no figures):
  - Pastor et al. 2007 tracked grains next to the wall. These grains land lower than free flight,
    pulled down by wall friction during the flight: the ratchet of §1.
  - Garcimartín et al. 2002 found v/(Aω·H) collapses onto one curve of Γ that rises and then
    saturates: the form of the law in §2. My runs collapse the same way within ~30%.
  - The size is ×0.6–2.3 of Yamada & Katsuragi's 3D fit over Γ = 2–5, with no tuning. My Γ
    dependence below Γ ≈ 3 is steeper than their fit.
  - The thin wall layer, the reversal with outward walls and intruders riding the rolls are still
    from memory.

## Where things are
Notes [01](notes/01_problem.md) (problem) → [02](notes/02_first_observations.md),
[03](notes/03_causal_tests.md) (soft regime, causal tests) → [04](notes/04_stiff_limit_mechanism.md)
(stiffness, mechanism) → [05](notes/05_law_tilt_intruder.md) (sweep, law, tilt, intruders) →
[06](notes/06_locked_stress.md) (origin of the in-flight wall stress, law v2) →
[07](notes/07_bed_kinematics_wall_layer.md) (bed kinematics attempt, wall-layer model) →
[08](notes/08_wall_friction_saturation.md) (wall friction saturation: rolling) →
[09](notes/09_landing_kick.md) (the landing kick is static friction) →
[10](notes/10_wall_contacts_at_landing.md) (wall contacts: rolling in flight, no hold at landing) →
[11](notes/11_spin_and_landing_giveback.md) (grain spin; the landing's give-back carries the depth and Γ dependence) →
[12](notes/12_experiments.md) (checked against three experiments) →
[13](notes/13_small_amplitude.md) (small amplitude: the law holds in the experimental regime) →
[14](notes/14_rough_walls.md) (rough walls: stronger rolls; friction, not roughness, drives them) →
[15](notes/15_giveback_by_height.md) (the landing gives the lag back from the floor up, over a length ℓ) →
[16](notes/16_3d_spheres.md) (3D spheres: same flight, less give-back, no friction onset) →
[17](notes/17_cylinder.md) (cylinder: experimental speed with no tuning; Aω not Γ; ℓ grows in small containers) →
[18](notes/18_flight_lag_law.md) (flight lag = friction share × kinematic gap; law v4; box width) →
[19](notes/19_landing_regimes.md) (give-back against depth: sharp and spread landings, crossover at a depth H* ≈ 30–44 d at ω = 2 and 3) →
[20](notes/20_giveback_cap.md) (a sharp landing gives back a capped amount ≈ k/H of wall material, not a share of the lag) →
[21](notes/21_blind_test_v5.md) (law v5 blind: landing half holds; remaining error in κ at Γ < 3 and in deep beds) →
[22](notes/22_landing_crossover_wave.md) (the landing spreads when a wave takes more than 1/50 of a cycle to cross the bed: H* = X*·√kn/ω; law v6) →
[23](notes/23_blind_test_v6_3d.md) (law v6 blind in 3D: landing type right, speed ×0.67, 3D crossover at X* ≈ 0.09) →
[24](notes/24_giveback_3d.md) (a sharp 3D landing gives back about the 2D cap; law v6 in 3D: median ×0.98, rms ×1.42) →
[25](notes/25_blind_test_v6_3d_second.md) (second 3D blind test of law v6 passes: median ×0.97, rms ×1.21) →
[26](notes/26_blind_test_v6_2d.md) (law v6 blind in 2D fails narrowly, rms ×1.52; lag ∝ (H/30)^0.4; cap peaks at Γ = 3; law v7) →
[27](notes/27_lagrangian_budget_law_v8.md) (the drift split measured on the grains: give-back share = 1/(1 + (H·Aω/29)^1.25) in 2D and 3D; law v8) →
[28](notes/28_blind_test_v8.md) (law v8 blind in 2D and 3D passes: median ×0.93, rms ×1.25; a bed with period 3) →
[29](notes/29_grain_budgets_k5.md) (left-out grain budgets redone with K = 5: law v8's constants hold; the give-back share scatters 0.11 in 2D, 0.06 in 3D) →
[30](notes/30_seed_scatter_2d.md) (the same 2D settings with other seeds: drift scatter ×1.16, twice the quoted errors; two outliers are chance, two are real) →
[31](notes/31_width_scan_outliers.md) (the two real 2D outliers persist in wide boxes: not a depth-to-width effect) →
[32](notes/32_law_v8_vs_experiments.md) (law v8 against two 3D experiments: depth collapse reproduced, speed size within ×0.7–1.0, Γ and radius trends off) →
[33](notes/33_literature_review.md) (literature review: the mechanism is known since 1992–2007; the two-phase split with numbers, the give-back law, the landing crossover and a blind-tested speed law were found nowhere; Lan & Rosato 1997 and Lan's thesis, read later, do not overlap) →
[34](notes/34_theory_attempt.md) (theory attempt: the give-back is local, (kept)/(given back) = z·Aω/13.5, the same in 2D and 3D; law v8's 29 and 1.25 are its mean over the bed's middle; it predicts the wall speed's height profile; ℓ0 and κ(μw) still fitted) →
[35](notes/35_stop_timing_and_muwH.md) (the stop does not travel at a fixed speed and the give-back starts before it: ℓ0 not from the stop; the lag is not a function of μw·H, so not friction-limited; a deep low-friction bed keeps its bottom on the floor and gives back nothing; short 100-cycle runs that record every cycle measure as well as long ones).
[36](notes/36_giveback_and_grain_friction.md) (wall friction switched off by phase window: the give-back does not need it, and wall friction at the stop opposes it; floor friction and restitution do not matter; grain friction μ < 0.3 raises the give-back in 2D but makes the 3D bed skip flights and kills it there).
[37](notes/37_left_behind_landing.md) (beds that skip flights, often in a 3-cycle pattern at Γ = 3, give nothing back; low wall or grain friction and depth cause it; a rule fitted with wall friction fails blind; one setting shows both the 1-cycle and the 3-cycle motion) →
[38](notes/38_skipped_flights_bouncing_bed.md) (free fall in flight, so no wall-drag Γ; skips follow late landings; all beds remember the previous flight; drop test: the rebound does not separate the skippers; their earlier takeoff does). →
[39](notes/39_reasoning_and_landing_time.md) (reasoning pass over law v8's fitted numbers; one landing-time threshold for 2D and 3D, predicted before the runs, fails: the 3D bed stops 1.5 times more slowly, but that does not reach the measured 3D threshold). →
[40](notes/40_landing_threshold_vs_gamma.md) (the sharp/spread threshold is not the same at every Γ: 0.20–0.29 at Γ = 2, and at Γ = 2.5 not a function of X alone; both pre-registered hypotheses fail). →
[41](notes/41_giveback_per_cycle_and_low_gamma_lag.md) (per cycle, half the lost give-back is lag hidden by averaging; at Γ = 2 deep or soft beds lag ×2 law v8, building up before takeoff). →
[42](notes/42_what_makes_soft_beds_lag_at_low_gamma.md) (the extra lag builds mostly in flight, as if κ doubled; none of the three pre-registered mechanisms fits all runs). →
[43](notes/43_lag_follows_the_bed_middle.md) (the wall layer slips by a fixed share of how far the bed's middle moves; that distance, not κ, grows in soft deep beds at Γ = 2; blind test on 8 runs passed). →
[44](notes/44_driven_column_model.md) (a soft column with drop-test stiffness, driven only in contact, predicts the middle's excursion with no fit on shaken runs) →
[45](notes/45_same_settings_different_runs.md) (seeds differ by how high the bed flies, not by its packing; per cycle the lag follows the flight) →
[46](notes/46_rolling_wedge_kappa.md) (rolling-wedge model for κ(μw, μ), blind-tested on `runs/rw46`: 3/4 criteria, RMSE 0.038 vs 0.138 for law v8; 3D ceiling ~0.37 open) →
[47](notes/47_depth_ode_and_landing_crossover.md) (wall-layer momentum ODE for depth: 1/4 blind criteria with fixed K_fl, post-hoc fix via note 06's K_fl(Γ); EMT 2D/3D ratio √(69/40) and X*(Γ, D) = X0(D)/(Γ − 1) pass blind test 8/9 overall, 5/6 head-to-head on `runs/xstar47`, `runs/xstar47_3d`, 318/328 = 97.0% on the repo; 1/4 prefactor and 0.75 spread factor remain empirical) →
[48](notes/48_giveback_cage_and_janssen.md) (two-part model for ℓ0 = 13.5 from flight cage slip past d/2 and Janssen wall hold z_J = 11.35 d: 4/4 blind shift criteria on `runs/gb48`, `runs/gb48_3d`, RMSE 0.0986 vs 0.1533 for note 34; combined model matches law v8 about as well with fewer fitted numbers, ×1.36 vs ×1.32 on 139 runs) →
[49](notes/49_depth_gamma_and_3d_kappa.md) (fresh blind test of depth ODE with note 06's K_fl(Γ) in 2D and 3D + 3D out-of-plane rolling ceiling 2 − π/2 = 0.429 for κ and `sim/couette3d.c`: 4/4 pre-registered criteria pass on `runs/depth49`, `runs/depth49_3d`; 2D H10/H30 shifts +0.120 with Γ, 3D Γ = 2 drops to 0.356, slip_E RMS ×1.166, 3D kap_E = 0.407 at μw = μ = 1.50) →
[50](notes/50_overburden_janssen_giveback.md) (overburden-weighted Janssen give-back model `1/(1 + (z/H)·lag/(d/2) + z(H − 2z/3)/(2 z_J²))`: 4/4 pre-registered blind criteria pass on `runs/gb50`, `runs/gb50_3d`; opposite-sign fixed-z = 8 d drop confirmed in 2D `+0.481` and 3D `+0.282`; 9-setting RMSE `0.0766` vs `0.1505` note 48 and `0.1980` note 34; beats note 34 on all 158 and 232 height bands and improves `blind6` to `×1.17`) →
[51](notes/51_xstar_floquet_and_p2_giveback.md) (delayed-takeoff Floquet `X*` ansatz vs `X0/(Γ − 1)` and Period-2 high-flight give-back collapse: `P2` and `P3` pass on `runs/xstar51`, `runs/xstar51_3d`, `Γ = 1.5` falsifies `1/(Γ − 1)`, `P1` head-to-head fails `1–1` with 3 boundary runs, and `P4` exposes phase-smearing between `E_L` and `E_agg` plus soft-`kn` lag amplification; Piece #5 remains partial) →
[52](notes/52_stiff_spread_giveback_factor.md) (stiff-`kn` blind test separating `f = 0, 1/2, 0.75, 1` on `runs/spread52`, `runs/spread52_3d`: `f = 1/2` fails `0/5` pre-registered criteria, `f = 0` ruled out in stiff regime at `×1.48/×1.52`, `f = 0.75` wins overall `×1.099` and `f = 0.50` wins 3D pair drift `×1.041`, within seed scatter; Piece #5 remains partial) →
[53](notes/53_low_gamma_elastic_slip.md) (zero-parameter on-plate elastic decompression slip `f_clamp · j_qs · (v_imp/ω) · φ_eff` at low `Γ`: `1/4` strict pre-registered blind pass on 20 fresh 2D/3D runs `runs/lowg53`, `runs/lowg53_3d` — all four lag sub-criteria pass cleanly including `kn` knockouts `×1.67` 2D / `×1.48` 3D, `H46/H12 = ×9.87`, `μ15/μ50 = 0.33`, and 10-setting blind `lag_L` RMS `×1.314` vs `×2.345` N50 / `×1.813` v8; `drift_L` fails on `P1/P2/P4` due to stiff-`kn` post-landing rebound bypassing give-back and near-zero `lg_mu15_soft = 0.001 d`; coherent 139-run drift improves `×1.366 → ×1.346`, `3D ×1.398 → ×1.330`, `Γ ≤ 2.3 ×1.804 → ×1.535`, `blind6 ×1.114`, `depth49 ×1.127`, and in-sample 30-run extended low-`Γ` `×4.46 → ×1.36`) →
[54](notes/54_two_stage_return_map.md) (Piece #5 as a two-stage return map, impact-oscillator graft: P1 and P2 fail on 251 existing runs, ball stage has the exact ball's sign but `0.77×` its slope in 2D; descriptive: the `X*` crossover is landing-phase scatter, not a period doubling; Piece #5 remains partial) →
[55](notes/55_landing_scatter_mechanism.md) (42 fresh 2D runs with visible flights at `Γ = 1.6–3.0`: landing scatter = `1.2 ×` exact-ball slope `×` takeoff jitter (`41/42`), spread ⇔ scatter `> 20°` (`89%`); note 47's `X0/(Γ − 1)` beats Floquet at `Γ = 1.6`; pre-registered A1, A2 and M3 fail; post hoc, takeoff jitter collapses on `X(Γ − 1)`, `ρ = 0.90`) →
[56](notes/56_omega_pairs.md) (24 `ω`-pair runs at fixed `X`, `Γ`: all pre-registered readings miss; `X*` holds across `ω` at `Γ = 2` but moves about 20–30% lower at `Γ = 3` with a 4× larger flight gap; the jitter-to-scatter factor is not general) →
[57](notes/57_chain_jitter.md) (note 44's 1D elastic chain jitters at takeoff at every `X` from `0.5 X*_47` and every damping: no crossover, so a disorder-free column cannot give `X*`) →
[58](notes/58_giveback_landing_phase.md) (spread give-back from the landing phase: F1–F3 fail on 20 fresh pairs; per-cycle give-back is mis-attributed across the phase-0 cut, which undermines notes 51–52's `E_high`; blind `f = 0.72` average, `0.37–1.11`) →
[59](notes/59_giveback_per_flight.md) (give-back booked per flight: notes 51–52's high-flight collapse withdrawn as an artifact, Q1–Q4 pass; pooled `f = 0.75 [0.72, 0.79]` on 23 pairs; cage-law mechanisms for `f` ruled out) →
[60](notes/60_giveback_slow_variable.md) (no hidden run-level state: give-back wanders within runs as much as between seeds, S1–S4 fail; wall packing does not explain it; post hoc, `f` falls with the share of two-cycle flights, `ρ = −0.69` over 14 settings) →
[61](notes/61_f_w2_blind.md) (blind test of `f(w2)` on 12 fresh pairs: B1–B3 fail, the constant 0.75 wins at `×1.34`; `w2(settings)` passes blind; `f` varies `0.45–0.96` between settings) →
[62](notes/62_f_dilation_blind.md) (blind test of `f = exp(−20.44 dil)` on 44 fresh runs: D1–D3 and D5 pass, `f` predicted to about 10% from the bed's dilation; `dil(settings)` imprecise (D4), `e = 0.95` makes the bed land sharp (D6 fails)) →
[63](notes/63_dilation_inertial_number_blind.md) (blind depth test of `dil = 49.1 v²/H³`: fails; in 2D the extra height is depth-free, `Δh ≈ 0.06 v²/g`; 3D steeper; `f(dil)` holds again).
Code and reproduction: [README.md](README.md).
