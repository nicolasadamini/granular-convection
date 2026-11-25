# 27 — The drift split measured on the grains; law v8

Since note 11, the drift has been split into a flight lag and a landing give-back using phase averages
taken at a fixed height in the box (Eulerian: `drift_budget.budget`). Note 26 ended because fits on
those two halves no longer improved the speed. This note measures the two halves on the grains
themselves (Lagrangian).

## 1. The Eulerian split is not the grains' split
The phase averages, integrated over a cycle, should give the tracked wall drift. They do not in
shallow beds:
- the phase-averaged drift is ×0–0.5 of the tracked drift at H ≤ 19;
- it is ×0.7–1.15 in most other runs, and ×1.3–1.5 in the 3D cylinders.

The reason is Lagrangian. A grain carried up and down by the bed's flight (by up to ~2A) passes through
heights where the averaged velocity differs. The mean over grains is then not the mean at fixed
height. This is the same effect as Stokes drift.

**The simulators can now record the grain positions at the 48 phase bins** of every K-th cycle:
`pstrobe_every=K` in `sim/dem` and `sim/dem3d`, written to `.pstrobe`. With K = 0, the default, every output is
byte-identical to before; this was checked on short 2D and 3D runs.

`analysis/lagrangian.py` follows the wall grains through each recorded cycle, picking them as
`lib.wall_drift` does: within 1 d of a wall, 20–80% of the bed height at phase 0. D_L(φ) is their mean
vertical displacement since phase 0, minus that of all grains in the same height band. Its end value is
the tracked drift. The lag and the give-back E are taken from D_L exactly as `drift_budget` does.

Runs (`runs/lagr2d`, `runs/lagr3d`): 26 2D and 12 3D reruns of existing runs with the same
settings, K = 4. Being deterministic, they reproduce the old runs' tracked drift.

**A sampling trap.** In some runs the tracked drift from one cycle to the next alternates strongly. For
example stiff/k_3e6 drifts −0.62 on even cycles and +0.18 on odd ones. At Γ = 4 the bed's own motion
also doubles its period. With K = 4 the recorded cycles all have the same parity, so the grain
budget is biased there. Ten of the 38 runs, where the grain drift is more than 20% from the tracked drift, are left out below.
- Averages over all cycles, which every other analysis uses, are not affected.
- Next time, K must be odd.

## 2. What the grains show
On the 28 runs that pass, the flight lag measured on the grains is close to the Eulerian one, 5–15%
smaller in deep beds. The give-back is smaller than the Eulerian one in shallow beds: 0.65–0.84
against 0.84–0.98. That is where notes 20–26 had trouble.

**The give-back share of a sharp landing depends on one number.** That number is the bed's depth times
the plate's peak speed, Q = H·A·ω (in d·√(gd)). Over 24 sharp landings (X < 0.95 X*, Γ = 2–3.5,
2D and 3D, kn = 5e5–4e6):

E = 1 / (1 + (Q/29)^1.25),   typical gap 0.05.

| Q = H·Aω | 15 | 25 | 35–45 | 50–65 | 85–90 |
|---|---|---|---|---|---|
| E on the grains | 0.69–0.72 | 0.49–0.58 | 0.33–0.51 | 0.20–0.38 | 0.24–0.25 |

- **2D and 3D fall on the same curve.** A separate 3D scale fits at 1.00.
- **Depth alone or amplitude alone is worse.** The typical gap is 0.081 with H, 0.075 with H·A and
  0.052 with H·√A.
- What it means: H·Aω is, up to the density, the momentum per unit floor area that the column brings
  to the landing. The more of it there is, the smaller the share of the lag the wall layer recovers.
  I have no derivation of the constants 29 and 1.25.

**The flight lag on the grains:** lag = 0.89·κ(μw)·g(Γ)·A·(H/30)^0.25, typical gap ×1.12 over 28
runs. There is no 3D term (fitted 0.00) and no Γ term (−0.003). Its depth power is 0.25; the Eulerian lag of note 26
gave 0.4.

## 3. Law v8
drift = −lag · (1 − f·E), with:
- lag and E as above (`analysis/flight_lag.py: lag_v8, giveback_v8, law_v8`);
- f = 1 for a sharp landing;
- f = 0.75 for a spread one (X = H·ω/√kn > X*, X* = 0.12 in 2D and 0.09 in 3D), with a smooth step
  over ±5% of X*.

The spread factor is the one constant fitted on the tracked drift of all runs. 0.5–0.75 give the same
score; with 0 or 1 the spread runs are off by ×1.6–1.7. Everything else comes from the 28 grain
budgets. So the scores below are mostly out of sample: about 110 of the 139 runs took no part in the fit.

Against the tracked wall drift (`analysis/law_v7_check.py` → `results/law_v7_check.json`):

| runs | n | law v6 | law v7 | law v8 |
|---|---|---|---|---|
| all 2D | 93 | ×0.96, rms ×1.37 | ×0.94, ×1.33 | ×1.00, ×1.32 |
| all 3D | 46 | ×0.97, ×1.39 | ×1.02, ×1.30 | ×1.00, ×1.32 |
| drift ≥ 0.15 d/cycle | 80 | ×0.91, ×1.26 | ×0.91, ×1.26 | ×0.97, ×1.16 |
| drift 0.05–0.15 | 35 | ×1.33 | ×1.26 | ×1.31 |
| drift < 0.05 | 24 | ×1.55, ×1.73 | ×1.34, ×1.55 | ×1.33, ×1.66 |
| 2D, kn > 5e5 | 13 | ×0.72, ×1.47 | ×0.73, ×1.47 | ×0.88, ×1.23 |
| blind5 (note 26) | 8 | ×0.90, ×1.52 | ×1.08, ×1.54 | ×0.95, ×1.35 |

- **Where the drift is clear (≥ 0.15 d per cycle), law v8 is the best so far: ×1.16.** It also fixes
  most of the stiff, deep beds (×0.88 instead of ×0.72).
- **Small drifts are still poor (×1.66).** They are lags of 0.05–0.1 d with E ≈ 0.6–0.8, so the speed
  is the small remainder of a near cancellation. A gap of 0.05 on E is then 15–25% of the speed. Their
  tracked drift is also the least precise.
- blind5's score is not blind for law v8: two of its runs are in the grain fit.

## 4. What is next
- A blind test of law v8 (blind6), predicted before the runs.
- Rerun the ten left-out grain budgets with odd K.
- The Γ = 4 runs (period doubling) are outside law v8's range.
