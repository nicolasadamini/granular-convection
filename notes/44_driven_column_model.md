# 44 — A soft column driven by the plate, calibrated only on drop tests, predicts how far the bed's middle moves

Note 43 found that the wall layer slips by a fixed share of how far the bed's middle moves past the walls.
At Γ = 2, the middle of a deep or soft bed moves 1.3–2.5 times as far as its bottom. This note borrows from
acoustics: a column of material on a shaken support amplifies the motion in its middle when the drive comes
near the column's own frequency. X = H·ω/√kn is that ratio, up to a constant. The extra ingredient, compared
with a plain resonance, is that the plate drives the column only while the column touches it. At Γ = 2 that
is most of the cycle; at Γ = 3, little of it.

Code:
- `sim/chain.c`: a 1D chain of round(H) layers of mass 1, spacing 1 d. Neighbours and the plate push with
  k·overlap + c·approach speed and never pull; gravity acts on every layer.
  - `chain drop` drops the settled chain from a height;
  - `chain shake` drives it with the plate z = A·sin ωt and averages per phase bin.
- `analysis/column_model.py` → `results/column_model.json` (predictions: `results/column_model_predictions.json`, c08d2dd).

## 1. Calibration on drop tests only
The layer stiffness k = α·kn and the dashpot c = ζ·√(2k) were chosen so that the dropped chain matches the 8
2D drop tests of `runs/drop39`, with no shaking involved. The match uses their stopping time t_decel, with
the same definition (the centre of mass falling slower than 5% of the impact speed).
- α = 0.4 matches t_decel within 7% rms over H = 15–60 and kn ×4.
- The chain's rebound cannot be brought down to the beds' (e_eff 0.47–0.50 against 0.31 for any α, ζ
  tried). The pre-registered rule chose α = 0.4, ζ = 0.3.

A bug was found and fixed before the result was read. Python passed numbers to the C program as
"np.float64(…)", which C read as 0, so the first calibration ran with no damping.

## 2. Prediction for 86 shaken runs (pre-registered)
amp = (range of the middle 20–80% layers) / (range of the bottom layer), box frame, cycle-averaged, against
the measured band/bottom ratio of note 43:

| | n | r (log) | rms log error | within ×0.85–1.18 |
|---|---|---|---|---|
| all | 86 | **0.75** | 0.11 | **91%** |
| Γ < 3 | 19 | 0.77 | 0.15 | 63% |
| Γ = 3 | 63 | 0.08 | 0.10 | 98% |

- **P1 passes** (r ≥ 0.6) and **P2 passes** (≥ 70% within ×0.85–1.18).
- **P3 fails, narrowly.** It needed amp ≥ 1.35 for the deep soft Γ = 2–2.25 beds and amp ≤ 1.25 for the
  Γ = 3 beds with X ≤ 0.1. The model gives 1.47–2.00 for the first group, as required, but 1.26–1.32 for the
  second, against measured 1.13–1.22. It runs about 13% high at Γ = 3, as its rebound is too strong.
- At Γ = 3 every bed has amp ≈ 1.15 and the model has nothing to sort (r = 0.08). The test is at Γ < 3,
  where measured amp runs from 1.14 to 2.44, and the model follows it (r = 0.77). Examples:

| run | X | measured | model |
|---|---|---|---|
| stiff Γ = 2, H = 29 | 0.08 | 1.14 | 1.48 |
| Γ = 2, H = 33 | 0.15 | 1.26 | 1.35 |
| Γ = 2, H = 44 | 0.20 | 1.51 | 1.63 |
| Γ = 2, H = 66 | 0.29 | 1.92 | 2.00 |
| Γ = 2, H = 88 | 0.39 | 2.44 | 1.94 |
| Γ = 2, ω = 3, H = 44 | 0.30 | 1.79 | 1.69 |
| Γ = 2, kn = 5e5, H = 66 | 0.19 | 1.56 | 1.57 |
| Γ = 2.25, H = 66 | 0.30 | 1.62 | 1.47 |

So the amplification in the middle of soft deep beds at low Γ is that of a soft column the plate drives
while it is in contact. Its stiffness comes from the drop tests, with α = 0.4: the column carries a wave at
about 0.6·√kn. Nothing in it was fitted on shaken runs.

## 3. Exploratory, not pre-registered: the lag from the settings
Putting the model's middle excursion into note 43's rule gives a lag from the settings alone:
lag = 1.29 · lag_v8 · (model excursion) / gap_ball.
- At Γ < 3 (19 runs): rms log error 0.23 against law v8's 0.46; within ±25% in 63% of runs against 32%.
- At Γ = 3 (63 runs): the same as law v8 (0.15 and 0.14).
- It cannot see the two states of one setting: gx40 X0.20 seed 1 and its repeat e7 both get 0.243, against a
  measured 0.339 and 0.231.
- It misses most on the two shallow soft or stiff Γ = 2 beds (×0.64, ×0.70), where the model's too-strong
  rebound inflates the middle, and on e1 (kn = 5e5, H = 66: ×1.67).

This was looked at after the fact, so it needs its own blind test.

## 4. What this changes
- **The graft from acoustics works for the excursion.** A column with its stiffness from drop tests,
  driven only in contact, reproduces where and how much the middle of the bed outruns its bottom. That
  explains why law v8 fails at Γ = 2 for deep or soft beds, from the contacts and with no fit on shaken runs.
- **Law v8's constants:** this does not derive one of the five. It explains the domain where the lag's
  kinematic factor g(Γ)·A stops being right. The count stays at 2 of 5.
- **Next:** a blind test of the settings-only lag (and then the drift) on new Γ = 2–2.5 runs. Fix the model's
  rebound first; it is the source of the +13% at Γ = 3 and of the shallow-bed misses.
