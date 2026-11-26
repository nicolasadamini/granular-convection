# 41 — Cycle by cycle: half of the "lost give-back" is hidden lag; at Γ = 2 deep soft beds lag twice what law v8 says

Note 40 found that law v8's sharp/spread switch is not the same at every Γ. Before fitting a new threshold, this
note asks a prior question: when a bed gives back less than the local law, is that true of each landing, or
only of the cycle-averaged budget? The answer led to a larger problem with law v8 at low Γ.

Code:
- `analysis/cycle_giveback.py` → `results/cycle_giveback.json` (predictions: `results/cycle_giveback_predictions.json`, d73b27a);
- `analysis/flight_gap.py` → `results/flight_gap.json` (predictions: `results/flight_gap_predictions.json`, dbd2926).

Data: `runs/gx40` (Γ = 2, 2.5, 3) and the Γ = 3 sets that record consecutive cycles (quick, q36, b37, lt37,
bi37, v36): 95 runs.

## 1. Give-back per cycle (pre-registered test)
Per cycle, the wall grains' D_L is cut at phase 0. lag_c is its largest drop within the cycle, and
E_c = (drift_c − lag_c)/(−lag_c).
- **Neither hypothesis passes.**
  - H_cycles needed a wide spread of E_c in at least half of the 19 runs that give back less than half the
    local law. 9 of 19 have it, with 1.5 × the reference spread (0.37) as the bar.
  - H_every_landing needed E_c not to follow the flight height. It does: |r| ≥ 0.4 in 18 of 19.
- **The link with the flight height is not specific.** 33 of the 57 reference runs (E/E_loc ≥ 0.8) show it
  too. A high flight gives back less in its own cycle and more in the next one (r ≈ −0.6 and +0.4). Its
  landing ends after phase 0 (note 38), so part of its give-back falls in the next cycle's window.

## 2. Averaging over unlike cycles hides lag
The give-back of a run (notes 27 and 34) comes from the cycle-averaged D_L. In a bed whose cycles differ,
the drops of different cycles happen at different phases. Averaging them gives a smaller drop. That
shrinks the lag, and with it the give-back, while the drift stays the same.

Comparing the run's lag with the mean of the per-cycle lags (lag_c) and with E_agg = 1 − Σ drift_c / Σ lag_c:

| runs | n | lag_c / run lag (median) | E_run / E_loc (median) | E_agg / E_loc (median) |
|---|---|---|---|---|
| reference (E/E_loc ≥ 0.8) | 57 | 1.08 | 1.20 | 1.29 |
| low give-back (E/E_loc < 0.5) | 19 | 1.23 | **0.11** | **0.69** |

- **Measured per cycle, beds that "give nothing back" give back about half as much as regular beds**
  (0.69 against 1.29 of the local law), not a tenth. In about half of them E_agg is within 25% of E_loc:
  - gx40 Γ = 2.5 at X = 0.20, and kn = 5e5 at X = 0.15;
  - gx40 Γ = 2 at X = 0.30 and 0.40;
  - 2D μw = 0.3, H = 45, seed 1.
- **Some beds still give back much less than the local law:**
  - 3D μw = 0.25, H = 24: 0.15–0.17 against 0.43;
  - 3D μw = 1, H = 36: 0.12–0.13 against 0.35;
  - 2D μw = 1, H = 58: 0.17–0.19 against 0.25;
  - gx40 Γ = 3 at X = 0.15: 0.19 against 0.36.
- The per-cycle lag is biased up a little, because it takes the largest drop of a noisy curve. In regular
  beds that bias is +8% on the lag and +0.03 on E.

So part of what law v8 treats as a landing that gives back less (the spread factor, the X threshold, the
0-give-back runs of note 37) is a lag that each cycle builds and the run average hides.

## 3. At Γ = 2, deep soft beds lag twice what law v8 says
Comparing each run's lag with law v8's lag:

| run | Γ | kn | H | X | lag | law v8 lag | ratio | drift | law v8 drift |
|---|---|---|---|---|---|---|---|---|---|
| lagr2d sweep_s_G2 | 2 | 5e5 | 29 | 0.08 | 0.130 | 0.137 | ×0.95 | −0.071 | −0.068 |
| gx40 | 2 | 2e5 | 33 | 0.15 | 0.203 | 0.141 | ×1.44 | −0.148 | −0.141 |
| gx40 | 2 | 2e5 | 44 | 0.20 | 0.339 | 0.152 | ×2.23 | −0.271 | −0.152 |
| gx40 | 2 | 2e5 | 66 | 0.29 | 0.340 | 0.168 | ×2.02 | −0.324 | −0.168 |
| gx40 | 2 | 2e5 | 88 | 0.39 | 0.368 | 0.181 | ×2.04 | −0.344 | −0.181 |
| gx40 | 2.5 | 2e5 | 22–66 | 0.10–0.30 | 0.30–0.46 | 0.24–0.31 | ×1.14–1.47 | | |
| gx40 | 3 | 2e5 | 23–34 | 0.10–0.15 | 0.39–0.47 | 0.36–0.40 | ×1.07–1.17 | | |

**Law v8 underpredicts the drift of deep or soft beds at Γ = 2 by up to a factor of 2.** None of the blind
tests covered this corner (Γ = 2, X ≥ 0.15).

**It is not a higher flight (pre-registered test fails).**
- The idea: the lag follows the bed's actual flight gap, not the inelastic ball's that law v8 uses.
- Over 77 runs (μ ≥ 0.3), log(lag/lag_v8) and log(gap/gap_ball) correlate at r = 0.15 (the test needed
  0.7).
- The measured gap (the bed's bottom) is 0.64–1.01 times the ball's everywhere. The Γ = 2 beds that lag
  twice as much do not fly higher.

**Part of it builds up before the bed leaves the plate** (most of it in flight, note 42). D_L is the wall grains' sinking relative to the bulk
(×100 d), at phases 0°, 45°, 90°, 135°, 180°, 225° and 270°. The gap is in brackets (×100 d).

| run | 0° | 45° | 90° | 135° | 180° | 225° | 270° |
|---|---|---|---|---|---|---|---|
| stiff, H = 29 (×0.95) | 0 (0) | +1 (2) | −2 (24) | −7 (52) | −11 (21) | −7 (1) | −7 (0) |
| soft, H = 44 (×2.2) | 0 (0) | −5 (3) | −14 (29) | −25 (61) | −33 (34) | −31 (0) | −28 (0) |
| soft, H = 88 (×2.0) | 0 (0) | −2 (2) | −13 (19) | −25 (41) | −34 (22) | −36 (1) | −35 (0) |

- In the stiff bed the wall layer starts sinking only once the gap has opened.
- In the soft deep beds it sinks from about 20° on, while the bottom is still within 0.1 d of the plate.
  By 90°, 14–25% of the lag is already there. (Correction, note 42: I first wrote "a third". Most of the
  extra lag builds during the flight, at about twice the stiff bed's rate.)
- It gives back little at landing.

The bed's height (top minus bottom) does not show a clear extra expansion over those phases, so the
mechanism is open.

## 4. What this changes
- **For the law (the blind-prediction goal):** law v8 has a failure zone it was never tested in. At Γ = 2 with
  deep or soft beds (X ≳ 0.15) it gives about half the drift; at Γ = 2.5 about 0.7–0.9. Inside the tested
  ground (mostly Γ = 2.5–3.5, X ≤ 0.12) nothing changes.
- **For the theory:** the landing constants (X*, the spread factor) mix two things. One is a lag that
  averaging over unlike cycles hides. The other is a lag that builds while the bed is still on the plate at
  low Γ. Neither is a give-back property of the landing. A smaller part is a real loss of give-back: the
  deep high-friction beds and the 3D low-wall-friction beds.
- **Next, most likely to pay off:** find what makes the wall layer of a soft deep bed sink before takeoff at
  Γ = 2. Compare the stiff and soft runs at Γ = 2 bin by bin: the wall force, the stress in the bed, and how
  the bulk moves just above the floor. All of it is already recorded.
- The count of law v8's numbers derived from the contacts does not change.
