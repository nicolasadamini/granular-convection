# 25 — Second blind test of law v6 in 3D

Note 24 moved the 3D crossover from X* = 0.10 to 0.09 after the first blind test (note 23). That
made the 3D score partly post-hoc. So this is a second blind test of law v6 as it stands after note 24
(`analysis/flight_lag.py: law_v6`, dim = 3, commit 013a3fd):
- lag = κ(μw)·g(Γ)·A;
- sharp landing if X = H·ω/√kn < 0.09: capped give-back G_max = k(Γ)/H, k = max(0.5, 5.9 (Γ − 1.5)) d²;
- spread landing: ℓ = 10 d.

The predictions for seven new 3D runs are in `results/blind4_predictions.json`, committed (61d001d)
before the runs. The success criterion was written there too: **median within ×0.8–1.25 and rms below
×1.5 over the seven runs**, against the tracked wall drift. Five runs are slabs (W = 20, Ly = 5) and two are cylinders (R = 8 and 6). They cover
Γ = 2.4–3.4, ω = 1.4–3.5, μw = 0.45–0.7, H = 12–40 d and X = 0.056–0.135, with kn = 5e5, 300 cycles
and seed 19. This time the depth per grain came from the run each setup copies (c_ref for R = 8, b3_6
for R = 6; note 23's mistake). Analysis: `analysis/blind3.py blind4` → `results/blind4_check.json`.

## 1. Result
| run | geometry | Γ | ω | μw | H est. / measured | X | landing: law / measured | law v6 | measured drift | ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| b4_1 | slab | 2.7 | 2.2 | 0.50 | 18 / 18 | 0.056 | sharp / sharp | −0.083 | −0.089 ± 0.005 | ×0.93 |
| b4_2 | slab | 3.2 | 1.6 | 0.70 | 26 / 26 | 0.059 | sharp / sharp | −0.612 | −0.524 ± 0.007 | ×1.17 |
| b4_3 | cylinder R = 8 | 3.0 | 2.5 | 0.50 | 20 / 20 | 0.071 | sharp / sharp | −0.072 | −0.109 ± 0.002 | ×0.66 |
| b4_4 | slab | 2.4 | 3.5 | 0.60 | 12 / 12 | 0.059 | sharp / sharp | −0.0097 | −0.0085 ± 0.0014 | ×1.14 |
| b4_5 | slab | 3.4 | 2.8 | 0.50 | 34 / 35 | 0.135 | spread / spread | −0.223 | −0.231 ± 0.010 | ×0.97 |
| b4_6 | cylinder R = 6 | 2.6 | 2.0 | 0.60 | 22 / 22 | 0.062 | sharp / between | −0.151 | −0.129 ± 0.002 | ×1.18 |
| b4_7 | slab | 2.9 | 1.4 | 0.45 | 40 / 40 | 0.079 | sharp / sharp | −0.563 | −0.596 ± 0.010 | ×0.94 |

**Law v6 as committed: median ×0.97, rms ×1.21. The test passes.**
- All the depth estimates were right to within 1 d, so the committed predictions and the law at the
  measured depth agree.
- Six of seven runs are within ×0.93–1.18. The speeds span a factor of 70 (−0.0085 to −0.60 d per cycle).
- **The landing type is right in all six clear runs.** b4_6 measured "between": its floor load starts
  at bin 37 with a peak of 6.4. That is one bin short of the "sharp" threshold, and it gives back half its lag (E = 0.49), as a sharp
  landing would.
- **The one miss, b4_3 (×0.66), is the error note 24 flagged in advance.** It sits at X = 0.071, inside
  the band X = 0.065–0.085 where a sharp landing gives back less than the cap. It gives back E = 0.52,
  but the cap rule says nearly all of it. b4_7 (X = 0.079) is also in that band but is deep (H = 40):
  there the cap is a small share of the lag, so the fade barely shows (×0.94).

## 2. The two halves
- **Lag: measured / law v4, median ×0.94, rms ×1.19.** The two low ones are b4_4 at Γ = 2.4 (×0.68, the
  low-Γ shortfall of notes 21 and 23) and b4_2 at μw = 0.7 (×0.84).
- **Landing: the rule applied to the measured lag gives median ×0.85, rms ×1.35.** That is, given the
  true lag, the cap gives back a bit too much. The law's total comes out closer (×0.97) because its lag is a bit too large. The two errors partly cancel.
  The extreme case is b4_4, a shallow bed (H = 12) at Γ = 2.4. It gives back 93% of a tiny lag, so
  its drift hangs on the small difference, and the measured-lag version is ×0.53.

So the score is good but not all of it is earned: about half the error of each half cancels. The
errors left are the ones notes 21–24 already list.

## 3. What this changes
- **Law v6 now passes a blind test in 3D**, with the constants fixed before the runs. That includes the
  3D crossover X* = 0.09 and the 2D cap constants.
- **Both 3D blind tests together, at the measured depths, with X* = 0.09:** median ×0.93, rms ×1.30
  over 14 runs. That number is partly post-hoc for note 23's runs. With X* = 0.09, note 23's b3_1
  (X = 0.093, measured sharp) is now called spread and comes out ×1.55. Its b3_5 (X = 0.094, measured
  "between") is now right (×0.80). So the 3D line is not sharper than X ≈ 0.09–0.095: runs within a few
  percent of it can go either way.
- The known errors showed up where they were expected and nowhere else: the give-back fades near the
  crossover, and the lag falls short at low Γ.
- Still not blind-tested: the √kn factor in the speed (all blind runs are at kn = 5e5) and law v6's
  speed in 2D. Note 22 pre-registered only 2D landing types, and note 21 tested law v5.
