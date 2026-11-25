# 28 — Law v8 blind, in 2D and 3D: it passes

Law v8 (note 27) was built from 28 grain budgets and one constant. This note tests it blind on nine new
runs, five in 2D and four in 3D:
- 2D: W = 20, kn = 5e5–3e6, 500 cycles;
- 3D: three slabs (W = 20, Ly = 5) and one cylinder (R = 8), kn = 5e5, 300 cycles;
- Γ = 2.4–3.3, ω = 1.3–3.2, μw = 0.4–0.7, H = 15–58 d;
- seed 29, every run with `pstrobe_every=3` so that the two halves can be checked on the grains.

The predictions, the depth estimates and the success criterion were committed (2cbe070) before the runs,
in `results/blind6_predictions.json`. The criterion: **median within ×0.8–1.25 and rms below ×1.3 over the
nine runs**, law v8 as committed (`analysis/flight_lag.py: law_v8`, spread = 0.75). This is stricter than
the ×1.5 of notes 25–26. Analysis: `analysis/blind6.py` → `results/blind6_check.json`.

## 1. Result
| run | setup | kn | Γ | ω | μw | H est. / meas. | X | landing: law / meas. | law v8 | measured drift | ratio | law v6 ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| b6_1 | 2D | 5e5 | 2.6 | 1.8 | 0.50 | 24 / 24 | 0.062 | sharp / sharp | −0.184 | −0.140 ± 0.021 | ×1.32 | ×1.32 |
| b6_2 | 2D | 1e6 | 3.2 | 2.0 | 0.45 | 44 / 44 | 0.087 | sharp / sharp | −0.338 | −0.353 ± 0.009 | ×0.96 | ×0.74 |
| b6_3 | 2D | 3e6 | 2.8 | 2.5 | 0.60 | 58 / 58 | 0.084 | sharp / sharp | −0.210 | −0.288 ± 0.005 | ×0.73 | ×0.55 |
| b6_4 | 2D | 5e5 | 3.0 | 1.3 | 0.70 | 19 / 20 | 0.036 | sharp / sharp | −0.647 | −0.701 ± 0.013 | ×0.92 | ×1.22 |
| b6_5 | 2D | 5e5 | 2.4 | 3.2 | 0.50 | 44 / 43 | 0.198 | spread / spread | −0.065 | −0.104 ± 0.004 | ×0.62 | ×0.83 |
| b6_6 | 3D slab | 5e5 | 2.7 | 1.7 | 0.55 | 23 / 23 | 0.055 | sharp / sharp | −0.243 | −0.262 ± 0.005 | ×0.93 | ×1.00 |
| b6_7 | 3D slab | 5e5 | 3.3 | 2.3 | 0.50 | 35 / 36 | 0.114 | spread / spread | −0.278 | −0.307 ± 0.006 | ×0.91 | ×1.04 |
| b6_8 | cylinder R = 8 | 5e5 | 2.5 | 1.6 | 0.60 | 27 / 27 | 0.060 | sharp / sharp | −0.269 | −0.278 ± 0.001 | ×0.97 | ×1.12 |
| b6_9 | 3D slab | 5e5 | 3.0 | 2.2 | 0.40 | 15 / 15 | 0.047 | sharp / sharp | −0.089 | −0.077 ± 0.002 | ×1.16 | ×0.86 |

**Law v8 as committed: median ×0.93, rms ×1.25 over the nine runs. The test passes.**
- At the measured depths it is the same (×0.94, ×1.25): every depth estimate was right to within 1 d.
- **3D: ×0.95, rms ×1.10** over four runs. Slabs and the cylinder are all within ×0.91–1.16.
- **2D: ×0.92, rms ×1.33** over five runs. Three are within ×0.92–0.96 and two miss, below.
- The landing type is right in all nine runs, at three stiffnesses.
- Law v6 on the same runs: median ×1.00, rms ×1.31. Law v8 is better on the stiff and deep 2D beds
  (b6_2 ×0.96 instead of ×0.74, b6_3 ×0.73 instead of ×0.55) and slightly worse on b6_5 and b6_9.

## 2. The two halves, measured on the grains
Each run carries grain positions at 48 phases of every third cycle. The grain budget of each run (note 27)
gives the lag and the give-back share E separately.

| run | Q = H·Aω | lag: grains / law | E: grains / law |
|---|---|---|---|
| b6_1 | 35 | −0.396 / −0.330 | 0.68 / 0.44 |
| b6_2 | 70 | −0.451 / −0.450 | 0.24 / 0.25 |
| b6_3 | 65 | −0.355 / −0.285 | 0.20 / 0.27 |
| b6_4 | 46 | −1.038 / −1.030 | 0.32 / 0.36 |
| b6_6 | 36 | −0.434 / −0.426 | 0.41 / 0.43 |
| b6_7 | 52 | −0.302 / −0.373 | 0.00 / 0.25 (spread) |
| b6_8 | 42 | −0.395 / −0.442 | 0.29 / 0.38 |
| b6_9 | 20 | −0.269 / −0.226 | 0.71 / 0.61 |

- **The lag holds blind: ×1.01, rms ×1.16** over eight runs (b6_5 is left out, see §3).
- **The give-back law holds in six of the seven sharp landings**, within 0.01–0.10 of E. The exception is b6_1
  (0.68 against 0.44). Its tracked drift is also the least precise of the nine (±15%).
- **The two misses have different causes.**
  - b6_3 (×0.73) is a stiff, deep 2D bed (kn = 3e6, H = 58). Its lag is 25% above the law, and it gives back
    a bit less. This is the error left from note 26 (stiff, deep beds lag more), now ×0.73 instead of v6's ×0.55.
  - b6_5 (×0.62) is a spread landing at small amplitude (A = 0.23 d, ω = 3.2), where law v8 has only its
    one fitted constant. Note 26 had already flagged small-amplitude spread landings as the least known case.
    This run also turned out to have a bed motion with period 3 (next section).

## 3. A bed that repeats every three cycles
The per-cycle tracked drift of b6_5 does not settle. It repeats with period 3: the first recorded cycles give
−0.31, +0.18, −0.09, −0.39, +0.16, −0.08, −0.42, +0.20, −0.06 d. Averaged by cycle number mod 3 over the
whole run it gives −0.018, −0.130 and −0.155. That contrast is smaller than within one stretch, so the
pattern probably shifts phase now and then. Mod 2 shows nothing (−0.103 and −0.099). With `pstrobe_every=3` every recorded cycle had the same position in that pattern.
So its grain budget (drift −0.018 against −0.104 tracked) is biased, and it is left out of §2. The tracked
drift itself averages all cycles and is not affected.

None of the other eight runs shows such a pattern beyond ±0.03 d.

Note 27 found period-2 patterns and asked for odd K. That is not enough: **K must share no factor with
the bed's period. K = 5 or 7 avoids periods 2 and 3; K = 1 avoids all of them.**

## 4. What this changes
- **Law v8 passes a blind test, in 2D and 3D together, under a stricter criterion than the earlier
  tests.** With the constants fixed before the runs, it predicts the wall drift from Γ, ω, μw, H, kn and
  the dimension to median ×0.93 and rms ×1.25. That covers speeds from 0.08 to 0.70 d per cycle and
  stiffnesses from kn = 5e5 to 3e6.
- Its 2D speed now holds blind (law v6 failed in 2D, note 26).
- Its two halves hold blind on the grains as well: the lag (×1.16) and the give-back share of sharp
  landings. So the score does not come from two errors cancelling, as it partly did for law v6 (note 25).
- What is left:
  - spread landings at small amplitude (b6_5, and note 26's b5_4);
  - stiff, deep 2D beds, where the lag is still about 25% short;
  - beds whose motion repeats every 2 or 3 cycles, which law v8 does not describe;
  - drifts below 0.05 d per cycle, where the speed is a small remainder (note 27).
