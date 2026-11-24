# 26 — Law v6 blind in 2D: it fails narrowly; what the misses show

Until now law v6's speed had been blind-tested only in 3D (notes 23 and 25). In 2D, only its landing
types had been called before the runs (note 22). Its √kn factor had never been tested blind on the
speed. This test does both.
- Eight new 2D runs: W = 20, Γ = 2.2–3.5, ω = 1.6–4, μw = 0.4–0.7, H = 19–62 d.
- Stiffness kn = 5e5, 1e6, 2e6 and 4e6.
- 500 cycles, seed 23.

The predictions and the success criterion were committed (07b07e2) before the runs, in
`results/blind5_predictions.json`. The criterion: median within ×0.8–1.25 and rms below ×1.5. Analysis:
`analysis/blind3.py blind5` → `results/blind5_check.json`.

## 1. Result: the landing type holds, the speed misses
| run | kn | Γ | ω | μw | H | X | landing: law / measured | law v6 | measured | ratio | lag measured / law v4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| b5_1 | 1e6 | 2.6 | 2.5 | 0.5 | 34 | 0.085 | sharp / sharp | −0.078 | −0.109 | ×0.72 | 1.29 |
| b5_2 | 2e6 | 3.3 | 3.0 | 0.6 | 39 | 0.082 | sharp / sharp | −0.096 | −0.177 | ×0.55 | 1.20 |
| b5_3 | 5e5 | 2.8 | 1.6 | 0.4 | 29 | 0.066 | sharp / sharp | −0.271 | −0.171 | ×1.58 | 1.06 |
| b5_4 | 1e6 | 3.0 | 4.0 | 0.5 | 38 | 0.155 | spread / spread | −0.090 | −0.056 | ×1.60 | 0.87 |
| b5_5 | 2e6 | 2.4 | 2.0 | 0.7 | 53 | 0.075 | sharp / sharp | −0.227 | −0.286 | ×0.80 | 1.34 |
| b5_6 | 5e5 | 3.5 | 2.5 | 0.5 | 49 | 0.171 | spread / spread | −0.327 | −0.318 | ×1.03 | 1.00 |
| b5_7 | 1e6 | 2.2 | 3.0 | 0.6 | 19 | 0.058 | sharp / sharp | −0.022 | −0.013 | ×1.65 | 0.89 |
| b5_8 | 4e6 | 3.0 | 2.2 | 0.5 | 62 | 0.069 | sharp / sharp | −0.231 | −0.351 | ×0.66 | 1.52 |

**Law v6: median ×0.90, rms ×1.52. The test fails** on the rms, just past ×1.5.
- **The landing type is right in all eight runs**, at four stiffnesses. The wave rule
  X = H·ω/√kn, and so its √kn factor, holds blind for the landing type.
- **The speed is off in both directions.** It is too slow in the stiff, deep beds (b5_1, b5_2, b5_5,
  b5_8: ×0.55–0.80). It is too fast in three others:
  - b5_4 (×1.60), a spread landing at small amplitude, the known error of note 22;
  - b5_3 (×1.58), at large amplitude A = 1.1 d and μw = 0.4, which gives back more than the cap;
  - b5_7 (×1.65), a small drift (−0.013) at Γ = 2.2.
- The halves: lag measured / law v4 is median ×1.12 and rms ×1.25. The landing rule applied to the
  measured lag gives median ×1.17 and rms ×1.32.

## 2. The lag grows with depth, in 2D and 3D alike
Measured lag / law v4's lag, over every run with 2 ≤ Γ ≤ 4, μw ≥ 0.3 and kn ≥ 5e5: 98 2D runs (W ≥ 12)
and 39 3D runs. Neither the stiffness, the amplitude nor μw adds anything once depth and Γ are in.
One fit serves both dimensions; a separate 3D offset comes out at −0.035, i.e. nothing:

lag / law v4 lag ≈ (H/30)^0.4 · exp(−0.24 (Γ − 3)).

| H (d) | 0–15 | 15–22 | 22–30 | 30–40 | 40–55 | 55–90 |
|---|---|---|---|---|---|---|
| lag / law v4 (Γ-corrected median) | 0.68 | 0.88 | 1.02 | 1.07 | 1.14 | 1.23 |

The factor is 1 where κ was fitted (Γ = 3, H ≈ 30). It takes the lag from rms ×1.31 to ×1.23 in 2D,
from ×1.32 to ×1.22 in 3D, and on the blind runs from ×1.25 to ×1.14.
- **This explains two earlier "low Γ" shortfalls.** b3_4 (note 23) and b4_4 (note 25) were shallow
  (H = 12–15). It was their depth, not their Γ, that made them lag less.
- **It also explains "κ is higher in stiff, deep beds"** (note 22, error 2). Those beds are deep; the
  stiffness plays no part.
- I have no derivation of the 0.4 power. A deep bed lags more, as if more of its wall layer is carried
  with the wall during flight.

## 3. The give-back: what the measured lag shows
Each run's cap G_max can be solved from its measured lag and drift, using the cap form
drift = lag − G_max·(1 − exp(−lag/G_max)). The "k" below is that G_max times H.
- **Above Γ = 3 the cap falls.** Note 20 measured k = 3.0, 5.2 and 8.9 d² at Γ = 2, 2.5 and 3, and law
  v5/v6 extended that line to Γ = 4. The runs above Γ = 3 give k ≈ 5 at Γ = 3.3–3.5 and ≈ 3.5 at Γ = 4,
  where the line gives 11–15. The fitted shape is a tent around Γ = 3: k = 10 − 6|Γ − 3|.
- **The cap depends little on depth.** The best fit gives G_max ∝ H^−0.1, not H^−1. For G_max·H, that
  means about 3–6 d² at H ≈ 10–15, about 9 at H ≈ 30 and 10–13 at H ≈ 45–60.
  - Shallow beds give back almost all of a small lag, so they pin G_max down poorly.
  - Deep stiff beds give back about 0.20–0.25 d. The Γ = 3 tent value is 0.33 d.
- **Spread landings follow the same capped form, with a cap about ten times smaller.** At small
  amplitude (ω ≥ 3, lag 0.02–0.2 d) they give back 40–75%. At ω ≤ 2.5 (lag ≈ 0.4 d) they give back 5–20%.
  The ℓ = 10 d rule gives about 25% in both cases.

## 4. Law v7, and why it is not enough
Law v7 (`analysis/flight_lag.py: law_v7`) puts these together:
- **lag** = depth_factor(Γ, H) · κ(μw) · g(Γ) · A;
- **give-back** = G·(1 − exp(−lag/G)) for every landing, with G = (10 − 6|Γ − 3|)/30 d for a sharp
  landing;
- G falls to a tenth of that across the crossover, smoothly over ±5% of X*.

Against the tracked wall drift (`analysis/law_v7_check.py` → `results/law_v7_check.json`; in-sample,
because the fits used these runs, blind5 included):

| runs | n | law v6 | law v7 |
|---|---|---|---|
| 2D | 95 | median ×0.98, rms ×1.38 | ×0.94, ×1.33 |
| 3D | 46 | ×0.97, ×1.39 | ×1.02, ×1.30 |
| 2D, kn > 5e5 | 13 | ×0.72, ×1.47 | ×0.73, ×1.47 |
| blind5 | 8 | ×0.90, ×1.52 | ×1.08, ×1.54 |
| blind3 + blind4 | 13 | ×0.93, ×1.28 | ×1.02, ×1.23 |

Each half is better than in law v6, but the speed is only a little better. **The speed is the lag minus
the give-back, two numbers of the same size, so a 10–15% error on each becomes ×1.3 on the speed.**
Law v6 did as well as it did partly because its two errors cancelled. It overestimated the lag of
shallow beds, and its cap gave back too much there. The stiff, deep beds are still ×0.73: their lag is now right, but they give back
less than the cap.

## 5. Where this leaves the law
- What holds blind: the landing type (2D and 3D, four stiffnesses) and the 3D speed (note 25).
- What does not: the 2D speed at the ×1.5 level, and so far no simple form of the give-back
  brings the whole drift below about ×1.3. The best laws now sit at rms ×1.3–1.4 in-sample.
- More forms fitted to end-of-run totals will not settle this: the totals cannot separate the two halves
  well enough. The next step is to measure the give-back itself. That means the wall layer's slip,
  resolved in phase, through the landing, against Γ, depth and stiffness. Then a model of it can be
  built from what happens in the landing, not from its result.
