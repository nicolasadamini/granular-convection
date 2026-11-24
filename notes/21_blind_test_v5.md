# 21 — Blind test of law v5

Law v5 (`analysis/flight_lag.py: law_v5`) uses only Γ, ω, μw and H (2D):
- **Lag:** law v4's lag, κ(μw)·g(Γ)·A (note 18).
- **Sharp landing** (H < H* = 40 d, note 19): the capped give-back G_max·(1 − exp(−|lag|/G_max)),
  with G_max = k(Γ)/H and k = max(0.5, 5.9 (Γ − 1.5)) d² (note 20). That line runs through the
  3.0, 5.2 and 8.9 d² measured at Γ = 2, 2.5 and 3.
- **Spread landing** (H ≥ 40 d): the ℓ = 10 d rule (notes 15 and 19).

The predictions for six new runs are in `results/blind2_predictions.json`, committed (ea29862)
before the runs. The six runs cover Γ = 2.2–3.2, ω = 1.3–3.5, A = 0.21–1.89 d and H = 12–54 d (2D,
W = 20, μw = 0.5, 500 cycles, a new seed). Analysis: `analysis/blind2.py` → `results/blind2_check.json`.

## 1. Result

| run | Γ | ω | A [d] | H | predicted | measured | ratio | law v4p ratio |
|---|---|---|---|---|---|---|---|---|
| v_1 | 2.2 | 1.5 | 0.98 | 24 | −0.216 | −0.117 ± 0.014 | ×1.84 | ×1.24 |
| v_2 | 2.8 | 2.5 | 0.45 | 15 | −0.047 | −0.042 ± 0.002 | ×1.14 | ×1.55 |
| v_3 | 3.2 | 1.3 | 1.89 | 35 | −0.889 | −0.835 ± 0.018 | ×1.06 | ×0.73 |
| v_4 | 2.6 | 3.5 | 0.21 | 19 | −0.014 | −0.015 ± 0.003 | ×0.93 | ×2.23 |
| v_5 | 3.0 | 1.6 | 1.17 | 54 | −0.611 | −0.696 ± 0.013 | ×0.88 | ×0.88 |
| v_6 | 2.4 | 2.0 | 0.60 | 12 | −0.064 | −0.024 ± 0.004 | ×2.68 | ×2.49 |

Predicted against measured: **median ×1.10, rms ×1.62** (law v4p: median ×1.38, rms ×1.74). Four of
the six runs are within 14%. Two of them are the cases the earlier laws could not do:
- **v_3** (A = 1.9 d, the largest amplitude so far): ×1.06. Law v4p gave ×0.73.
- **v_4** (small amplitude, the landing gives back 88%): ×0.93. Law v4p gave ×2.23.

## 2. Where the two misses come from
The drift is lag minus give-back, so each part can be checked against the measured lag:

| run | lag measured / law v4 | give-back rule with the measured lag |
|---|---|---|
| v_1 | ×0.76 | ×1.09 |
| v_2 | ×0.83 | ×1.46 (0.034 against 0.023 d per cycle) |
| v_3 | ×1.03 | ×1.01 |
| v_4 | ×0.98 | ×1.13 |
| v_5 | ×1.27 | ×1.02 |
| v_6 | ×0.69 | ×3.15 (0.032 against 0.010 d per cycle) |

- **The give-back part holds blind.** With the measured lag it is within 13% on four runs. Its two
  larger ratios are beds that give back 88–94% of their lag, where the drift is the small difference
  of two nearly equal numbers. There the error is 0.011 and 0.022 d per cycle.
- **The lag part is now the larger error.** Law v4's lag is too large at Γ = 2.2–2.8 (×0.69–0.83).
  There κ is 0.17–0.21 instead of 0.25. It is too small in the deep bed v_5 (×1.27). The depth series
  showed the same: at ω = 2 the lag is −0.50 to −0.54 for H ≥ 29, against −0.44 from law v4.
  - v_1 misses mostly through the lag: with the measured lag the drift would be ×1.09.
  - v_6 misses through both parts: a shallow bed at Γ = 2.4 has a small lag and gives nearly all of
    it back.

## 3. What this changes
- **The landing half works blind** (note 20's capped give-back, note 19's spread landings), from
  A = 0.2 to 1.9 d and H = 12 to 54 d. That was the part that failed the first blind test (note 18 §5).
- **The remaining error is in the flight lag at Γ < 3 and in deep beds.** κ = 0.25 is a median over
  κ = 0.16–0.36. Its spread is now the largest error in the predicted speed. A κ that depends on Γ
  and on depth would be the next step.
- Law v5 beats law v4p blind (rms ×1.62 against ×1.74, median ×1.10 against ×1.38). Its errors no
  longer grow with amplitude.

## 4. After the test: where κ varies
These checks use the data already shown, so none of them is blind. κ = lag / (g(Γ)·A) at μw = 0.5,
2D, W ≥ 10:

- **Depth.** κ rises with depth up to H ≈ 20 d and is flat above it.
  - Γ = 3, ω = 2: κ = 0.16 at H = 10, 0.16–0.22 at H = 15, 0.26 at H = 20, and 0.27–0.30 from
    H = 29 to 78.
  - ω = 3: κ = 0.11 at H = 10, then 0.27–0.28 from H = 19.
  - In shallow beds the lag is lower at every height, not only near the top. The bed's own excursion
    relative to the box, integrated from the bed-centre velocity, is the same at every depth
    (3.6–3.9 A from H = 10 to 78; a one-off check, not in a committed script). So a shallow wall layer follows a smaller
    share of the same slide.
- **Large amplitude.** At H = 30, κ = 0.29 at A = 0.75 d, 0.25 at 1.5 d, 0.22 at 2.1 d and 0.20 at
  3.0 d. At gaps of several grains the wall layer follows a smaller share.
- **Small amplitude.** κ = 0.17–0.23 at A ≤ 0.19 d (ω ≥ 4), as note 18 found.

A depth factor alone, κ = 1.16·κ(μw)·min(1, H/20 d), brings the measured lags from rms ×1.24 to
×1.16 (63 runs at A ≥ 0.3 d). On beds with H ≤ 20 it goes from ×1.38 to ×1.17. Adding 1/(1 + gap/16 d)
for large amplitude gives ×1.13. On the two blind sets the lag barely changes: ×1.25 → ×1.21 and
×1.31 → ×1.29. So the lag is already within ~×1.2–1.3, and these refinements are small.

The drift errors left in law v5 come from beds where the landing gives back ~90% of the lag. There
a 20% error in the lag becomes a factor of 2–3 in the drift. Getting those beds right needs the lag to
better than ~10%, not a new mechanism.
