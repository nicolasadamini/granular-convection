# 31 — The two real 2D outliers are not a depth-to-width effect

Note 30 left two 2D settings that give back about 0.2 more of their lag than law v8 says, with every seed:
- b6_1: Γ = 2.6, ω = 1.8, H = 24;
- depth_w3_g_N400: Γ = 3, ω = 3, H = 19.

Both had H ≈ W (W = 20). This note changes only the box width at the same depth, two seeds each, `pstrobe_every=5`:
- b6_1: W = 12, 30, 40 and 60, with N = 25 W;
- depth_w3_g: W = 40 and 60, with N = 20 W.

Runs are in `runs/width2d`. The analysis is `analysis/lagrangian.py width2d` against `lag_v8` and `giveback_v8`.

## 1. Result
| setting | W | H/W | drift (two seeds) | law v8 / drift | lag: grains / law | E gap to law |
|---|---|---|---|---|---|---|
| b6_1 | 12 | 2.0 | −0.130, −0.061 | ×1.42, ×3.01 | ×0.87, ×0.71 | +0.07, +0.27 |
| b6_1 | 20 | 1.2 | −0.140, −0.146, −0.115 | ×1.31, ×1.26, ×1.59 | ×1.20–1.23 | +0.20–0.23 |
| b6_1 | 30 | 0.8 | −0.151, −0.182 | ×1.21, ×1.00 | ×1.31, ×1.26 | +0.23, +0.16 |
| b6_1 | 40 | 0.6 | −0.161, −0.205 | ×1.13, ×0.88 | ×1.34, ×1.27 | +0.15, +0.09 |
| b6_1 | 60 | 0.4 | −0.203, −0.191 | ×0.89, ×0.95 | ×1.33, ×1.35 | +0.11, +0.12 |
| depth_w3_g | 20 | 1.0 | −0.024, −0.032, −0.039 | ×1.5–2.4 | ×1.11–1.23 | +0.17–0.28 |
| depth_w3_g | 40 | 0.5 | −0.036, −0.028 | ×1.57, ×2.01 | ×1.09 | +0.16, +0.21 |
| depth_w3_g | 60 | 0.3 | −0.028, −0.036 | ×2.05, ×1.57 | ×0.89, ×1.25 | +0.24, +0.14 |

- **The extra give-back does not go away in wide boxes.** At depth_w3_g it stays near +0.2 from W = 20
  to 60. At b6_1 it falls from about +0.2 to +0.1 by W = 40–60.
- **At the b6_1 setting, a wider box lags more** (×1.2 at W = 20, ×1.35 at W = 60) and gives back a
  bit less. The two changes add up, so the drift grows with W, from −0.13 to −0.20. Law v8 has no width
  term and comes within ×0.88–0.95 at W = 40–60. So at this setting the law fits the wide boxes and
  overestimates the drift at W = 20.
- **A narrow box (W = 12, H/W = 2) is erratic.** Its two seeds drift −0.130 and −0.061.
- depth_w3_g's drift is small (−0.03 d per cycle), the remainder of a near cancellation. A give-back gap
  of 0.2 there makes a factor of 1.5–2 on the speed (note 27).

## 2. No other single number collapses the give-back
On all 66 sharp-landing grain budgets (the 40 of note 29, plus `runs/seeds2d` and `runs/width2d`), I fitted
E = 1/(1 + (Q/Q0)^n) with Q = H^a·A^b·ω^c over a grid of powers. Every good choice scores rms 0.098–0.099.
Q = H·A·ω, as in law v8, is among them. Law v8's own constants score 0.122 on this set, which over-counts
the two outlier settings: 11 of its 66 budgets are theirs. No power of depth, amplitude or frequency
singles them out. Note 29 found that Γ, μw, kn and X do not either.

## 3. Where this leaves the law
The two outliers are specific settings. Their extra give-back of 0.1–0.25 is not set by the
depth-to-width ratio, nor by any combination of H, A and ω tried here. Without a measured cause, I leave
law v8 as it is. The 2D give-back has an unexplained error of about 0.09 beyond chance (note 30). It sets
the 2D speed's error where the speed is the small remainder of lag minus give-back.
