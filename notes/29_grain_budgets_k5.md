# 29 — The left-out grain budgets, redone; law v8's halves on 46 budgets

Note 27 left out ten grain budgets: with `pstrobe_every=4` the recorded cycles all had the same parity, and
in those runs the drift alternates from cycle to cycle. Note 28 found a bed with period 3 as well. Here the
ten runs are rerun with the same settings and K = 5 (`runs/lagr_k5`, specs rebuilt from each run's `.meta`).
5 shares no factor with a period of 2 or 3.

## 1. The reruns are valid
In all ten, the grain drift now matches the tracked drift: within 3–15%, or within 0.01 d for the two
smallest drifts (−0.007 and −0.011). With K = 4, the gaps had been ×1.2–2.8. Being deterministic, the
reruns reproduce the old runs' tracked drift. `analysis/lagrangian.py lagr2d lagr3d lagr_k5` now writes all
sets to `results/lagrangian.json`.

## 2. Law v8's halves on every valid budget
`analysis/grain_pool.py` → `results/grain_pool.json` pools:
- the 28 budgets law v8 was fitted on (note 27);
- the nine K = 5 reruns below Γ = 3.8 (the tenth is at Γ = 4, outside the law);
- the eight valid blind6 budgets (note 28).

| budgets | n | lag: grains / law v8 | E of sharp landings: gap rms (mean) |
|---|---|---|---|
| fit set (note 27) | 28 | ×1.01, rms ×1.12 | 0.049 (+0.00), n = 24 |
| K = 5 reruns | 9 | ×1.12, rms ×1.17 | 0.162 (+0.11), n = 9 |
| blind6 | 8 | ×1.01, rms ×1.16 | 0.107 (+0.02), n = 7 |
| all sharp, 2D | 25 | | 0.113 (+0.04) |
| all sharp, 3D | 15 | | 0.060 (+0.00) |

- **The constants do not move.** Refitted on all 45 lags: 0.904·(H/30)^0.247, rms ×1.138 (law v8: 0.89·(H/30)^0.25,
  ×1.139). Refitted on all 40 sharp landings: E = 1/(1 + (Q/32.5)^1.35), rms 0.092 (law v8's 29 and 1.25:
  0.097). Law v8 stays as it is.
- **The lag holds everywhere**, within ×1.12–1.17 on each new set.
- **The give-back law fits 3D well (0.06) and 2D less well (0.11).** Note 27's 0.05 was optimistic. The
  budgets it left out were not a random tenth: they were the runs that alternate, and several of them give
  back more than the law.
- Four 2D runs give back 0.2–0.3 more of their lag than the law says:

  | run | Γ | ω | H | gap |
  |---|---|---|---|---|
  | blind5 b5_3 | 2.8 | 1.6 | 29 | +0.30 |
  | depth_w3_g_N400 | 3.0 | 3.0 | 19 | +0.28 |
  | blind6 b6_1 | 2.6 | 1.8 | 24 | +0.23 |
  | stiff_k_3e6 | 3.0 | 2.0 | 29 | +0.22 |

  No single setting explains them. Against the give-back gap of the 40 sharp landings, the correlation with
  each of A, Γ, ω, μw, kn, H/W, X and Q is at most 0.25. The cycle-to-cycle alternation does a little better
  (0.33): stiff_k_3e6 alternates by ±0.40 d. b6_1 and b5_3 are the two blind runs law v8 and law v6 missed
  most on the high side (×1.32 and ×1.58).

## 3. What this means for the speed
A gap of 0.1 on E moves the speed by 0.1·lag. That is 15–25% of a typical drift. So the 2D scatter in E
is what sets law v8's blind 2D score (rms ×1.33), against ×1.10 in 3D. To do better in 2D, the next step
is to find what sets those extra give-backs. The bed's cycle-to-cycle alternation is the only lead so far.
