# 30 — How much of the 2D error is chance: the same settings with other seeds

Note 29 found four 2D runs that give back 0.2–0.3 more of their lag than law v8 says. No setting
explained them. Before looking for a cause, this note asks whether they are just unlucky runs. The same
settings started from different random packings (seeds) can drift differently.

Seven 2D settings (W = 20 or 40), each rerun with seeds 101 and 102, `pstrobe_every=5`, in `runs/seeds2d`:
- the four outliers: blind5 b5_3, blind6 b6_1, stiff_k_3e6 and depth_w3_g_N400;
- three settings law v8 fits: sweep_s_ref, depth_h_N750 and sweep_s_G2.5.

Analysis: `analysis/seed_scatter.py` → `results/seed_scatter.json`.

## 1. Result
| setting | drift, three seeds | give-back gap to law v8, three seeds |
|---|---|---|
| b5_3 | −0.171, −0.216, −0.239 | +0.30, +0.15, +0.11 |
| b6_1 | −0.140, −0.146, −0.115 | +0.23, +0.20, +0.23 |
| stiff_k_3e6 | −0.212, −0.238, −0.248 | +0.22, +0.08, +0.07 |
| depth_w3_g_N400 | −0.024, −0.032, −0.039 | +0.28, +0.18, +0.17 |
| sweep_s_ref | −0.257, −0.242, −0.277 | −0.00, +0.09, +0.02 |
| depth_h_N750 | −0.301, −0.317, −0.349 | +0.04, −0.10, −0.09 |
| sweep_s_G2.5 | −0.170, −0.216, −0.152 | +0.05, −0.08, +0.08 |

- **Same settings, other seed: the 2D drift moves by rms ×1.16, and the give-back share by 0.07.** This is
  pooled over the seven settings.
- **The error bars quoted so far are too small by about ×2.** They come from splitting one run into blocks,
  so they miss the run's own state. That state includes the packing along the walls and the shape of the
  rolls, and it lasts the whole run.
- **Two outliers were mostly unlucky.** With the other seeds, stiff_k_3e6 is within 0.08 of law v8 and b5_3
  within 0.11–0.15. Their first runs were the extreme ones.
- **Two outliers are real.** b6_1 (Γ = 2.6, ω = 1.8, H = 24) gives back 0.20–0.23 more with every seed.
  depth_w3_g_N400 (Γ = 3, ω = 3, H = 19) gives back 0.17–0.28 more. Both also lag about 20% more than
  law v8. The two errors partly cancel in the speed. Both beds are about as deep as the box is wide
  (H ≈ W). I have not found what they share beyond that.

## 2. What this means for the law
- **No law can match single 2D runs (W = 20) better than about rms ×1.16.** That is the chance scatter
  between runs. Law v8's blind 2D score was ×1.33 (note 28). Taking the chance part out in quadrature leaves
  about ×1.28 that is the law's own error. On the give-back share, 0.11 in 2D (note 29) less 0.07 of chance
  leaves about 0.09.
- In 3D the beds hold 5–20 times more wall grains per run. Their chance scatter should be smaller. The
  3D scatter of the give-back share is 0.06 (note 29), of which an unknown part is chance.
- So in 2D, about a third of law v8's error (in squared log terms) is run-to-run chance. The rest sits in
  a few settings like b6_1, which lag and give back more than the law. A
  better 2D law has to find what sets those. The best value is in settings near H ≈ W at moderate Γ, which
  will need several seeds each.
- Earlier notes compared single runs whose quoted errors were too small. Differences of 10–15% between
  two single 2D runs are within chance.
