# 37 — Beds that leave part of their bottom layer on the floor give nothing back

Note 36 found that slippery grains in 3D (μ = 0.2) give back almost nothing at landing. The landing
classifier of note 22 called that landing "between". This note looks at what actually happens, finds the
same thing in every run that gives nothing back, and tests a rule for when it happens.

Analysis: `analysis/left_behind.py` → `results/left_behind.json`. From the `.phase` file (48 phase bins)
it measures, per run:
- **left:** the grains in the bottom 1 d at their fewest over the cycle, as a share of the count at rest;
- **flight load:** the floor's mean load over bins 22–38 (late flight), in units of its cycle mean;
- the impact bin and peak, and the lag, give-back E and drift from the grain budgets.

## 1. What the 3D μ = 0.2 bed does
| | μ = 0.5 | μ = 0.2 |
|---|---|---|
| bottom-layer grains on the floor in mid-flight | 0 of 60 | 17 of 60 (28%) |
| floor load over bins 22–38 (cycle mean = 1) | 0.00 | 0.79 |
| main impact: bin, peak | 44, ×15.8 | 47, ×11.3 |
| E | 0.60 | 0.05 |

When the bed takes off (bins 16–18), about a quarter of its bottom layer stays on the floor. As the plate
comes back up, the bed comes down onto these grains: the floor already carries 0.8 times the mean load
over the late flight, before the main impact. The impact is still sharp but later and weaker. The landing
that ends the cycle is not a sudden stop of the whole bed, so there is no give-back.

## 2. In all earlier runs, a left-behind layer means no give-back
115 earlier runs at Γ = 2.5–3.5 with a gap over 1 d (A ≥ 0.6 d) and a measurable lag. Their give-back is
compared with the local law of note 34 (E_loc, band mean, ℓ0 = 13.5):

| left | runs | E / E_loc |
|---|---|---|
| ≤ 0.01 | 103 | 0.59–2.57 (μ = 0.1–0.2 2D runs are the high end, note 36) |
| 0.02–0.05 | 6 | 0.55–0.82 |
| 0.17–0.30 | 6 | **0.01–0.11** |

The six runs with a left-behind layer are: 2D H = 59 (μw = 0.5, kn = 5e5), 2D H = 59 (μw = 0.25, kn = 2e6,
two seeds), 3D H = 36 (blind6/b6_7), and 3D μ = 0.2 (two seeds). The soft-grain runs of the early notes
(kn = 5e3–1e5, W = 40) also leave 29–38% behind, as do the deep 3D beds of notes 19–22 (H ≥ 40: 29–30%);
they have no grain tracking, so they are not in the table. So the share left on the floor is a direct,
continuous measure of the landing type. It can replace the sharp/spread/between labels.

## 3. What removes it (3D, μ = 0.2, quick runs `runs/b37`, two seeds each)
| change from the 3D μ = 0.2 run (H = 18, μw = 0.5, kn = 5e5) | left | E | drift |
|---|---|---|---|
| none | 0.28, 0.30 | 0.04, 0.06 | −0.222, −0.228 |
| half the depth (H = 9) | 0, 0 | 0.66, 0.61 | −0.072, −0.099 |
| 8 times stiffer grains (kn = 4e6) | 0, 0 | 0.70, 0.66 | −0.096, −0.115 |
| twice the wall friction (μw = 1) | 0, 0 | 0.63, 0.65 | −0.136, −0.128 |
| μ = 0.3 | 0, 0.07 | 0.61, 0.39 | −0.142, −0.197 |
| μ = 0.8 | 0, 0 | 0.58, 0.62 | −0.144, −0.129 |

Each change alone removes the left-behind layer, and the give-back comes back to about the local law
(E_loc ≈ 0.50 at H = 18, 0.65 at H = 9). μ = 0.3 sits at the edge: one seed of two leaves 7%.
So depth, softness and low wall friction all push towards leaving grains behind, and low grain friction
makes it happen sooner in 3D. In 2D, μ down to 0.1 leaves nothing behind at H = 29.

2D runs (`runs/b37`, Γ = 3, ω = 2, μ = 0.5):
- μw = 0.25, H = 29, kn = 2e6: nothing left, and the bed gives back all of its small lag (E 0.87, 1.21,
  drift −0.026, +0.030). The rolls almost stop, as the experiments with low wall friction report (note 33).
- μw = 0.25, H = 59, kn = 8e6: 12% and 17% left (against 24–28% at kn = 2e6), E = 0.16, 0.09.
- μw = 0.5, H = 58, kn = 2e6: nothing left in either seed, E = 0.16, 0.19. With the same X/μw as the run
  above, it keeps no grains behind: wall friction matters more than 1/μw.

## 4. A rule, fitted, then tested blind
Law v8 calls a landing spread when X = Hω/√kn passes 0.12 (2D) or 0.09 (3D). X has no wall friction, and
the runs above show that wall friction matters at fixed X. At μ = 0.5, a search over
Y = H^a·ω/(√kn·μw^b) separates the 5 runs with a left-behind layer (left ≥ 0.1) from the 91 without one
(left ≤ 0.01) best at a = b = 1.5:

  **Y = (H/μw)^1.5 · ω/√kn, left-behind when Y > 1.9.**

The margin is thin: the threshold lies between 1.77 and 1.99. The rule was then tested on four new
settings chosen so that it and law v8's X rule disagree. The predictions were committed before the runs
(`results/left_predictions.json`).

BLIND

## 5. What this changes
WHATCHANGES
