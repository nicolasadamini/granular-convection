# 37 — Beds that skip flights (period 3 or irregular) give nothing back

Note 36 found that slippery grains in 3D (μ = 0.2) give back almost nothing at landing. The landing
classifier of note 22 called that landing "between". This note looks at what actually happens, finds the
same thing in every run that gives nothing back, and tests a rule for when it happens.

Analysis: `analysis/left_behind.py` → `results/left_behind.json`. From the `.phase` file (48 phase bins)
it measures, per run:
- **left:** the grains in the bottom 1 d at their fewest over the cycle, as a share of the count at rest;
- **flight load:** the floor's mean load over bins 22–38 (late flight), in units of its cycle mean;
- the impact bin and peak, and the lag, give-back E and drift from the grain budgets.

## 0. Correction (read first): no grains are left behind; whole flights are skipped
§1–§5 below read the cycle-averaged `.phase` file. Read cycle by cycle from the grain frames, the
"left-behind" runs do something else. In whole cycles the bed is still on the floor at mid-flight, and in
the other cycles it flies normally. The average of those cycles looks like "28% of the bottom layer stays
on the floor". Two examples:
- 3D μw = 0.25, H = 26 and 3D μ = 0.2, H = 19: an exact 3-cycle pattern. (1) A big flight: the
  centre of mass rises 2.9 d, and the bed stretches by 0.65 d, since the top rises more than the bottom.
  (2) The bottom lands, but the stretched bed above keeps falling and packing down through the whole next
  cycle, so the bottom cannot take off. (3) A small flight, 0.9 d. Then the pattern repeats.
- 2D μw = 0.3, H = 45, seed 1: one flight every cycle until cycle 67, then the same 3-cycle pattern.
  Seed 2 flies every cycle throughout. The two "states" are a 1-cycle and a 3-cycle motion of the bed.
- Deep or soft beds (2D H = 58; 3D H = 36; 2D μw = 0.25, H = 59) skip flights irregularly rather than every
  third cycle.

So the beds that give nothing back are beds whose motion does not repeat every cycle. This is the
bouncing-ball route: period doubling, and windows of other periods, as the drive grows. Notes 26 and 29
met this only above Γ ≈ 3.6. Here it appears at Γ = 3 when wall friction or grain friction is low, or the
bed is deep or soft. The words "left behind" and "left" in the rest of this note mean this
cycle-averaged measure. `analysis/left_behind.py` measures the average; a per-cycle measure comes next
(note 38).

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

Results (`runs/lt37`, two seeds each; E is the give-back, E_loc the local law's value):

| setting | X | Y | law v8 (X rule) | rule B (Y) | left | peak | E (E_loc) |
|---|---|---|---|---|---|---|---|
| 2D μw = 1, H = 58, kn = 5e5 | 0.164 | 1.25 | spread | none | 0.11, 0.04 | ×4.2, ×4.1 | 0.07, 0.05 (0.25) |
| 2D μw = 0.3, H = 45, kn = 2e6 | 0.064 | 2.60 | sharp | left | **0.23, 0.00** | ×8.6, ×11.3 | **0.01, 0.64** (0.30) |
| 3D μw = 1, H = 36, kn = 5e5 | 0.102 | 0.61 | spread | none | 0.16, 0.01 | ×4.3, ×4.5 | 0.00, 0.01 (0.36) |
| 3D μw = 0.25, H = 24, kn = 5e5 | 0.068 | 2.66 | sharp | left | 0.31, 0.31 | ×11.2, ×9.1 | 0.00, 0.00 (0.43) |

- **Rule B fails.** It is wrong on both high-friction settings: they give nothing back, as law v8's X rule
  says. Their landings are spread (peak about ×4 instead of ×9–16), with few or no grains left behind.
  So wall friction does not protect a deep or soft bed as much as Y's μw^1.5 assumed.
- **Law v8's X rule fails too,** on the low-friction 3D setting: the landing is sharp by X, but a third
  of the bottom layer stays on the floor and nothing is given back. That is rule B's one success.
- **One setting has two outcomes.** In 2D at μw = 0.3, H = 45, one seed leaves 23% behind and gives back
  nothing (drift −0.238); the other leaves nothing and gives back 0.64 (drift −0.085). Same settings,
  drifts ×2.8 apart. Near the edge, the landing has two possible states and the seed picks one.
- **There are two ways to lose the give-back:** a spread impact (peak ≤ about ×5, from depth and
  softness: the X rule) and a left-behind layer (from low wall or grain friction with depth: what Y was
  meant to catch). After the fact, "lost if X > X* or Y > 1.9" fits all four settings (counting the split
  one as either), but that is fitted on what it is meant to predict, so it is a hypothesis, not a result.

## 4b. The two "states" are bursts (6 seeds × 300 cycles, `runs/bi37`)
The split setting (2D μw = 0.3, H = 45, kn = 2e6) was run with six more seeds for 300 cycles, every
cycle recorded. Each cycle is classed as flown, or skipped if the bed's bottom layer is still on the floor
at bin 28:
- **No seed stays in one state.** All six fly every cycle most of the time. They fall into bursts of the
  3-cycle pattern (skip, fly, fly), which last 2 to 15 repeats and then stop by themselves. Overall 3–8%
  of cycles are skipped, and up to 35% in a 40-cycle window.
- **Over 280 cycles the settings fix the averages:** lag 0.205–0.229, E 0.28–0.47 (E_loc 0.30), drift
  −0.117 to −0.148 (rms spread ×1.09 between seeds). The 100-cycle seed 1 (drift −0.238) had landed in a
  long burst.
- So this is intermittency near the edge of the 3-cycle regime, as in a bouncing ball just before a
  bifurcation. It is not two coexisting states. Skipped cycles lower the mean give-back in proportion to
  their share.
- **Consequence for the quick mode (note 35):** near this edge a 40-cycle window can catch a burst. There,
  quick runs need more seeds or longer windows. Checking the per-cycle skip pattern tells when.

## 5. What this changes
- **A left-behind bottom layer is the cleanest sign of a landing that gives nothing back.** Every run
  that leaves 17% or more of its bottom layer on the floor gives back almost nothing (E/E_loc ≤ 0.11).
  A spread impact (peak ≤ about ×5) does the same with few grains left.
- **Law v8's landing rule misses one of the two causes.** X catches depth and softness; it misses low
  wall friction (2D μw = 0.25, H = 59; 3D μw = 0.25, H = 26) and low grain friction in 3D (μ = 0.2).
  The fitted replacement Y failed its blind test. No rule is established.
- **Near the edge the bed switches in bursts** between the 1-cycle and the 3-cycle motion (§4b). Long
  averages are still set by the settings (seed spread ×1.09 over 280 cycles), but 40-cycle windows are
  not.
- **Next:** measure the skipped share per cycle over the run pool. Find what sets it, as a bouncing-ball
  bifurcation of the bed with an effective Γ (wall drag) and an effective restitution (stiffness, depth).
  Then predict it blind.
