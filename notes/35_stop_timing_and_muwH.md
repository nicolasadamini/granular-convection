# 35 — Two tests of note 34's open ideas, and a faster way to run tests

Note 34 left two ideas to test:
- **(a)** ℓ0, the give-back constant, could come from the stop travelling up the bed at a fixed speed;
- **(b)** the lag could depend on wall friction and depth only through the product μw·H, as a Coulomb
  block driven by the in-flight wall pressure (∝ H) would.

Both are rejected. Two side results:
- the local give-back law holds on new runs, except for one deep bed with low wall friction;
- short runs that record every cycle measure as well as the long ones, about four times faster.

## 1. Timing the stop (runs/finestop, `analysis/stop_front.py` → `results/stop_front.json`)
`sim/dem` has a new option `pnph=M`: the `.pstrobe` frames are taken at M phase bins instead of 48. If
pnph is not set, all outputs are byte-identical to before (checked on a short run: `.meta`, `.phase`,
`.strobe`, `.pstrobe`). Six 2D runs, W = 20, 200 cycles, pstrobe_every = 7 (20 recorded cycles),
pnph = 480. The grains are cut into 2 d slabs by their height at phase 0. A slab's stop is when its
downward speed falls below 0.2 of its largest speed in that descent.

| run | Γ, ω, Aω | kn | H | stop crosses the bed in | give-back starts before the stop by | E vs local law, rms |
|---|---|---|---|---|---|---|
| fs_G2 | 2, 2, 1.0 | 5e5 | 29 | 0.037 cycle | 0.049 cycle | 0.067 |
| fs_ref | 3, 2, 1.5 | 5e5 | 29 | 0.071 | 0.102 | 0.129 |
| fs_ref_k4e6 | 3, 2, 1.5 | 4e6 | 29 | 0.068 | 0.074 | 0.048 |
| fs_ref_N1200 | 3, 2, 1.5 | 2e6 | 58 | 0.067 | 0.047 | 0.060 |
| fs_w1 | 3, 1, 3.0 | 5e5 | 30 | 0.048 | 0.038 | 0.026 |
| fs_w4_N300 | 3, 4, 0.75 | 5e5 | 14 | 0.084 | (lag too small to time) | 0.48 |

- **The stop does not travel at a fixed speed.** It crosses a 58 d bed in the same time as a 29 d
  bed, and it crosses as fast with kn = 4e6 as with 5e5. Its apparent speed runs from 73 to 216 d/√(d/g),
  which is 13 to 136 times the impact speed. So it is neither an elastic wave (it would scale as √kn) nor
  a front at fixed speed.
- **The give-back at each height starts before the stop arrives,** by 0.04–0.10 cycle. That is while the
  bed is still falling past the walls, as the gap closes. So the give-back is not caused by the stop
  reaching the wall layer. Idea (a) is rejected.
- **The slide past the wall before the stop** (0.01–0.66 d) does not collapse E across runs either.
- **The local law E(z) = 1/(1 + z·Aω/13.5) holds on these new runs** (rms 0.03–0.13; fs_w4_N300 is too
  noisy to judge). That includes a bed twice as deep and eight times stiffer than most of the fit set.

## 2. Is the lag a function of μw·H? (runs/muwH, `analysis/muwH_test.py` → `results/muwH_test.json`)
Three 2D settings with μw·H ≈ 15, Γ = 3, ω = 2, kn = 2e6, two seeds each, 500 cycles, pstrobe_every = 5.
The predictions were committed before the runs (`results/muwH_predictions.json`, 279f6a6). The block model
says the three lags are equal, within a ratio of 1.3. Law v8 says they differ by ×2.0.

| setting | μw | H | lag (grains), two seeds | law v8 lag | E (mid band) | landing | drift tracked | law v8 drift |
|---|---|---|---|---|---|---|---|---|
| m1_N300 | 1.0 | 15 | 0.457, 0.457 | 0.472 | 0.51, 0.53 | sharp | −0.230, −0.208 | −0.197 |
| m05_N600 | 0.5 | 29 | 0.462, 0.454 | 0.385 | 0.51, 0.59 | sharp | −0.219, −0.196 | −0.240 |
| m025_N1200 | 0.25 | 59 | 0.169, 0.161 | 0.235 | 0.02, 0.03 | **between** | −0.203, −0.174 | −0.188 |

- **The block model is rejected.** The lags differ by ×2.8, against < 1.3 predicted. The lag is not set
  by μw·H, i.e. not by the friction force the wall can apply.
- **Law v8's lag is right in direction and size here:** ×0.97, ×0.84 and ×1.42. Most of the spread is at
  μw = 0.25, where the lag falls faster than κ(μw) says. That fits the experimental report that
  convection stops when wall friction is low (note 33).
- **The deep bed with low wall friction lands neither sharp nor spread.** Its bottom never leaves the
  floor: 3 grains stay in the bottom 1 d in mid-flight. The floor takes the load from bin 31 with a peak 7.7
  times its mean. It then gives back almost nothing (E = 0.02–0.03). Law v8's wave rule called it sharp
  (X = 0.084 < 0.12). So the landing crossover depends on more than X. Here low wall friction, or depth
  itself, keeps the bottom down. Law v8 still gets this drift (×0.92 and ×1.08), because its two errors cancel:
  too much lag, and too much give-back.
- **The local give-back law:** at μw = 1, H = 15 it fits to within 0.04 at every height. At μw = 0.5,
  kn = 2e6 the bed gives back 0.1–0.2 more than the law above z·Aω ≈ 10. The stiffer runs of the
  pool (stiff_k_3e6, kn = 2e6–4e6) scatter the same way. At μw = 0.25, H = 59 the law fails, since that
  landing is not sharp.

## 3. Short runs measure as well as long ones (runs/quick)
Until now, runs recorded grain positions only every 5 or 7 cycles over 200–500 cycles, to avoid the
parity trap (notes 27, 29). Recording every cycle (`pstrobe_every=1`) avoids it too, since 1 shares no
factor with any period. `analysis/lagrangian.frames` now drops the repeated frame that this produces
(the end of one cycle is the start of the next). Older runs read exactly as before: lagr2d/sweep_s_ref
still gives lag 0.405, E 0.37.

The reference setting (Γ = 3, ω = 2, μw = 0.5, N = 600), 100 cycles of which 40 recorded, three seeds:

| runs | wall time | lag | E | drift tracked |
|---|---|---|---|---|
| 3 short runs (100 cycles, all recorded) | 2 min, in parallel | 0.41, 0.44, 0.41 | 0.32, 0.35, 0.46 | −0.280, −0.288, −0.222 |
| 3 long runs (200 cycles, 1 in 4 or 5 recorded) | about 4 min each | 0.43, 0.43, 0.41 | 0.47, 0.40, 0.37 | −0.242, −0.277, −0.257 |

The two agree within the seed scatter of note 30. Three short seeds also measure that scatter, which one long
run cannot. From now on new ideas are tried this way (2D, W = 20, 100 cycles, pstrobe_every = 1, three
seeds, about 2 min per setting), and only what holds up gets long runs, 3D and a blind test. This resolves
effects of about 20% or more, not finer ones.

## 4. What this changes
- **The give-back:** the local law stands on new runs. Its constant ℓ0 still has no mechanism. The
  give-back happens while the bed falls past the walls in the last 0.05–0.10 cycle before it stops, which
  is where to look next.
- **The lag:** it is not limited by the wall's friction force. κ(μw) falls steeply below μw ≈ 0.3.
- **A new gap in law v8:** a deep bed with low wall friction (μw = 0.25, H = 59) keeps its bottom on the
  floor and gives back nothing, although the wave rule calls its landing sharp.
