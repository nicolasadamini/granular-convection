# 22 — The landing spreads when a wave takes too long to cross the bed

Note 19 found two ways a bed lands: sharp (the floor takes the load late and all at once) and spread
(the floor takes it early and slowly). The crossover was at H* ≈ 30–44 d at ω = 2 and 3 (2D). Law v5
put it at a fixed H* = 40 d. Two facts did not fit that:
- **3D at small amplitude.** On the existing 3D runs at ω = 4–6, law v5 gave ×0.19–0.37 of the drift.
  These beds (H = 26–39 d) land spread, so they keep most of their lag. Law v5 called them sharp and
  gave nearly all of it back.
- **Stiffness.** In the old runs at H ≈ 30, ω = 2 the landing is spread for kn ≤ 2e5 and sharp for
  kn ≥ 5e5.

So I tested a second rule. An elastic wave crosses the bed at c = d·√(kn/m). The landing spreads when
the crossing time H/c is more than a fixed small share of the cycle. In units of d, √(d/g) and mg/d,
this is a single number:

X = H·ω / √kn,   sharp if X < X*, spread if X > X*.

From H* = 40 d at kn = 5e5 and ω = 2, X* ≈ 0.113, so H* = 40·√(kn/5e5)·(2/ω) d.

Analysis: `analysis/landmap.py` → `results/landmap.json`. Runs: `runs/landmap3d`, `runs/landmap2d`,
`runs/landmap_kn` (Γ = 3, μw = 0.5, seed 11).

## 1. The test, predicted before the runs
The two rules were written in `results/landmap_predictions.json` before the runs started: the ω
series in 931a771, the stiffness series in 48538df. Each run's landing type comes from the floor load
(note 19 §4):
- **sharp:** the load starts at phase bin ≥ 38 of 48, with a peak ≥ 6 times its mean;
- **spread:** the load starts at bin ≤ 35, with a peak ≤ 5;
- **between:** anything else.

| series | runs | fixed depth right | wave rule right |
|---|---|---|---|
| 3D slab, ω = 2–6, H = 10–41 | 9 | 6 of 6 clear | 6 of 6 clear |
| 2D, ω = 3–6, H = 10–44 | 10 | 6 of 9 clear | 8 of 9 clear |
| 2D, ω = 2, kn = 2e5–5e6, H = 15–58 | 7 | 2 of 6 clear | 6 of 6 clear |
| **all** | 26 | **14 of 21** | **20 of 21** |

"Clear" leaves out runs that measured "between". The one run the wave rule called borderline also
measured "between".

- **Fixed depth fails three times at small amplitude.** Beds of 29–36 d land spread at ω = 3, 4 and 6.
- **It fails four times at high stiffness.** This was the deciding test. At ω = 2, beds of 44 and
  58 d land spread with kn = 5e5 (note 19). With stiffer contacts they land sharp:

  | kn | H | floor load from bin | peak | E | rule |
  |---|---|---|---|---|---|
  | 5e5 (note 19) | 44 | 35 | 4.8 | 0.10 | spread |
  | 1e6 | 43 | 40 | 8.4 | 0.37 | sharp |
  | 2e6 | 44 | 41 | 10.2 | 0.31 | sharp |
  | 1e6 | 58 | 37 | 5.0 | 0.14 | between (X = 0.116, called borderline) |
  | 2e6 | 58 | 40 | 7.6 | 0.23 | sharp |
  | 5e6 | 58 | 40 | 9.7 | 0.24 | sharp |

- **The wave rule's one miss** is 2D at ω = 6, H = 14: sharp, though the rule said spread
  (X = 0.121, near the line). At ω = 6 the 2D crossover is at H ≈ 17–19 d, not 13.
- **3D crosses over earlier.** At ω = 4 the 3D crossover is at H ≈ 15–20 d, against 20–29 d in 2D.

## 2. One number sorts every run
All Γ = 3, μw = 0.5 runs, old and new, sorted by X: 2D boxes with W ≥ 12 and 3D slabs and
cylinders. They cover ω = 1–8, kn = 5e3–5e6 and H = 10–78 d.

| | sharp up to X = | spread from X = | runs (sharp, spread) |
|---|---|---|---|
| 2D | 0.122 | 0.124 | 48, 40 |
| 3D | 0.084 | 0.116 | 10, 7 |

So X* ≈ 0.12 in 2D and ≈ 0.10 in 3D. The "between" runs sit at X = 0.11–0.16. Three old runs are the exceptions: mw/n_0.5 and its copy
(X = 0.089) and the softest run, k_5e3 (X = 0.89).

What X means: X* = 0.12 is a crossing time H/c of 0.12/ω, i.e. 1/50 of a cycle. A sharp landing
needs the whole bed to be stopped within about one phase bin. A deeper, softer or faster-shaken bed is
still being compressed from below when the floor turns, so it lands spread.

**Correction to note 19.** H* is not a fixed depth. Note 19 ruled out H/A (∝ ω²) but took the two
frequencies to share one H*. The ω = 3 crossover is at ≈ 29–36 d, against ≈ 40 d at ω = 2. That
fits H* ∝ 1/ω, and the stiffness series fixes the √kn factor.

**Correction to note 04.** kn = 5e5 gives converged drifts at H ≈ 30, ω = 2, which is the case note
04 tested. It does not give converged landings for deeper beds: at H = 44–58 the landing type still
changes up to kn = 5e6. kn = 5e5 is the stiffness where a wave crosses 40 d in 1/50 of a cycle at ω = 2.

## 3. The capped give-back holds in deep sharp beds
Note 20 fitted G_max = k/H with k = 8.7 d² on sharp landings at H ≤ 36. The stiff series gives sharp
landings at H = 43–58, outside that range. With the measured lag, the cap predicts their give-back
E = 0.32, 0.33, 0.24 and 0.23. The measured values are 0.37, 0.31, 0.24 and 0.23. The run near the
line (kn = 1e6, H = 58, "between") gives back 0.14 (cap rule 0.26).

## 4. Law v6
Law v6 is law v5 with H* = X*·√kn/ω (X* = 0.12 in 2D, 0.10 in 3D), in `analysis/flight_lag.py:
law_v6`. Against the tracked wall drift, on the Γ = 3 runs above (X* was read off these runs, so the
score is in-sample):

| runs | n | law v5 | law v6 |
|---|---|---|---|
| 2D, kn ≥ 5e5 | 69 | median ×0.92, rms ×1.65 | median ×0.98, rms ×1.38 |
| 3D slab and cylinder | 18 | median ×0.65, rms ×2.53 | median ×0.96, rms ×1.44 |
| 2D, kn < 5e5 (soft, not physical) | 27 | ×0.32, rms ×3.27 | ×0.50, rms ×2.35 |

- **3D small-amplitude beds are fixed.** d_w4 is ×1.03 (law v5 ×0.22). t_w3_H28 is ×0.95 (×0.33).
  cyl/c_H42 is ×1.30 (×0.33).
- **Error 1: spread landings at small amplitude give back more than ℓ = 10 d says.** At
  ω = 4–8, H = 29, E = 0.3–0.7, against 0.27 from the rule. Law v6 is ×1.5–2.6 too fast on these runs
  (2D ω = 4–8 and the ω = 4–6 cylinders). Like the sharp landings of note 20, they give back nearly all of
  a sub-grain lag.
- **Error 2: stiff deep beds lag more than law v4 says.** The lag is 0.57–0.64 d at kn ≥ 1e6,
  H ≥ 43, against 0.44 from law v4 (κ = 0.32–0.36 instead of 0.25). So law v6 is ×0.66–0.74 on them.
  The depth series at kn = 5e5 already showed κ ≈ 0.28–0.30 for H ≥ 29 (note 21 §4).

## 5. What this means for real beds
Glass beads have an effective kn ≈ 1e6–1e7 in these units (note 04). With X* = 0.10 (3D):
- **2 mm beads at 15 Hz** (ω = 1.35 √(g/d)): H* ≈ 70–230 grains.
- **2 mm beads at 50 Hz** (ω = 4.5): H* ≈ 20–70 grains.

So in most shaker experiments (H ≈ 20–100 grains, 10–30 Hz) the landing is sharp. There the convection
speed is set by the capped give-back, and the speed stops growing with depth only above H*. This is a
prediction you can test: at fixed Γ, the depth where the speed stops growing with H should fall as 1/f.

**Uncertainty.** Real contacts are Hertzian, so their stiffness depends on how hard the grains hit.
The X* found here is for linear springs, so the range above is only an order of magnitude.

## 6. What is still open
- The give-back of spread landings at small amplitude (§4, error 1). A capped form, like note 20's, is
  the first thing to try.
- κ rises with depth and with stiffness (§4, error 2). It is the lag, not the landing, that now limits
  stiff deep beds.
- Law v6 has not been tested blind. The 3D crossover X* = 0.10 is set by only two run pairs.
