# 20 — A sharp landing gives back a capped amount, not a share

Note 19 left one gap: in sharp landings the give-back E was not predicted. ℓ = 23 d fits Γ = 3, ω = 2,
but small amplitudes give back nearly everything (E = 0.9–1 at ω = 3, and 0.86 in the blind run b_p3).
Listing the amount given back per landing, (wall − centre drift) − lag in d, rather than the share E,
showed a pattern. At Γ = 3, H ≈ 30, it was 0.29–0.30 d at ω = 1.4 (lag 0.9 d) and 0.20–0.33 d at ω = 2
(lag 0.4–0.5 d). At ω = 3, where the lag is 0.22 d, it was nearly all of the lag.

Analysis: `analysis/cap.py` → `results/cap_check.json`. Runs: `runs/cap`.

## 1. The test, predicted before the runs
Hypothesis: a sharp landing gives back at most ~0.3 d (0.20–0.35 d), whatever the lag. The alternative
was a fixed share: E ≈ 0.57 at H = 29 and 0.84 at H = 15, as at ω = 2. The predictions are in
`results/cap_predictions.json`, committed (65ec9c1) before the runs. The test used three runs at
Γ = 3 with amplitudes larger than any run so far:

| run | ω | A [d] | H | lag | given back | E | cap said | share said |
|---|---|---|---|---|---|---|---|---|
| k_w1.2_N600 | 1.2 | 2.08 | 30 | −1.094 | 0.335 | 0.31 | 0.20–0.35 d | E ≈ 0.57 |
| k_w1_N600 | 1.0 | 3.00 | 30 | −1.420 | 0.355 | 0.25 | 0.20–0.35 d | E ≈ 0.57 |
| k_w1.2_N300 | 1.2 | 2.08 | 15 | −0.881 | 0.480 | 0.55 | 0.20–0.35 d | E ≈ 0.84 |

All three landings are sharp: the floor takes the load back from phase 42–43, with a peak 13–15 times
its mean.

- **At H = 30 the cap holds.** The amount given back is 0.29–0.36 d for lags of 0.9, 1.1 and 1.4 d. It
  barely grows while the lag grows by half again. The fixed share misses by ×2: E is 0.25–0.31, not 0.57.
  The ω = 1 run gave back 0.355 d, just above the predicted range.
- **At H = 15 the fixed cap fails.** The shallow bed gives back 0.48 d, more than any bed at H = 30.
  E = 0.55 is between the two predictions. So the cap is not a constant: it falls with depth.

## 2. A capped give-back that falls with depth
One form covers the Γ = 3, 2D, sharp landings (W ≥ 10, H = 10–36):

given back = G_max · (1 − exp(−|lag| / G_max)),   G_max = k / H,   k ≈ 8.7 d²   (2D, Γ = 3).

- **A small lag** (|lag| ≪ G_max) is given back almost entirely: E ≈ 1 − |lag| / (2 G_max). That is
  the small-amplitude case. At ω = 3, H = 19 it gives E = 0.79 (measured 0.98). At ω = 5 it gives
  E ≈ 0.93 for b_p3 (measured 0.86).
- **A large lag** gives back G_max and keeps the rest. That is the large-amplitude case.
- **G_max ∝ 1/H.** A fixed amount k ≈ 9 d² of wall material, per unit of wall, is pushed back up at
  each landing. Averaged over the bed's height, it counts for less in a deeper bed. This matches note
  15: the give-back is anchored at the floor and decays over a fixed length. Its total is fixed, so
  its average over the depth is ∝ 1/H.

**Fit and comparison** (drift = |lag| − given back, measured lag, k fitted after the test):

| rule | runs | median | rms | range |
|---|---|---|---|---|
| capped give-back | 29 | ×1.01 | ×1.30 | ×0.38–1.77 |
| ℓ = 23 d (note 15) | 29 | ×0.94 | ×1.31 | ×0.61–1.75 |
| capped give-back, lag > 0.8 d | 5 | ×1.06 | ×1.06 | ×1.01–1.08 |
| ℓ = 23 d, lag > 0.8 d | 5 | ×0.67 | ×1.53 | ×0.61–0.70 |

Over the old range (ω = 2) the two rules are equally good, because ℓ = 23 d was tuned there. They
part at large amplitude, where only the cap holds (within 8%), and at small amplitude, where only the
cap gives E near 1.

## 3. Where k is not the same
- **Γ.** The k that fits each run is 3.0 d² at Γ = 2 and 5.2 d² at Γ = 2.5 (2 runs each), against
  8.9 d² at Γ = 3. With k = 8.7 the Γ = 2–2.5 drifts come out ×0.56 (rms ×1.84). The landing pushes
  back less at weaker shaking. With so few runs I do not fit k(Γ) yet.
- **3D.** The slab and the cylinder give back less (×0.68 with the 2D k, rms ×2.2), as note 16 found.
- **Narrow 2D boxes** (W = 6 and 8) give back less: ×0.66.
- **Spread landings** (deep beds, note 19) are not covered: they keep ℓ = 10 d.

## 4. What this changes
- **The open part of note 19 is narrowed.** Small and large amplitudes are the two ends of one rule,
  not two puzzles. The landing gives back a fixed amount of wall material per wall, not a fixed share of
  the lag. It is all of the lag when the lag is small (sub-grain), and only k/H when the lag is large.
- **The test was predicted before the runs.** At H = 30 the cap held, and the fixed share failed by ×2.
  The depth dependence (G_max = k/H) was fitted afterwards, so it needs its own blind test.
- **Law v5, to test blind.** Law v4's lag, then:
  - for a sharp landing (H < H* ≈ 40 d), the capped give-back with k(Γ);
  - for a spread landing (H > H*), ℓ = 10 d.
  The missing pieces are k(Γ) below Γ = 3 and in 3D.
