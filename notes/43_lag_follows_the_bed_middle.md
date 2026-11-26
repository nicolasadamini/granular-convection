# 43 — The wall layer's slip follows how far the bed's middle moves, not the bottom's gap

Note 42 found that at Γ = 2, soft deep beds slip about twice as much at the wall per unit of flight gap, as
if κ doubled. This note tests three explanations, all written down before measuring.

Code:
- `analysis/wall_pull.py` → `results/wall_pull.json` (predictions: `results/wall_pull_predictions.json`, 3c7a3bc);
- `analysis/band_excursion.py` → `results/band_excursion.json` (predictions: `results/band_excursion_predictions.json`, be06b66);
- `analysis/excursion_blind.py` → `results/excursion_blind.json` (predictions: `results/excursion_blind_predictions.json`, 2844db5).

Data: 78–79 2D runs with μ ≥ 0.3 and μw ≥ 0.5 (gx40, quick, q36, b37, lt37, bi37, lagr2d).

## 1. The wall does not pull harder, and the dragged layer is not thicker
- **Wall pull (fails).** f_flight is the wall's normal force on the bed, averaged over the flight, divided by
  its mean over the cycle. It does not track the extra lag: r = −0.05 with lag/lag_v8. Two of the three soft
  Γ = 2 beds do keep more wall load in flight (0.21 and 0.31 against 0.03 for the stiff bed), but the third,
  H = 44, does not (0.05), and it lags the most.
- **Thicker layer (fails).** The slip relative to the bed's centre, binned by distance from the wall, has the
  same shape in every run. It falls to a third within 1 d and is gone by 5 d. Its width, Σ S / S0, is
  1.6–2.4 d everywhere. In the soft Γ = 2 beds it is 1.93–2.00 d, against 1.65 d in the stiff one (×1.2;
  the test needed ×1.5).

So the layer that slips has the same width everywhere: about 2 grains, whatever the bed. Only the amount of
slip changes. At the wall, the slip over the flight divided by the bottom's gap is 0.30–0.35 at Γ = 3, and
0.44–0.77 in the soft Γ = 2 beds.

## 2. What the wall layer follows: the excursion of the bed's middle
Seen in 5 runs before the test: in a soft deep bed at Γ = 2, the middle of the bed rises and falls much more
than its bottom.

| run | bottom's range (d) | band's range (d) | ratio |
|---|---|---|---|
| stiff Γ = 2, H = 29 | 0.53 | 0.60 | 1.1 |
| soft Γ = 2, H = 44 | 0.63 | 0.95 | 1.5 |
| soft Γ = 2, H = 66 | 0.50 | 0.97 | 1.9 |
| soft Γ = 2, H = 88 | 0.40 | 0.98 | 2.5 |
| Γ = 3 reference | 1.32 | 1.51 | 1.1 |

Law v8 scales the lag with g(Γ)·A, the gap of an inelastic ball. If the wall layer's slip is set by how far the
band moves past the walls, the lag should follow the band's excursion instead.

**Pre-registered test (passes, but carried by the runs that gave the idea).**
- Over 78 runs, log(lag/lag_v8) and log(excursion/gap_ball) correlate at r = 0.72.
- 92% of the runs fall within ×0.8–1.25 of the median ratio (1.29), including all four Γ = 2 gx40 runs.
- Without the 7 runs I had looked at, r drops to 0.23. In the other runs the excursion hardly varies
  (0.77–1.04 × gap_ball), so they cannot test the idea. The rms error over all runs falls from 0.19
  (law v8) to 0.13 (with the excursion).

An independent test needs runs where the excursion varies (§3).

## 3. Blind test on new runs (passes)
Rule, fixed before the runs: lag = 1.29 × lag_v8 × excursion / gap_ball. The excursion is measured in the run
itself, so this tests the mechanism, not a prediction from the settings. `runs/ex43`: 2D, W = 20, μ = 0.5,
e = 0.8, 100 cycles, one seed each unless stated.

| run | Γ | ω | kn | μw | H | X | excursion / ball | lag | rule | law v8 |
|---|---|---|---|---|---|---|---|---|---|---|
| e1 | 2 | 2 | 5e5 | 0.5 | 66 | 0.19 | 1.65 | 0.410 | ×1.15 | ×2.44 |
| e2 | 2 | 2 | 1e5 | 0.5 | 33 | 0.21 | 1.19 | 0.248 | ×1.14 | ×1.75 |
| e3 | 2 | 2 | 2e5 | 0.5 | 22 | 0.10 | 1.00 | 0.119 | **×0.72** | ×0.93 |
| e4 | 2.25 | 2 | 2e5 | 0.5 | 66 | 0.30 | 1.13 | 0.351 | ×1.02 | ×1.48 |
| e5 | 2 | 3 | 2e5 | 0.5 | 44 | 0.30 | 1.43 | 0.115 | ×0.93 | ×1.69 |
| e6 | 2 | 2 | 2e5 | 1.0 | 44 | 0.20 | 1.32 | 0.354 | ×0.94 | ×1.60 |
| e7 (gx40 X0.20, seed 2) | 2 | 2 | 2e5 | 0.5 | 44 | 0.20 | 1.08 | 0.231 | ×1.09 | ×1.52 |
| e8 | 3.5 | 2 | 2e5 | 0.5 | 68 | 0.30 | 0.63 | 0.661 | **×1.28** | ×1.04 |

(measured lag ÷ prediction)

- **The rule is within ×0.8–1.25 in 6 of 8 runs; law v8 in 2 of 8.** The rms log error is 0.16 against
  0.49. The test passes.
- **The cleanest check is e7, a second seed of gx40 X0.20.** Same settings, but its middle moved 0.68 d
  instead of 0.95 d, and its lag is 0.23 d instead of 0.34 d. The rule follows that change; law v8, which
  only sees the settings, cannot. So a bed with the same settings can sit in two states (as in note 37),
  and the lag goes with the state.
- **The two misses are the cases where law v8 is right:** a shallow soft bed (e3) and a deep bed at Γ = 3.5
  (e8). There the middle moves no more than the ball's gap (×1.00 and ×0.63), and the factor 1.29 is off by
  25–30%. The rule improves on law v8 only where the middle moves more than the bottom.

## 4. What this changes
- **Why law v8 fails at Γ = 2 for deep or soft beds.** The wall layer slips by a fixed share of how far the
  middle of the bed moves past the walls. Law v8 takes that distance to be the inelastic ball's gap. That is
  right when the bed moves as a block (stiff beds, Γ ≥ 2.5). At Γ = 2 a deep or soft bed does not move as a
  block: its middle swings up to 1.6 times the ball's gap while its bottom barely leaves the plate. The layer
  of grains that slips is about 2 d wide in every run; only the distance changes.
- **For the theory:** κ (the share of the slide that the wall layer follows) does not double. What changes is
  the slide itself. That keeps κ a single number. This takes the low-Γ failure off κ's account.
- **What is missing to predict it:** the middle's excursion from the settings. It grows with depth and
  softness at Γ = 2, and it can differ between seeds (0.68 against 0.95 d), so a bed can be in two states.
  A model of the bed as a soft column on the plate, with the long rest at low Γ, is the next step.
- The count of law v8's numbers derived from the contacts does not change (2 of 5).
