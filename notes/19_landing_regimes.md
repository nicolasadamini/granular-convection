# 19 — Give-back against depth: two ways of landing

Note 18 closed the flight half of the drift: lag = κ(μw)·g(Γ)·A. Everything that still depends on
depth and container size is in the landing's give-back E. The two-length rule (note 15) handled it
with ℓ = 23 d for "sharp" landings and 10 d for "spread" ones. Law v4p chose between them with a guess:
spread if H > 45 d. Its blind test (note 18 §5) held for the lag but missed where E was large.

This note measures E against depth on its own. Series `runs/depth`: 2D, W = 20, Γ = 3, ω = 2 (A = 0.75 d),
μw = 0.5, 500 cycles (long enough for E to be reproducible, note 18 §5), N = 200 … 1600 grains,
H = 10 … 78 d. Analysis: `analysis/depth.py` → `results/depth.json`.

## 1. The series

| H [d] | wall drift | lag | E | grains in bottom 1 d, mid-flight | floor load from phase | peak floor load |
|---|---|---|---|---|---|---|
| 10 | −0.077 | −0.280 | 0.87 | 0.02 | 40 | 8.6 |
| 15 | −0.112 | −0.399 | 0.84 | 0.01 | 40 | 9.7 |
| 20 | −0.159 | −0.458 | 0.74 | 0.02 | 40 | 10.6 |
| 29 | −0.223 | −0.519 | 0.57 | 0.07 | 40 | 9.6 |
| 33 | −0.271 | −0.522 | 0.45 | 0.05 | 40 | 8.6 |
| 36 | −0.301 | −0.539 | 0.39 | 0.05 | 40 | 7.8 |
| 41 | −0.379 | −0.524 | 0.21 | 0.70 | 37 | 5.9 |
| 44 | −0.405 | −0.498 | 0.10 | 1.14 | 35 | 4.8 |
| 58 | −0.433 | −0.507 | 0.08 | 1.75 | 34 | 3.8 |
| 78 | −0.466 | −0.536 | 0.04 | 2.62 | 33 | 3.4 |

Drift and lag in d per cycle (drift ± 0.005–0.016). "Floor load from phase" is the first of 48
phase bins where the floor carries more than half its cycle-mean load. The peak floor load is given
in units of that mean.

- **The lag stops growing at H ≈ 30.** It is −0.50 to −0.54 from H = 29 to 78. Shallower beds lag
  less (−0.28 at H = 10). Law v4 gives −0.44 for all of them.
- **The drift keeps growing, then levels off.** It goes from −0.08 at H = 10 to −0.47 at H = 78, and
  stops growing above H ≈ 45. Above that depth the bed keeps nearly all its lag (E ≤ 0.1).
- **E falls steadily, then drops faster between H = 36 and 44.** It falls slowly from 0.87 to 0.39 up
  to H = 36, then to 0.21 at H = 41 and 0.10 at H = 44. The change is a crossover over about 8 d,
  not a sudden switch.

## 2. What changes at the crossover: the bottom stops lifting off
Up to H = 36 the whole bed leaves the floor: in mid-flight the bottom 1 d holds 0.01–0.07 grains.
The floor takes the load back at once, at phase 40, with a sharp peak of 8–11 times its mean load.

From H = 41 on, the bottom never empties: 0.7 grains in the bottom 1 d at H = 41, rising to 2.6 at
H = 78. The floor starts taking load earlier (phase 33–37) and builds up slowly. Its peak falls to
3.4–5.9 times the mean. The bed meets the floor gradually instead of all at once. The overall
extent of the bed in flight (5–95% of the grains) grows by only ~1 d at every depth. So the change is
at the bottom of the bed: the bed does not swell as a whole.

So "sharp" and "spread" landings (note 15) are two ways the bed meets the floor, and depth moves the
bed from one to the other. At Γ = 3, ω = 2 and W = 20, the crossover is at H* ≈ 40 d.

## 3. E(z) keeps a fixed length, not a fixed shape
Each run is cut into eight height bands. E(z) collapses better on z (mean spread 0.14 between
runs) than on z/H (0.28). The give-back is anchored at the floor over a length that does not grow with
the bed. That is what the two-length rule assumes.

With the measured lag, the rule drift = L·(1 − ⟨exp(−z/ℓ)⟩ over 0.2H–0.8H) gives, as rule / measured:

| H | 10 | 15 | 20 | 29 | 33 | 36 | 41 | 44 | 58 | 78 |
|---|---|---|---|---|---|---|---|---|---|---|
| ℓ = 23 d | 0.71 | 0.96 | 0.98 | 1.06 | 0.96 | 0.95 | 0.78 | 0.73 | 0.81 | 0.90 |
| ℓ = 10 d | 1.40 | 1.80 | 1.74 | 1.71 | 1.49 | 1.44 | 1.15 | 1.05 | 1.07 | 1.10 |

ℓ = 23 d fits every bed that lifts off cleanly (H = 15–36, within 6%). ℓ = 10 d fits every bed whose
bottom stays down (H ≥ 44, within 10%). H = 41 sits between the two. The two lengths are really two
regimes, and the bottom's lift-off tells which one a run is in.

**Law v4p on this series:** ×1.11, 1.06, 0.93, 0.89, 0.80, 0.77, 0.65, 0.64, 0.92 and 0.89 of the
measured drift. Its worst misses, at H = 41 and 44, come from its switch at H > 45: the crossover is
nearer 40. I keep law v4p as it was tested blind. A switch at H = 40 is the change to test blind next.

## 4. What does not set the regime: H/A alone
A landing that spreads over a time ∝ H/(Aω) would make H/A the control parameter. Across all 2D runs
at μw = 0.5 (table printed by `depth.py`), H/A does set the bottom's lift-off at Γ = 3, ω = 2:
- H/A ≤ 48: clean lift-off;
- H/A ≥ 54: the bottom stays down.

But E does not follow H/A:
- **Small amplitude.** At ω = 3–6 the gap is below one grain (A = 0.08–0.33 d), so the bottom 1 d
  never empties (3–12 grains stay). Yet E = 0.29–0.60 at H = 29, and 0.86 in the blind run b_p3
  (Γ = 3.2, ω = 5, H = 19).
- **Narrow deep box.** The W = 10 box at H = 58 keeps its bottom down too, yet it gives back
  E = 0.43, against 0.00–0.14 at W = 14–30 (note 18 §4).

So a bottom that stays down goes with a small E only in a wide, deep bed at large amplitude. The
lift-off tells the regime along the depth series, but it is not the cause of E on its own.

## 5. What this changes
- The depth dependence of E is now measured, not guessed. It is a steady fall plus a crossover at
  H* ≈ 40 d (Γ = 3, ω = 2, W = 20), where the bottom stops lifting off. Above it the drift levels off
  at −0.43 to −0.47 d per cycle.
- E(z) is anchored at the floor with a fixed length in each regime (23 d and 10 d). This confirms the
  two-length rule along depth: within 10% on 8 of 10 runs once the right regime is picked. The two
  misses are the shallowest bed (H = 10) and the crossover run (H = 41).
- Still open: what sets H*, and why small amplitude and narrow boxes give back more even when the
  bottom stays down. The next tests would be a depth series at another ω and at another width.
