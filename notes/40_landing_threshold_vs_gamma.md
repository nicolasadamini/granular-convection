# 40 — The sharp/spread landing threshold depends on Γ (law v8 assumes it does not)

Law v8 calls a 2D landing spread when X = H·ω/√kn > 0.12, at every Γ. Note 22 measured that threshold only
at Γ = 3. Note 39 pointed out why it could change with Γ:
- an inelastic ball rests on the plate for 93° before the next takeoff at Γ = 2, 51° at Γ = 2.5 and 18° at
  Γ = 3;
- at lower Γ the bed lands while the plate is accelerating upward (about 1.8 g at Γ = 2).

Two hypotheses and a decision rule were committed before the runs (`results/gamma_threshold_predictions.json`,
533d2e4):
- **H0 (law v8):** X* = 0.12 at every Γ;
- **H1:** X* grows as Γ falls, to at least 0.2 at Γ = 2.5 and at least 0.3 at Γ = 2.

## 1. A classifier that does not depend on Γ
Note 22's classifier uses phase bins set for Γ = 3 (the floor load starting at bin ≥ 38 or ≤ 35). Here the
landing is classed by a duration: rise = the number of phase bins from the floor load first passing half
its cycle mean to its peak.
- sharp if rise ≤ 6;
- spread if rise ≥ 11;
- between otherwise.

On the 81 clear Γ = 3 landings of `results/landmap.json` (kn ≥ 5e5), it gives 3–6 for all 56 sharp runs and
11–19 for all 25 spread runs. It was set before the new runs.

## 2. Runs and results
`runs/gx40`: 2D, W = 20, ω = 2, μ = μw = 0.5, e = 0.8, 100 cycles (last 40 averaged), one seed each.
`analysis/gamma_threshold.py` → `results/gamma_threshold.json`. E is the give-back measured on the grains.
E_loc is the local law's band mean (note 34).

| Γ | kn | H | X | rise (bins) | floor peak | landing | E (E_loc) |
|---|---|---|---|---|---|---|---|
| 3 | 2e5 | 22.6 | 0.101 | 5 | ×7.8 | sharp | 0.32 (0.46) |
| 3 | 2e5 | 34.2 | 0.153 | 14 | ×5.2 | spread | 0.00 (0.36) |
| 2.5 | 2e5 | 22.2 | 0.099 | 3 | ×9.3 | sharp | 0.52 (0.51) |
| 2.5 | 2e5 | 33.3 | 0.149 | 6 | ×6.4 | sharp | 0.12 (0.41) |
| 2.5 | 2e5 | 44.7 | 0.200 | 10 | ×3.9 | between | 0.07 (0.35) |
| 2.5 | 2e5 | 66.4 | 0.297 | 12 | ×3.0 | spread | 0.00 (0.26) |
| 2.5 | 5e5 | 52.7 | 0.149 | 15 | ×4.5 | spread | 0.06 (0.31) |
| 2.5 | 5e5 | 69.8 | 0.197 | 11 | ×4.0 | spread | 0.00 (0.26) |
| 2 | 2e5 | 33.0 | 0.147 | 4 | ×7.8 | sharp | 0.27 (0.47) |
| 2 | 2e5 | 44.0 | 0.197 | 6 | ×5.0 | sharp | 0.20 (0.40) |
| 2 | 2e5 | 65.8 | 0.294 | 14 | ×2.9 | spread | 0.07 (0.31) |
| 2 | 2e5 | 87.6 | 0.392 | 13 | ×2.6 | spread | 0.08 (0.25) |

**The controls hold.** At Γ = 3 the soft beds switch between X = 0.10 and 0.15, as note 22 found for stiffer
ones.

**H0 fails at Γ = 2.** The beds at X = 0.15 and 0.20 land sharp. They also give back about half of what the
local law says, where Γ = 3 spread landings give back nothing. The Γ = 2 threshold lies between X = 0.20 and
0.29, at least 1.7 times law v8's 0.12.

**H1 fails too.**
- At Γ = 2 the threshold is below 0.29, not at or above 0.3 (a narrow miss).
- At Γ = 2.5 the outcome depends on more than X. With kn = 2e5 the bed lands sharp at X = 0.15 and between
  at 0.20, so the threshold is near 0.2, as H1 said. With kn = 5e5, the beds at the same X are 1.6 times
  deeper and land spread already at X = 0.15.

So at Γ = 2.5, X alone does not sort the landings: at equal X, the deeper, stiffer bed spreads first. At
Γ = 3, X sorted every run over kn = 5e3–5e6 (note 22). One seed per setting, so this needs checking before
it is relied on.

**The give-back already falls before the landing is classed spread.** At Γ = 2.5, X = 0.15, kn = 2e5 the
landing is sharp by the floor load, but E is 0.12, against 0.41 from the local law. The landing type and
the give-back are not the same switch.

## 3. What this changes
- **Law v8's landing rule is wrong away from Γ = 3.** At Γ = 2 it calls beds with X = 0.12–0.2 spread.
  They land sharp and give back about half of what the local law gives. (Correction, note 41: I first wrote
  that law v8 therefore makes their drift too large. Measured directly, their drift is larger than law v8's,
  up to ×2, because their lag is up to twice law v8's.) That concerns low-Γ, deep or soft beds, a small part
  of the settings the law covers. The direction
  (the threshold rises as Γ falls) is the one the rest-window argument gave, but neither hypothesis passed
  as written.
- **No derived constant comes out of it.** The threshold is a function of Γ, not one number, and at
  Γ = 2.5 it depends on more than X. The next steps:
  - check the Γ = 2.5 split with more seeds;
  - map X* at Γ = 2, 2.5 and 3 with two stiffnesses each;
  - then look for one variable that sorts all of them.
- The count of law v8's numbers derived from the contacts does not change.
