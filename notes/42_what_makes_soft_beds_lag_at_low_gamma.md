# 42 — Soft deep beds at Γ = 2: the extra lag builds mostly in flight, and no simple mechanism explains it yet

Note 41 found that at Γ = 2, deep or soft beds (X ≥ 0.15) lag up to twice what law v8 says, and that the wall
layer starts sinking before the bed leaves the plate. This note asks what moves.

Code: `analysis/early_lag.py` → `results/early_lag.json` (predictions: `results/early_lag_predictions.json`,
ddf01ef). It reads the `.pstrobe` frames of 87 runs with μw ≥ 0.5 (gx40, the Γ = 3 sets, lagr2d).

## 1. What moves before takeoff (pre-registered test)
Box frame, displacement since phase 0 at 90°, for grains at 20–80% of the bed height:
- w: the wall grains;
- b: the whole band;
- bot: the bottom 10% of the bed.

| run | X | w | b | D = b − w | b − bot | outcome |
|---|---|---|---|---|---|---|
| stiff, Γ = 2, H = 29 (lagr2d sweep_s_G2) | 0.08 | +0.06 | +0.05 | −0.01 | −0.01 | |
| Γ = 2, H = 44 | 0.20 | +0.16 | +0.23 | 0.08 | +0.15 | none |
| Γ = 2, H = 66 | 0.29 | +0.01 | +0.06 | 0.05 | −0.01 | M_a |
| Γ = 2, H = 88 | 0.39 | +0.04 | +0.09 | 0.05 | +0.04 | none |

The three mechanisms written before the analysis:
- M_a: the bulk rises and the wall holds its layer;
- M_b: the wall layer slides down and the bulk stays;
- M_c: both sink, as the bed compacts.

Only the H = 66 bed matches one (M_a). In the other two, the wall layer rises too, just less than the bulk.
The common picture is that the bulk rises in the box before the bottom leaves, and the wall layer follows it
only partly. In the H = 44 bed the middle of the bed rises 0.15 d above its bottom (the bed stretches),
like the rebound seen in drop tests (note 38).

**The stretch does not explain the extra lag.** Over the 87 runs, the largest stretch before 90°
correlates with the lag in excess of law v8 at r = 0.19. Only the H = 44 bed stretches clearly.

## 2. The extra lag builds mostly in flight
- **Before takeoff:** by 90°, the soft Γ = 2 beds have 14–25% of their lag (0.05–0.08 of 0.34–0.37 d).
- **In flight:** from 135° to 250°, D_L falls 0.16–0.17 d in the soft beds and 0.08 d in the stiff one. Their
  gaps are about the same, 0.41–0.61 d against 0.52 d.

So per unit of gap, the wall layer of a soft deep bed slips about twice as much in flight. In law v8's
terms, its effective κ (the share of the wall's slide the wall layer follows) doubles.

**It is not that the flying bed comes apart.** The `.stress` file counts contacts per grain. In flight the
soft deep beds keep more contacts than the stiff one, 0.3–1.2 against 0.1–0.4 per grain. They stay more
connected in the air, not less.

## 3. What this changes
- **Note 41 is corrected.** It said a third of the extra lag is there by 90°; it is 14–25%.
- **The lead for the theory:** κ(μw) is one of law v8's unexplained constants, and these beds show it
  doubling with the bed's stiffness and depth at Γ = 2. What sets κ is how far the wall's drag reaches into
  the bed, and this is a case where it changes a lot. A bed that stays in contact in flight could pass the
  drag deeper, so a thicker layer follows the wall. That has not been tested yet.
- **Next test:** the profile of the vertical velocity across the width in flight (the `VW` and `VC`
  columns of the `.phase` file, and the grain frames). If the layer that follows the wall is thicker in soft
  deep beds, in proportion to the extra lag, the mechanism is found.
- The count of law v8's numbers derived from the contacts does not change.
