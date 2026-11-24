# 24 — How much a sharp 3D landing gives back

Note 23 concluded that from H ≈ 20 d, a sharp 3D landing gives back about half the 2D cap. That
conclusion rested on a few runs: an old reference (d_ref) and runs near the crossover. This note
measures it directly. Series `runs/gb3d`: 3D slab (W = 20, Ly = 5), μw = 0.5, kn = 5e5, 300 cycles,
seed 17:
- Γ = 3 at ω = 1.5 (H = 12–30) and ω = 2 (H = 10–22);
- Γ = 2.5 at ω = 2 (H = 12–28).

All ten land sharp (X = 0.026–0.078). Analysis: `analysis/gb3d.py` → `results/gb3d_check.json`.

## 1. The pre-registered test was badly calibrated
Two forms of the cap were written in `results/gb3d_predictions.json` (ee3305e) before the runs. Both
were calibrated on d_ref alone:
- G_max = k3/H with k3 = 4.3 d², half the 2D value;
- G_max = c/H² with c = 121 d³.

| run | H | lag (law v4) | E measured | E, k3/H | E, c/H² |
|---|---|---|---|---|---|
| Γ = 3, ω = 1.5 | 12, 18, 24, 30 | −0.55 to −0.70 (−0.78) | 0.72, 0.54, 0.41, 0.21 | 0.41, 0.30, 0.23, 0.18 | 0.65, 0.42, 0.26, 0.17 |
| Γ = 3, ω = 2 | 10, 18, 22 | −0.26 to −0.41 (−0.44) | 0.95, 0.73, 0.57 | 0.63, 0.46, 0.40 | 0.84, 0.59, 0.47 |
| Γ = 2.5, ω = 2 | 12, 20, 28 | −0.21 to −0.30 (−0.29) | 1.00, 0.67, 0.36 | 0.69, 0.55, 0.45 | 0.85, 0.65, 0.45 |

c/H² is the closer of the two in 8 runs, k3/H in 1. But both give back too little in nearly every run.
**The 3D landings here give back more than d_ref did**, about as much as the 2D cap. So "half the 2D
cap" (note 23) was wrong. d_ref (k = 4.3 d² at H = 28) matches g3_w1.5_H30 (k = 4.4 at H = 30). It is
not typical of shallower beds.

## 2. The 2D cap works in 3D
The k that fits each run (G_max = k/H) is 8–10 d² at H = 12–18 and 4–7 d² at H = 22–30 (Γ = 3). The 2D line
gives 8.9. So in 3D k falls somewhat with depth, but the drift barely notices: in deeper beds the
give-back is a small share of the lag.

Law v6 unchanged (2D k, 3D crossover X* = 0.09), against the tracked wall drift:

| 3D runs | n | law v6 | c/H² cap (fitted on this series) | c/H² × min(1, A/0.75 d) |
|---|---|---|---|---|
| this series (gb3d) | 10 | median ×1.01, rms ×1.21 | ×1.07, ×1.26 | ×1.12, ×1.29 |
| sharp landings, all 3D | 23 | ×0.95, ×1.28 | ×0.97, ×1.34 | ×1.17, ×1.43 |
| all 3D (drift < −0.005) | 40 | ×0.98, ×1.42 | ×1.05, ×1.45 | ×1.13, ×1.49 |
| blind3 (note 23) | 6 | ×0.89, ×1.36 | ×0.84, ×1.42 | ×0.97, ×1.28 |

Neither alternative beats the 2D cap. **Law v6 holds in 3D with the 2D constants.** The one change is
the crossover, moved from X* = 0.10 to 0.09 after note 23's b3_5 (so the blind3 line above is partly
post-hoc).

## 3. What is left in 3D
Sorted by X, the law v6 errors in 3D fall into three groups:
- **Sharp landings far from the crossover (X < 0.065)**: ×0.85–1.24, plus one shallow bed at Γ = 2.5
  (×1.56, a bed that gives back 100%).
- **Sharp landings close to it (X = 0.065–0.085)** give back less than the cap: t_w3_H20 ×0.59, b3_6
  ×0.58 and c_w2 ×0.71. The give-back fades as the bed nears the crossover, rather than stopping at it.
  Note 19 saw the same in 2D (E falls from 0.87 to 0.39 before the crossover).
- **Spread landings at small amplitude** (cylinders at ω = 4–6): ×1.3–2.6 too fast. As in 2D (note 22
  §4), they give back more than ℓ = 10 d says. The 3D slab d_w4 is right (×1.03), so this may be a
  narrow-container effect.

## 4. What this changes
- Note 23's "3D sharp landings give back half the 2D cap" is withdrawn. They give back about what the
  2D cap says. k falls from ~9 to ~4–7 d² between H ≈ 15 and 30, which matters little for the drift.
- The 3D shortfall in note 23's blind test came from:
  - b3_5, a run just past the crossover, so the law gave it a sharp landing it did not have (X* 0.10 → 0.09);
  - two runs near the crossover (b3_1 and b3_6);
  - the cylinder depth mistake.
- **Law v6 in 3D (all 40 runs): median ×0.98, rms ×1.42.** In 2D (69 runs at kn ≥ 5e5): ×0.98,
  rms ×1.38. The remaining errors are the fade near the crossover and spread landings at small
  amplitude, both in the landing; and κ at low Γ and in stiff deep beds, in the flight.
