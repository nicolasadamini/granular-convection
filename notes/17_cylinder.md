# 17 — A cylinder, as in the experiments

Note 16 kept a periodic depth, so the rolls stayed 2D. Real experiments use a cylinder, with one
toroidal roll: down along the wall all around, up in the middle. `sim/dem3d.c` now has a cylinder
option `R=` (wall radius R, axis vertical, no periodic direction). The wall contact is the same as on
the slab walls (μw, e_w). The wall layer and the centre are measured by the distance to the wall
(`.strobe` x = distance to the wall). So `wall_drift`, `drift_budget` and the height bands run
unchanged.

`runs/cyl`: R = 8 (16 d across), N = 5900 (H ≈ 26), Γ = 3, ω = 4 unless stated. μw = μ = 0.5,
e = e_w = 0.8, 300 cycles averaged from cycle 60. Then one change at a time:
- depth: H = 13 and 39;
- radius: R = 5 and 11 at H ≈ 26;
- frequency: ω = 2 and 6 at Γ = 3;
- Γ = 2 at ω = 4. This has the same Aω as the ω = 6 run, so the same S.

Speeds are in units of √(gd): v = −(wall drift per cycle)·ω/2π. Analysis: `analysis/cylinder.py`
→ `results/cylinder.json`.

## 1. Against the experimental laws
| run | Γ | ω | R | H | S = (Aω)² | v ×10³ | Yamada fit ×10³ | v / Yamada | v/(Aω·H) ×10³ | law v2 ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| c_ref | 3 | 4 | 8 | 26 | 0.56 | 27.3 | 24.6 | **1.11** | 1.39 | 0.73 |
| c_H14 | 3 | 4 | 8 | 13 | 0.56 | 6.7 | 18.4 | 0.36 | 0.68 | 0.36 |
| c_H42 | 3 | 4 | 8 | 39 | 0.56 | 44.2 | 29.0 | 1.52 | 1.50 | 0.79 |
| c_R5 | 3 | 4 | 5 | 27 | 0.56 | 19.0 | 20.4 | 0.93 | 0.95 | 0.50 |
| c_R11 | 3 | 4 | 11 | 26 | 0.56 | 33.1 | 28.0 | 1.18 | 1.69 | 0.89 |
| c_w6 | 3 | 6 | 8 | 26 | 0.25 | 16.2 | 16.7 | 0.97 | 1.24 | 0.66 |
| c_G2w4 | 2 | 4 | 8 | 26 | 0.25 | 15.9 | 16.7 | 0.95 | 1.23 | 2.95 |
| c_w2 | 3 | 2 | 8 | 27 | 2.25 | 87.0 | 47.5 | 1.83 | 2.18 | 1.15 |

The Yamada & Katsuragi (2014) fit is v = 3.6×10⁻³ S^0.47 (√(RH)/d)^0.82. Law v2 ratio = measured /
law (2D constants).

- **The size is right with no tuning.** At the reference the cylinder rolls move at ×1.11 of Yamada
  & Katsuragi's fit. Six of the eight runs are within ×0.93–1.52, median ×1.04. The two misses are at
  the edges:
  - the shallow bed (×0.36);
  - ω = 2 (×1.83). Its S = 2.25 is above the S ≤ 1 their data cover.
- **The speed depends on Aω, not on Γ.** Γ = 2 at ω = 4 and Γ = 3 at ω = 6 have the same Aω. They
  move at the same speed: 15.9 and 16.2 ×10⁻³, and the same v/(Aω·H). This is Yamada's choice of
  S = (Aω)²/(gd) as the variable. Law v2 misses it (×2.95 against ×0.66), which is its known low-Γ
  miss (notes 07, 13, 16).
- **Frequency:** v ∝ S^0.64 from S = 0.25 to 0.56, and S^0.84 from 0.56 to 2.25. Yamada: S^0.47. The
  speed rises faster with the shaking speed than their fit.
- **Radius:** v ∝ R^0.77 from R = 5 to 8, and R^0.61 from 8 to 11. Yamada: R^0.41. A narrow cylinder
  is slower: see §2.
- **Depth is where the cylinder and Yamada's fit part.** v ∝ H^2.0 from H = 13 to 26, then H^1.2 from
  26 to 39. Yamada: H^0.41. Above H ≈ 26 it is close to Garcimartín's v ∝ H (v/(Aω·H) = 1.4–1.5).
  Below, the speed collapses. The 2D slab runs gave the same picture (∝ H, note 13).
- **The per-wall speed is the slab's.** v/(Aω·H) in the R = 8 cylinder is 1.39 at ω = 4, 1.24 at
  ω = 6 and 2.18 at ω = 2. The 2D slab runs at the same Γ, ω and depth give 1.2–1.4, 1.5 and 1.9
  (note 13). A curved wall all around does not change how fast the wall layer moves.

## 2. Why shallow and narrow beds are slow: the landing gives back more
Give-back by height (note 15) and the two-length rule. The rule uses the measured lag, `rest` and
ℓ = 23 or 10 d. It is compared with the wall − centre drift on 0.2H–0.8H, the quantity it was built for.

| run | E at the height bands, floor → top | ℓ fit [d] | `rest` | rule / measured |
|---|---|---|---|---|
| c_H14 (H = 13) | 0.99 0.97 0.95 0.96 0.90 0.84 | 67 | 0.25 | **4.3** |
| c_R5 (R = 5) | 0.90 0.79 0.71 0.63 0.53 0.39 | 28 | 0.40 | **2.0** |
| c_ref | 0.91 0.70 0.50 0.33 0.21 0.09 | 10 | 0.46 | 1.15 |
| c_R11 (R = 11) | 0.88 0.65 0.43 0.23 0.08 0.00 | 7 | 0.50 | 0.99 |
| c_H42 (H = 39) | 0.80 0.56 0.38 0.21 0.06 0.00 | 11 | 0.48 | 1.11 |
| c_w6 | – – 0.57 0.34 0.18 0.03 | 7 | 0.50 | 1.21 |
| c_G2w4 | – 0.72 0.61 0.55 0.51 0.48 | 43 | 0.29 | 0.98 |
| c_w2 | 0.78 0.51 0.37 0.28 0.24 0.18 | 16 | 0.21 | 0.63 |

- **The 2D two-length rule carries over to the cylinder.** Five of eight runs are within ×0.98–1.21,
  with no refit. The rule was found on 2D disks with flat walls.
- **It fails where the container is small.** In the shallow bed the landing gives back nearly all of
  the lag at every height (E = 0.84–0.99). In the narrow cylinder E is still 0.4 at the top. This is
  the narrow 2D box again (W = 10, ℓ = 76 d, rule ×1.59, note 15). So ℓ is not only set by how the
  bed lands: it also grows when the container is small.
- A reading of this, not tested further: the give-back is the roll turning the wall material inward
  (note 15). That turn needs room. When the bed is shallow or narrow, the turning region fills the
  whole container, so it reaches the top.
- This is what bends the depth and radius laws. In a shallow bed (H = 13) or a narrow one (R = 5),
  more of the lag is given back, and the roll slows faster than a power law. Yamada's single power law over √(RH) cannot
  show this cut-off. Measured over a wide range, a cut-off at small sizes plus a near-linear law above
  will read as a weaker exponent.

## 3. Wall − mean against wall − centre
In a slab the wall layer is ~10% of the grains, so the centre barely moves. In the R = 8 cylinder the
1-d shell is ~25%, so the centre rises at about a third of the wall speed. Two drifts therefore
differ:
- the experimental one: wall grains against all grains, as `wall_drift` computes it;
- the budget's one: wall against centre.

The second is larger: −0.057 against −0.043 at the reference. Section 1 uses the first and §2 the
second, each as it was defined before.

## 4. What this changes
- **The simulated rolls in a real geometry move at the measured speed.** In a cylinder at
  experimental Γ, S and size, with the 2D-calibrated contact law and no fitted parameter, the speed
  is ×0.93–1.18 of Yamada & Katsuragi's fit for R = 5–11 at H ≈ 26 and S ≤ 0.6.
- **The speed is set by the shaking speed Aω, not by Γ** (at Γ = 2–3). Law v2 needs a fix there.
- **The depth law is not a single power.** Below H ≈ 26 d (here about 1.6–3 R), the landing gives
  nearly everything back and the rolls almost stop. Above it, v ∝ H.
- **ℓ depends on the container's size**, not only on how the bed lands. This is now the open quantity.
  A model of ℓ must include H and R (or W).
