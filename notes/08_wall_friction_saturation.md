# 08 — Why the drift saturates with wall friction

In note 07 the wall-layer model got the dependence on wall friction μw wrong. It gave 0.16× the
drift at μw = 0.25 and 1.9× at μw = 1, because its drift grew roughly ∝ μw. In the simulations it
grows much more slowly above μw ≈ 0.5. Law v2 has no μw at all. This note maps the dependence,
finds the cause and puts it in the model.

New runs (`runs/mw`): Γ = 3, ω = 2, W = 20, 600 grains, kn = 5e5.
- m_*: μw = 0.15, 0.2, 0.35, 0.75 and 1.5, completing the sweep runs at 0.1, 0.25, 0.5 and 1.
- n_*: μw = 0.25, 0.5 and 1 with grain rotation frozen (moment of inertia × 10⁴).

## 1. What the simulations show
| μw | 0.1 | 0.15 | 0.2 | 0.25 | 0.35 | 0.5 | 0.75 | 1.0 | 1.5 |
|---|---|---|---|---|---|---|---|---|---|
| wall drift, tracked grains [d/cycle] | −0.016 | −0.026 | −0.085 | −0.20 | −0.12 | −0.26 | −0.31 | −0.37 | −0.46 |
| friction used in flight, \|F_t\|/F_n | 0.055 | 0.090 | 0.133 | 0.113 | 0.250 | 0.295 | 0.365 | 0.377 | 0.430 |
| wall contacts sliding in flight | 0.99 | 0.98 | 0.98 | 0.95 | 0.91 | 0.77 | 0.61 | 0.49 | 0.35 |
| wall normal force in flight | 1.24 | 1.35 | 1.24 | 1.15 | 1.43 | 1.79 | 1.96 | 1.97 | 2.03 |

- **The drift starts near μw ≈ 0.1–0.15, rises to μw ≈ 0.5, then grows slowly** (∝ μw^0.4 above 0.5).
  The μw = 0.25 run (from the original sweep) is an outlier above its neighbours. The note-05 threshold
  "~0.2" was read off only two points (0.1 and 0.25).
- **The friction actually used saturates near 0.45 × F_n while the fraction of sliding contacts falls.**
  Above μw ≈ 0.5 most wall grains no longer slide on the wall: they roll along it. A rolling grain
  passes on only as much wall friction as its neighbours can resist by turning it, whatever μw is.
- **The rolling is the cause.** With rotation frozen, at μw = 1, 88% of wall contacts slide (49% with
  rotation) and the friction used rises to 0.55 × F_n (0.38 with rotation). Grain friction barely
  matters (0.25 / 0.30 / 0.31 used at μ = 0.2 / 0.5 / 0.9, μw = 0.5).
- Side findings from the frozen-rotation runs:
  - The drift halves at every μw, because the bed itself changes: the wall normal force in flight
    drops from 1.8–2.0 to 0.6–0.8 and the flight shortens from ~2.0 to ~1.1. Grain rotation is part
    of the bed's breathing (note 06), not only of the wall contact.
  - Every run has a strong downward wall kick at the moment of landing (−0.07 to −1.0 per grain). It
    is *larger* without rotation, so it is not the release of grain spin, which I first suspected.
    Its origin is open.
- The wall normal force in flight also depends on μw: it is ~0.7× lower at μw ≤ 0.25 than at 0.5. Law v2
  N_f was fitted at μw = 0.5 and does not contain this.

## 2. The change to the wall-layer model
The usable wall friction is μ_eff(μw) = 0.744·tanh(μw/0.744): equal to μw for sliding contacts,
capped at 0.744 once the grains roll. This is the measured friction use
0.457·tanh(0.614·μw/0.457), normalised so that μ_eff = μw at small μw. The model is fed nominal
forces, and its other constants were set in those units.

Two constants also change:
- **μ_c = 0.1** (was 0.2): the bond between the wall layer and the bulk. It is set by where the drift
  starts in the new μw series.
- **η_S = 2** (was 1): the drag, set on the two Γ = 3 reference runs alone (they pick 2.0–2.2).

## 3. Result
`analysis/wall_layer.py` scores 37 runs, the m_* runs included (the frozen-rotation runs are not
scored, since the model has no input for them).

| drift prediction (37 runs) | all | Γ ≤ 2 | Γ ≥ 3.5 | Γ = 3 variants |
|---|---|---|---|---|
| wall-layer model, predicted inputs (note 08) | **×1.61**, 36/37 signs | ×1.74 | ×1.75 (mean 0.58) | **×1.59** (mean 1.01) |
| law v2 | ×1.90, 37/37 | ×3.82 | ×1.24 | ×1.69 |
| wall-layer model, measured inputs | ×2.27, 36/37 | ×2.11 | ×2.15 | ×2.37 |

- **Wall friction:** from μw = 0.35 to 1.5 the model is within 20% of the simulations (0.16 / 0.24 /
  0.34 / 0.39 / 0.44 vs 0.12–0.14 / 0.26–0.28 / 0.31 / 0.37–0.40 / 0.46–0.50). The onset between 0.1
  and 0.25 is gradual in both, but the model is ~2× low there. At μw = 0.1 its sign is wrong, though
  the drift itself is within error of zero.
- **Low Γ** stays fixed: Γ = 1.2–2 within ×1.7, against ×3.8 for law v2.
- **Losses:** with the larger drag, Γ ≥ 3.5 and deep beds are now under-predicted (×0.6–0.7, was
  ×0.8–0.9).

![wall layer](../results/wall_layer.png)

## 4. Still open
- The model fed with the **measured** motion and forces is worse (×2.3) than when fed with the rigid
  ball. It flips the landing kick, because it takes the friction's direction from the layer's sliding
  and the kick goes against it. So at low μw it gives no drift. A model that fits only with predicted
  inputs is partly compensating its own errors. The landing kick is the next thing to explain (done in note 09: it is static friction and does not
  drive the drift).
- The rolling cap (0.744) and the bond (0.1) are measured in these runs, not derived from grain
  properties. A torque balance on a wall grain should give the cap. It was not attempted.
- The μw dependence of the in-flight wall force (×0.7 below μw ≈ 0.25) is not in law v2.
