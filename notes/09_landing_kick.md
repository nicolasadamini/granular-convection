# 09 — The landing kick is static friction

Note 08 left one puzzle. At every landing the walls push the mid-bed wall grains **down** hard
(signed wall force per wall grain −5 to −15 at 335°–15°; integrated, as large as the whole flight's
downward friction). Yet the average wall grain is still moving down relative to the wall at that
moment, so sliding friction should push it up. It also gets larger with grain rotation frozen
(note 08), so it is not released spin.

The force is recorded as the vertical force on the grain, positive up (`dem.c`, `wall_forces`).

## 1. Where it is
In `s_ref`, at heights 3, 8 and 14 d:
- The kick follows the impact pressure. The wall normal force reaches 100–300 per grain at
  335°–355° (vs ~2 in flight).
- Only 20–35% of the wall contacts slide; the rest stick.
- Its size is ~0.02–0.05 × F_n. With the tangential contact stiffness (0.29 kn), that is an elastic
  tangential displacement of only ~4×10⁻⁵ d.
- It is absent near the top (heights ≥ 20 d), where the bed is still falling.

So it is the static friction of a jammed, squeezed bed whose grains shift by tiny elastic amounts
against the walls. It is not sliding.

## 2. Causal test: switch wall friction off in a window
`runs/kick`, Γ = 3, ω = 2, μw = 0.5, same seed for all. `wph1/wph2` keep wall friction on only outside
the window.

| wall friction off during | drift [d/cycle] | wall impulse in 335°–15° |
|---|---|---|
| nothing (k_ref) | −0.203 ± 0.029 | −1.04 |
| the kick, 335°–15° (k_nokick) | −0.230 ± 0.017 | 0 |
| the impact before it, 290°–335° (k_noimp) | **−0.294 ± 0.008** | −1.47 |
| both, 290°–15° (k_noland) | −0.228 ± 0.012 | 0 |

- **The kick does not drive the drift.** Removing it, an impulse as large as the whole flight's,
  leaves the drift unchanged within error. The packing carries it: the wall layer does not slide
  relative to the bulk.
- **The lag is taken back during the impact itself (290°–335°).** The bulk is still decelerating then
  and part of the wall contacts slide, pushing the lagging layer back up. Without that friction the
  drift grows ×1.45. This matches the causal result of note 03: rolls get stronger without wall
  friction at landing.
- Removing both gives about the same as removing the kick alone. The two windows interact: without
  friction at impact, the kick's static force is not built either.

## 3. Consequence for the wall-layer model
The model treats wall friction as sliding friction. That holds in flight. On the floor most contacts
stick, so the measured wall force there cannot be used as a driving force. Three ways of feeding the
model the measured forces all fail (`wall_layer.py`, 37 runs):

| variant | treatment of the floor phase | result |
|---|---|---|
| meas_raw | measured \|F_t\|, direction from the layer's sliding | ×2.27; flips the kick, no drift at μw ≤ 0.25 |
| meas_in | measured signed force on the floor | all 37 signs right, but ×5 at Γ ≤ 2 (the walls carry weight statically during the long floor contact, and the model counts it) and ×0.44 at Γ ≥ 3.5 |
| meas_coul | Coulomb μ_eff·F_n with the measured F_n | wrong sign at high Γ: the impact pressure (100–300) erases far too much |

The version fed with predicted inputs (×1.61) works partly because its floor phase uses the resting
pressure κρgH/2·(1 − Γ sin φ), which is ~10× below the real impact pressure. That stands in for "most
contacts stick at impact". It is a compensation, not a model of the impact.

## 4. What would fix it
The wall layer's contact with the wall needs a state: sliding or stuck. A stuck contact holds the layer
to the wall (a constraint), and must not act as a prescribed force. The impact is then:
- a short phase where the layer is stopped by the wall before the bulk (note 06's +0.38·|ΔV_C| jump);
- followed by static holding while the bed is jammed.

That needs the fraction of sliding contacts through the impact, measured here (20–50%) but not
predicted. Not attempted.

(Note 10 measures the contact states directly: at landing the non-sliding contacts are grains rolling
down the wall or already at rest, holding nothing. A "no hold at landing" cap fixes the measured-input
signs.)
