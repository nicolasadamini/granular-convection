> Done with soft grains (kn ≤ 2e4). Note 04 shows these over-fluidise; read the conclusions here through note 04.

# 03 — Causal tests: which part of the cycle drives the rolls?

All runs: 1200 grains, W = 40, Γ = 3, ω = 2, μ = 0.5, e = 0.8, floor friction fixed at 0.5.
Ψ = grains per cycle in one roll (block error ≈ ±0.2–0.3).

## Wall properties
| walls | Ψ |
|---|---|
| none (periodic) | 0.2 ± 0.3 |
| frictionless, e_w = 0.8 | 1.1 ± 0.4 |
| frictionless, perfectly elastic (mirror-like) | 0.9 ± 0.2 |
| μw = 0.5, e_w = 0.8 (reference) | 2.7 ± 0.2 |
| μw = 0.5, perfectly elastic | 2.8 ± 0.3 |

- Wall *restitution* does not matter. Wall *friction* adds ~1.7 grains/cycle.
- A flat frictionless elastic wall still drives weak rolls (Ψ ≈ 1), unlike periodic boundaries.
  So a flat wall does something beyond friction: it changes packing and mobility next to it.
  Call this the "flat-wall" part Ψ₀ ≈ 1.

## Friction switched ON in only one sixth of the cycle (phase φ = ωt; box at y = A sin φ)
| window | Ψ |
|---|---|
| 0–60° (lift-off) | 1.6 ± 0.3 |
| 60–120° | 1.0 ± 0.3 |
| 120–180° | 1.2 ± 0.2 |
| 180–240° | 1.0 ± 0.3 |
| 240–300° (landing) | 1.1 ± 0.4 |
| 300–360° (compaction) | 1.1 ± 0.2 |

Only the lift-off window does anything alone, and the six increments add up to about half of
the full effect: the windows cooperate.

## Friction switched OFF in one sixth of the cycle (knock-out), reference Ψ = 2.68 ± 0.24
| removed window | Ψ | change |
|---|---|---|
| 0–60° (lift-off) | 1.66 ± 0.19 | **−1.0** |
| 60–120° | 2.20 ± 0.19 | −0.5 |
| 120–180° | 2.47 ± 0.10 | −0.2 |
| 180–240° | 2.65 ± 0.16 | 0 |
| 240–300° (landing) | 2.96 ± 0.23 | **+0.3** |
| 300–360° (late compaction) | 2.28 ± 0.18 | −0.4 |

- Friction during **lift-off** is the main engine; friction during late compaction and early
  flight helps; friction during **landing works against the rolls**.
- The cycle-averaged wall traction does **not** predict Ψ (e.g. removing the landing window makes
  the mean down-drag strongest and Ψ largest, but removing 60–120° barely changes the mean drag
  and still costs 0.5). What matters is *when* the push happens relative to the bed's state:
  a push given while the bed is about to fly keeps acting through the flight (relative
  velocities persist in free fall), a push given just before landing is cancelled at impact.

## Stiffness warning
Ψ depends on the contact stiffness kn (in units mg/d), at fixed everything else:

| kn | 5e3 | 1e4 | 2e4 | 5e4 | 1e5 | 2e5 |
|---|---|---|---|---|---|---|
| Ψ | 4.4 | 4.0 | 2.7 | 2.0 | 1.6 | 1.3 |

Real glass beads correspond to kn ~ 10⁶–10⁷ in these units. So part of the friction effect seen
at kn = 2e4 is a soft-grain effect (elastic unloading takes a finite time, during which the
wall drags the still-squeezed bed). With stiff grains the down-drag collapses into a short
pulse just after impact (`results/phasemap_k2e5.png`). Whether Ψ levels off for rigid grains
decides what the real-world mechanism is: runs at kn = 5e5, 1e6, 3e6 in progress.
