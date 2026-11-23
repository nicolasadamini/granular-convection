> Done with soft grains (kn ≤ 2e4). Note 04 shows these over-fluidise; read the conclusions here through note 04.

# 02 — First observations from the simulator

Simulator: `sim/dem.c` (2D soft disks, ±10% size spread, linear spring–dashpot normal force with
restitution e, Cundall–Strack tangential spring with Coulomb cap, rotation). Box shaken as
y = A sin ωt. Units d = g = 1. Base case: 1200 grains, W = 40, bed ≈ 31 d deep, Γ = 3, ω = 2
(A = 0.75 d), grain friction μ = 0.5, e = 0.8.

Measures (`analysis/lib.py`):
- **Ψ (roll flux)**: grains per cycle crossing the mid-height line downward in one wall layer
  (from net crossings between stroboscopic frames, phase 0 of each cycle). Robust to the
  sampling bias of position-binned velocities. Error bar = 10 time blocks.
- **u_c, u_w, δ**: mid-bed stroboscopic velocity at the centre and at the wall; δ is the
  distance from the wall where u_y changes sign (width of the downward layer).
- **Phase-resolved** wall force, wall normal force, slip velocities (`.phase` files).

## Result 1 — rolls exist only with walls, and wall friction sets their strength
| run | Ψ [grains/cycle] | u_c [d/cycle] | u_w | δ [d] |
|---|---|---|---|---|
| periodic (no walls) | 0.2 ± 0.3 | 0.04 | −0.06 | — |
| walls μw = 0 (floor also frictionless) | 1.1 ± 0.3 | 0.12 | −0.19 | 9 |
| walls μw = 0.5 | 2.9 ± 0.1 | 0.27 | −0.93 | 7 |
| walls μw = 1.0 | 3.1 ± 0.1 | 0.28 | −1.07 | 7 |

Without walls: no rolls (good null). With walls the classic pattern appears: up in the centre,
a downward layer ~7 d wide at each wall. Friction triples the flux, but saturates: μw = 1
barely beats 0.5. Frictionless walls still give weak rolls (separate mechanism, examined in 03).

## Result 2 — the cycle-averaged wall traction is a *couple*, not a support
Averaged over a cycle, the walls push the wall grains **down in the upper two-thirds** of the
bed and **up in the lowest third**; the two nearly cancel (net 0.2% of the bed weight). So the
walls carry almost no weight on average, yet they apply a strong height-dependent shear. A
tangential traction on a wall cannot be balanced by pressure, so it drives flow like a
lid-driven cavity: down at the wall where the traction points down. That matches the flow.

## Result 3 — where the down-drag comes from (phase maps, `results/phasemap_b_muw05.png`)
- Landing (phase ≈ 4.5–6): the bed falls relative to the box, a compaction front climbs from
  the floor. Walls push grains **up**, strongly only near the floor (y < 12): higher up the
  material is still loose and nearly stress-free when it slides; once the front passes it no
  longer slides.
- Lift-off (phase ≈ 0–1.6): the bed starts moving up relative to the box (expanding from the
  top down) while its middle is **still horizontally squeezed** from the impact. Walls drag
  grains **down**, strongly over y ≈ 5–25.
- So loading and unloading are not mirror images: sliding during loading happens in loose
  material (weak friction), sliding during unloading happens in stressed material (strong
  friction). This is the frictional stress hysteresis known in soil mechanics (horizontal stress
  stays locked in after unloading). Working hypothesis: **this asymmetry is the engine.**
- The mobilised wall friction |F_t/F_n| stays mostly below 0.5: contacts mostly stick or
  roll, which is why μw beyond ~0.5 changes little.

Next: causal test by switching wall friction on only in one sixth of the cycle at a time.
