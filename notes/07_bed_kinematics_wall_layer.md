# 07 — Bed kinematics and a wall-layer model

Note 06 §8 left one problem: the drift law misses by ×2–5 at Γ ≤ 2 although N_f is right there. The
diagnosis was that the real bed is extended (it breathes) and does not move like the rigid
bouncing ball the law uses. The goal here was to replace the rigid ball by a model of the extended
bed. That part failed. What worked is a dynamic model of the wall layer itself, driven by the
**rigid** ball. It fixes Γ ≤ 2 without touching the kinematics, so note 06 §8 put the blame on the
wrong part.

All runs: `runs/stress` (q_*) and `runs/sweep` (s_*), 31 runs with wall friction.

## 1. Attempt A: a layered column of the bed (failed)
`sim/column.c` models half the box as two lanes of 1-d layers:
- a bulk lane with one-sided spring-dashpot contacts between layers and with the floor;
- a wall lane tied to the bulk by a Coulomb slider (μ_i·σxx) and to the wall by another (μw·N).

`analysis/column_compare.py` compares its cycle with a DEM run.
It does not reproduce the bed's motion with any setting tried:

| bulk-lane contact law | outcome vs q_ref (Γ = 3, ω = 2) |
|---|---|
| grain stiffness (kn = 5e5), restitution e = 0.8 | a granular gas: σ = 0 most of the time |
| grain stiffness, e = 0.02–0.4 | flight 0.3–0.9 vs 2.0, flight stress ≈ 0 vs 1.9, rebound Δq 0.02–0.2 vs 1.1 |
| plus a rate-independent "swelling" memory (contact keeps pushing while it reopens) | unstable, drift −5 to −220 d/cycle |
| soft bed modulus (stress per unit strain 100–3000) | the column rings: period doubling, no clean flight |

The wall lane alone is also wrong: with μw·Kn > μ_i·Kx it locks to the wall and drifts −1 to −4
d/cycle (DEM −0.26). It does reproduce the drift **threshold** (no drift for μw ≲ 0.2), as in the DEM.

What the DEM bed actually does (`breathing.py` on all stress runs):
- **The landing lasts ~90° of phase, whatever the frequency.** For every run at Γ ≥ 2.5 (ω = 1.4–4,
  depth 15–59 d, e = 0.8–0.95, μw = 0–0.5), the centre of mass hits hardest at 305–335° and leaves
  the floor at 35–62°. The rigid ball (Γ = 3) lands at 1° and leaves at 19.5°. The landing does not
  last a fixed time. It scales with the period, as rate independence requires (note 06 §4).
  - An inelastic ball held on the floor for a fixed time after each impact gives period doubling and
    cannot match it.
  - A compaction front ("snowplow") through the bed dilated in flight would give the right scaling,
    since all lengths ∝ A and all speeds ∝ Aω. I did not get it to work in the column.
- **"Flight" defined by the floor force is ill-defined at high Γ.** In 7 runs the floor force rises
  above 5% of the weight while the centre of mass is still rising. Grains at the bottom of the
  breathing bed reach the floor first. This is why the flight/landing split of note 06 §8 depended on
  the cut.
- In flight the bed responds like a material ~1000× softer than its grains. Its stress falls ~6× over
  ~120° of phase while its height grows by ~3%.

## 2. Attempt B: the wall layer as a driven oscillator (works at the ×1.7 level)
(Superseded in part by note 08: rolling cap on the wall friction, μ_c = 0.1, η_S = 2. The numbers below
are for the note-07 constants.)
`analysis/wall_layer.py`. A layer of mass m_L (per wall grain) lies between bulk and wall. Its lag
w = V_layer − V_bulk obeys

  m_L dw/dt = −|F_t|·tanh((V_bulk + w)/v0) + F_bond − η_S·√F_n·w

- **Wall friction opposes the layer's own sliding on the wall.** So friction cannot drag the layer
  past the wall's velocity. This is the essential ingredient. Driving the layer with the measured
  friction force as a fixed force ignores it, and over-predicts the Γ ≤ 2 drift 10–100×.
- **F_bond is an elastic-plastic bond to the bulk** (stiffness k, capped at μ_c·F_n): the static
  friction of the packing.
- **η_S·√F_n·w is the rate-dependent part of the packing's shear resistance.** Dense granular flow
  (μ(I) rheology) predicts this form: viscous, ∝ √pressure. Two simpler drags did worse:
  - a drag ∝ F_n made the drift independent of depth (×1.9 rms, deep beds ×0.3);
  - a constant drag cannot erase the lag at landing (×3.3, wrong signs).

Constants: m_L = 3 grains (the layer width measured in notes 04 and 06), μ_c = 0.2 (the wall-friction
threshold below which there are no rolls, note 05) and η_S = 1. k = 200 and v0 = 0.02 are numerical.
η_S = 1 was chosen on a coarse grid scored on all 31 runs. The two Γ = 3 reference runs alone pick
η_S ≈ 1.5, which gives the same picture: ×1.74 rms overall, ×1.71 at Γ ≤ 2, ×1.65 at Γ ≥ 3.5
(`wall_layer.py etaS=1.5`). Results move by at most ×0.1–0.2 rms for η_S between 0.5 and 2,
μ_c = 0.15–0.2 and m_L = 2–4.

Inputs, two ways:
- **measured:** the mid-bed bulk velocity, wall normal force and wall friction force through the
  cycle, from each DEM run;
- **predicted:** rigid inelastic bouncing ball for the bulk velocity in flight, at rest in contact.
  F_n = law v2 N_f(Γ, H) in flight, lithostatic κρgH/2·(1 − Γ sin φ) in contact, |F_t| = μw·F_n.
  No DEM data except the depth.

| drift prediction (31 runs) | all | Γ ≤ 2 (4 runs > 0.02) | Γ ≥ 3.5 | Γ = 3 variants |
|---|---|---|---|---|
| wall-layer model, predicted inputs | **×1.72**, mean ×1.09, 31/31 signs | **×1.63** | ×1.33 | ×1.84 |
| wall-layer model, measured inputs | ×1.69, 30/31 signs | ×1.78 | ×2.41 | ×1.55 |
| law v2 (rigid memory kernel, note 06) | ×1.75, 31/31 | ×3.82 (mean ×0.29) | ×1.24 | ×1.36 |

Γ = 1.2 and 1.3 (drift < 0.02, not in the scores): model 0.86× and 0.63×; law v2 0.17× and 0.13×.

![wall layer](../results/wall_layer.png)

## 3. What it means
- **Why law v2 misses at low Γ.** The law assumes the lag built at each instant of the flight
  survives until landing (the rigid memory kernel I_C), with c set at Γ = 3. In the wall-layer model
  the lag relaxes on a time m_L/(η_S√F_n), which depends on the pressure:
  - at low Γ the bed is lightly loaded in flight, so the memory is long and the full kernel applies;
  - at Γ = 3 it is loaded ~10× more, the memory is short, and the lag saturates at about
    friction/drag ∝ √F_n.

  A constant c calibrated at Γ = 3 therefore under-predicts low Γ. No change of kinematics is needed:
  the rigid ball is good enough below Γ ≈ 2, where the bed barely leaves the floor.
- **The landing is not a separate rule.** In the model, the lag is erased in contact by the bond and
  the drag under the large contact pressure. Almost all the drift is built in flight. Contact
  contributes < 3% of the drift in q_G1.5, q_G2, q_ref and q_G4.

## 4. What is still wrong
- **Wall friction.** The model's drift scales ~∝ μw: at μw = 0.25 it gives 0.16×, at μw = 1 it gives
  1.9×. The DEM saturates instead (rolling at the wall, note 05), which the model does not contain.
  The law, which has no μw at all, does better on these two runs.
- **Shallow bed (H = 15)** ×2.1–2.3, **high frequency (ω = 4)** ×2.1–2.4; the law also over-predicts
  these, less (×1.5).
- **The two ways of driving the model disagree at Γ ≥ 3.5.** Fed with the measured motion and forces
  it under-predicts ×0.43; fed with the rigid ball it is right (×0.78). Either the rigid ball
  compensates an error in the layer model, or averaging forces over the 20–80% height band before a
  nonlinear model is too crude there. Not resolved.
- The extended bed's motion (the phase-locked ~90° landing, the bottom reaching the floor first) is
  measured but not modelled. Nothing here needed it at the ×1.7 level, but a model at the 20% level
  probably will.
