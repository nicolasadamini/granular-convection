# 06 — Where the in-flight wall stress comes from

Note 05 needed one fitted input: the wall normal force per wall grain during flight,
N_f ≈ 0.036·H·(Γ − 1.31) mg. This note replaces that fit with a mechanism, an exact momentum
identity, and a two-constant law calibrated on separate runs. All runs: stiff grains (kn = 5e5),
600 grains, W = 20, μ = μw = 0.5, e = 0.8, Γ = 3, ω = 2 unless noted (`runs/stress`, 200 cycles).

New instrumentation in `sim/dem.c` (`.stress` file, `analysis/stress.py`): contact stress tensor
σ_ab = (1/A) Σ f_a l_b (compression > 0), kinetic stress, granular temperature T, contacts per
grain, binned by phase × height × region (wall bands / centre / all).

## 1. What it is not
| hypothesis | test | verdict |
|---|---|---|
| wall friction builds it (Janssen arching) | frictionless walls: flight stress 1.64 vs 1.93 | no, it is a bulk property |
| granular-gas pressure P = ρT·f(ν) | P/(ρT) at equal packing fraction ranges 6 to 670 across runs | no collapse, not a gas |
| elastic energy stored by the impact | elastic energy ~0.006 per unit width vs re-expansion kinetic energy ~0.5 | 100× too small |
| quasi-static overburden ρ g_eff (H − y) | g_eff ≤ 0 in flight, yet σ ≈ 2 at mid-bed | no |

Measured facts it must explain (`analysis/breathing.py`, `results/breathing.json`):
- in flight σxx ≈ 1.1·σyy (nearly isotropic), uniform across the width; N_f = κ·σ_fl with
  κ = 1.13 (median of 15 runs, 0.97–1.49);
- the cycle-averaged vertical stress at mid-bed equals the overburden ρ g (H − y), as momentum
  balance requires (within 7%; 19% in the narrow W = 10 box, where the walls carry weight), and
  2–8% of that impulse is carried during flight;
- the flight stress is ∝ H (15–59 d) and **independent of ω for ω = 2–4** at fixed Γ (1.93, 1.93,
  2.03), although impact speed and flight time drop 2.7× and 3.3×.

## 2. Mechanism: the bed breathes
Velocity profiles through the cycle (q_ref, `breathing.py` on `runs/stress/q_ref`):
1. **Impact** (~320–345°): the floor stops the bottom, the top keeps falling. The bed compacts with
   top-to-bottom closing speed q_min ≈ −v_imp (measured q_min/v_imp = 0.8–1.4 over all runs).
   Stress at mid-bed peaks at ~125 mg/d.
2. **Contact**: the compaction slows down but is not finished when the bed leaves the floor
   (q = −0.4 at lift-off, ~45°, much later than the rigid-ball lift-off at 19°).
3. **Flight**: no floor and uniform gravity, so the only thing that can change the bed's internal
   velocity profile is its own stress. The compressed bed pushes its top up and its bottom down:
   the compaction reverses into a uniform re-expansion (q goes from −0.4 to +0.7, then stays
   constant once the stress has relaxed). **The in-flight stress is the force of that rebound.**
   Its gradient balances the relative accelerations of the layers at every phase (checked
   bin by bin: dσyy/dy = −ρ(a − a_com)).
4. **Landing** the next time, the bed is 2–3% expanded and the cycle repeats.

The energy for the rebound comes from the agitation left by the impact (T falls from 0.11 to 0.03
during flight; that is 4× the re-expansion kinetic energy), passed on through enduring frictional
contacts, not through free collisions.

## 3. The exact identity
Let q = ε̇·H be the top-to-bottom relative speed (mass-weighted linear fit of v_y(y) about the
centre of mass). In flight, d/dt(ρ H² q / 12) = ∫σyy dy exactly (virial with free surfaces and
uniform gravity). With the parabolic stress profile this implies

  **σ_fl (mid-bed, flight-averaged) = ρ H Δq / (8 t_fl)**,  Δq = q(landing) − q(lift-off).

Checked on all 15 stress runs: predicted/measured = 0.9–1.36, median 1.13. The integrated form
∫∫σyy = Δ(ρH²q/12) holds to 2–20%. This identity is where **N_f ∝ H** comes from: Δq is a
velocity set by the impact (independent of depth: Δq = 1.13 / 0.91 / 0.61 for H = 29 / 15 / 59),
so the stress needed to produce it over a bed of depth H grows like H.

## 4. Why it depends on Γ only: rate independence
Stiff frictional grains have no stress scale of their own except ρgH. If the bed responds only
to the history of the effective gravity g(1 − Γ sin φ) (rate independent), stresses scale as
ρ g H · F(Γ), velocities as g/ω, and accelerations as g. Then Δq ∝ g/ω and t_fl ∝ 1/ω cancel in the
identity. Observed for ω = 2, 3, 4 (σ_fl/(ρgH) = 0.063, 0.063, 0.067). It fails by 30% at
ω = 1.4 (0.043; sweep N_f also 1.34 vs 1.79): at large amplitude (1.5 d) the impact transient
(decay time ≈ 0.15 √(d/g), the only material time seen) is a smaller fraction of the cycle.

## 5. The Γ dependence: an impact-locked state erased by quasi-static loading
| Γ | 1.5 | 2 | 2.5 | 3 | 3.5 | 4 |
|---|---|---|---|---|---|---|
| σ_fl / (ρ g H) | 0.0025 | 0.016 | 0.034 | 0.063 | 0.067 | 0.069 |
| breathing restitution R = Δq / v_imp | 0.04 | 0.18 | 0.34 | 0.52 | 0.41 | 0.46 |

It rises steeply and **saturates above Γ ≈ 3.3**. A straight line in Γ cannot do that. The
saturation point is where the rigid inelastic bouncing ball stops having a contact phase: it lands
when the floor is already accelerating down faster than g and relaunches at once. Below it, after
the impact the floor still carries the bed quasi-statically for a while and delivers a share
J_qs(Γ) = 1 − u_land(Γ)/(2π) of the cycle's weight impulse (0.71 at Γ = 1.5, 0.39 at 2, 0.16 at 2.5,
0.02 at 3, 0 above 3.3; `bball.py`, no parameters). While the bed sits on the floor its internal
compaction motion drains into the floor instead of rebounding. Model:

  **F(Γ) = F∞ · exp(−J_qs(Γ) / j)**,  F∞ = 0.068, j = 0.25

with both constants fitted on the five ω = 2 stress runs Γ = 2–4 (`analysis/scaling2.py`).
F∞ has a meaning: with no contact phase the impact delivers the whole weight impulse
(v_imp = gT) and flight lasts ~T, so the identity gives F∞ = R∞/8, i.e. a breathing restitution
R∞ ≈ 0.55 (measured R = 0.41–0.52 at Γ ≥ 3). j (a quarter of the weight impulse drains one e-fold
of the breathing) is not derived.

  **N_f = κ ρ g H F(Γ) = 0.080 · (H/d) · exp(−J_qs(Γ)/0.25) mg**  (κ = 1.13, ρ = 1.05 m/d²)

## 6. Tests (none of these runs were used for the constants)
- **Γ = 1.5, predicted before the run finished**: F = 0.0039 predicted, 0.0025 measured;
  N_f 0.13 predicted vs 0.12 measured (old linear law: 0.20).
- **Sweep N_f** (`runs/sweep`, 15 runs with μw ≥ 0.25): rms factor 1.33, worst 1.97 (μw = 0.25).
  The old law, fitted on the sweep itself, did 1.38 / 2.39. Better at Γ = 4 and 5 (2.48, 2.57 vs
  measured 2.63, 2.47; old 2.96, 4.21) and at Γ = 1.5.
- **Drift law** u_wall = −c N_f I_C(Γ) g/ω² with this N_f (c = 0.035 from the reference run): inside
  the validity domain of note 05, rms factor 1.23, worst 1.44 (unchanged, those runs are all
  Γ = 3). Γ = 4 now within 10% (old 0.76), Γ = 5 0.74 (old 0.37). At Γ = 2 and 1.5 the drift is
  under-predicted (×1.85, ×5). This comes from the flight-memory kinematics, not from N_f: with the
  measured N_f the drift kernel alone is off by ×1.25 and ×6.6 there.
- **Onset** (`q_G1.2`, `q_G1.3`, run after the law was fixed): the old Γ₀ = 1.31 was an artefact
  of the straight line. Drift at Γ = 1.2 / 1.3 / 1.5 / 2: −0.004 / −0.012 / −0.033 / −0.063 d per
  cycle. It is weak but nonzero below 1.31 and fades smoothly; there is no threshold. Measured N_f
  there is 0.03 / 0.02 mg against 0.06 / 0.08 predicted: the model is 2–4× high in this corner,
  where the bed barely leaves the floor (breathing restitution R ≈ 0.01).

## 7. What is still not derived
- j = 0.25 (how fast quasi-static floor loading drains the breathing) and F∞ (equivalently the
  breathing restitution R∞ ≈ 0.5). They are measured on runs separate from the tests, but they
  come from the simulation, not from grain properties.
- κ = N_f/σ ≈ 1.1 (near-isotropic flight stress; wall grains carry slightly more).
- The ω = 1.4 deficit (30%) and the scatter at fixed Γ = 3 between runs (±20%, e.g. H = 15 gives
  0.041 instead of 0.063): the impact transient and the definition of "flight" (floor force < 5%
  of the weight; moving the threshold from 1% to 20% changes N_f by up to 30%).
- Everything is 2D, one packing, μ = 0.5.

## 8. Why the drift law still misses at low Γ (and what is left to derive)
With N_f now right at every Γ, the drift law still misses by ×1.85 at Γ = 2 and ×5 at Γ = 1.5, and by
0.74 at Γ = 5. Splitting each run's drift into the lag built in flight and what the landing does to
it (`analysis/drift_split.py`, mid-bed wall layer vs centre, phase-resolved) locates the error:

1. **The flight memory itself holds everywhere.** The lag built in flight is 0.23–0.57× (mostly
   ~1/3) the memory integral of the *measured* wall friction over the *real* flight: a 2–4-grain
   layer shares the friction impulse, as in note 04. Relative to the reference run the factor is
   1.5–2.4× at Γ ≤ 1.5 and 0.75–1.25× elsewhere.
2. **Constant force vs the decaying one is not it.** The wall force does fall ~7× from the rising
   to the falling half of the flight (the rebound stress relaxes), but in the rigid kernel the
   falling half only weighs ~10%. Using the measured force shape changes little.
3. **The kinematics are the problem.** The real bed is extended (it breathes), so it leaves the
   floor late and touches down early. Its friction memory relative to the rigid ball's
   μw·N_f·I_C(Γ) is 1.0 / 0.84 / 0.80 / 0.61 / 0.44 / 0.26 / 0.17 at Γ = 1.3 / 1.5 / 2 / 2.5 / 3 / 3.5 / 4
   (and 0.56 / 0.17 / 0.16 at ω = 1.4 / 3 / 4). The law calibrates this factor once, at Γ = 3,
   ω = 2.
4. **What landing does is not a constant.** It gives back 35–60% of the flight lag at Γ = 2–3 (78% for the shallow bed), but
   nothing or less than nothing (−0.3 to −1.3) at Γ ≤ 1.5, at Γ ≥ 3.5, and for deep beds. The split
   between "flight" and "landing" depends on where one cuts (floor force < 5% of the weight), so only
   the product of points 3 and 4 is robust. Relative to the reference run it is 4.3 / 1.7 / 1.2 /
   0.8 / 0.6 at Γ = 1.5 / 2 / 2.5 / 4 / 5. Together with the layer factor and the N_f error, that
   accounts for the law's misses.

So the stress part is done to the level of section 7, and the open problem has moved: **the
kinematics of an extended, breathing bed** (when its bottom leaves and touches the floor, and how
much of the wall layer's lag the spread-out landing erases) replaces the rigid bouncing ball. That
is what would be needed to fix Γ ≤ 2, Γ ≥ 4 and small amplitude.

Side result: with frictionless walls (`q_mw0`, W = 20, Γ = 3) the wall layer drifts slightly
**up** (+0.067 ± 0.012 d/cycle). Earlier stiff runs with frictionless walls (W = 40) gave
0.00 ± 0.06 and +0.02 ± 0.03, so "zero" was within error there. A frictionless flat wall gives a
weak reversed roll, about 4× slower than the frictional one and of opposite sign. Not explained.
