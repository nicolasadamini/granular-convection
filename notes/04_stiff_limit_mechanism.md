# 04 — The realistic (stiff-grain) limit and its mechanism

## Soft grains over-fluidise the bed
Ψ and the wall-layer drift fall as contact stiffness kn rises, then level off:

| kn [mg/d] | 5e3 | 1e4 | 2e4 | 5e4 | 1e5 | 2e5 | 5e5 | 1e6 |
|---|---|---|---|---|---|---|---|---|
| wall-layer drift u_wall [d/cycle] | −1.69 | −1.36 | −0.95 | −0.80 | −0.63 | −0.49 | **−0.247 ± 0.015** | **−0.256 ± 0.015** |
| same, frictionless walls | | | −0.19 | | | 0.00 ± 0.06 | | +0.02 ± 0.03 |
| same, no walls (periodic) | | | | | | −0.02 ± 0.06 | | |

(`u_wall` = mean displacement per cycle of the grains touching a side wall, mid-bed, relative to
all grains at the same heights.) Real glass beads (Hertz contacts, 2 mm, 15 Hz) have an effective
kn ≈ 10⁶–10⁷ in these units, so **kn ≥ 5e5 is the physical regime**; results there are converged.

What changes: soft beds (kn ≲ 2e5) ring elastically after each impact, are fully fluidised and
mix completely within ~100 cycles; the "flat-wall" rolls and the strong unloading drag of note 03
are artefacts of that. Stiff beds land as a block, stay nearly solid (tagged layers stay flat,
`results/fields_stiffness.png`), and convection lives in a **thin wall layer (1–2 grains) that
slides down ~0.25 d per cycle**, with a slow broad return flow up the middle. This is the
picture reported in experiments (thin boundary layer, slow centre), and it needs wall friction:
frictionless walls give zero drift in the stiff limit, as in experiments.

## Mechanism in the stiff limit: Coulomb drag in flight + memory erased at landing
Phase maps (`results/phasemap_k5e5.png`):
- During flight the wall layer is still pressed on the walls by a **residual horizontal
  stress** locked in the block by the previous impact (~1–2 mg per wall grain, roughly the same at
  all heights). The walls slide past the bed and friction is fully mobilised (|F_t/F_n| = μw).
- First half of flight: the bed rises relative to the box → friction pulls the wall layer down.
  Second half: the bed falls relative to the box → friction pushes it up.
- In free fall, velocity differences persist. So the wall layer's lag behind the bulk is the
  running integral of the friction acceleration. Measured lag vs that integral
  (`results/flight_budget.png`): same shape, no fitting (minimum at the apex, back up after);
  amplitude 1/3 of the single-grain prediction → the friction impulse is shared by ~3 grain
  columns (effective layer width δ_eff ≈ 3 d).
- Landing erases the relative velocity. The down-pull came first, so the lag is negative for the
  whole flight and the displacement it accumulates, −∫|w| dt, is not undone. A positive spike at
  impact (the wall layer is stopped a little before the bulk) recovers ~40–60% of it.

For a Coulomb drag of constant normal force N during a flight from φ₀ to φ_L:

  s_flight = −(μw N / m_eff) · I_C(Γ) / ω²,   I_C = ∫ (φ_L − φ) sign(u) dφ  (rigid bouncing-ball kinematics)

I_C depends only on Γ (`analysis/bball.py`): 0 at Γ = 1, 5.4 at 1.5, 9.0 at 2, 13.9 at 3,
17.5 at 4. Predictions to test in the sweep (`runs/sweep`): slip ∝ μw (until rolling saturates),
∝ 1/ω² at fixed Γ if N does not depend on ω, rising with Γ like I_C(Γ)·N(Γ), onset at Γ ≈ 1.
