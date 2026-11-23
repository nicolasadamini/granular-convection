# 10 — Wall contacts: rolling in flight, no hold at landing

Notes 08–09 left the wall-layer model working only when fed the rigid bouncing ball. Fed the forces
measured in the simulations, it got wrong signs or factors of 2–5. This note:
- tries a finer model of the wall region (rows across the half-width with stick-slip at the wall);
- finds why measured forces mislead every such model at landing;
- adds a new simulator diagnostic that separates stuck and sliding wall contacts.

## 1. A shear band across the half-width (no gain)
`analysis/shear_band.py`. It replaces the single 3-grain layer by n = 10 one-grain rows from the wall
to the centre, with the centre moving with the bulk.
- Between rows: an elastic-plastic bond capped at μ_c·F_n, plus a drag η_S·√F_n·Δu.
- At the wall: a Cundall–Strack contact capped at μ_eff(μw)·F_n. A row can stick to the wall or
  slide on it.

| drift prediction (37 runs) | rms factor | mean | signs |
|---|---|---|---|
| shear band, predicted inputs, μ_c = 0.1 | ×2.57 | ×1.51 | 37/37 |
| shear band, predicted inputs, μ_c = 0.3 | ×2.28 | ×0.53 | 33/37 |
| shear band, measured inputs | ×1.9–3.8 | | **5–6/37** |
| wall-layer model (note 08), predicted inputs | **×1.61** | ×1.01 | 36/37 |

Making the layer's width emerge did not help. With measured inputs it is worse than the single
layer: at landing it lets the wall grab the wall rows (pressure 100–600 per contact) while the
measured bulk is still falling at −1 to −2 d/time. The wall rows are held by the wall and the whole
band shears upward relative to the bulk, giving a large positive (wrong-sign) drift.

## 2. What the measured landing really is
The phase-averaged data at landing say "huge wall pressure, bulk still falling fast, almost no wall
friction" (|F_t|/(μw F_n) = 0.02–0.2 from 320° to 15°). A sliding contact cannot do that. A new
output of `sim/dem.c` (`.wallc`, read by `analysis/wall_contacts.py`) splits wall contacts by state
and records each grain's velocity and spin. `runs/wallc`: Γ = 3 (μw = 0.5, 0.15, and 0.5 with
rotation frozen) and Γ = 4 (μw = 0.5), 200 cycles each.

**In flight (Γ = 3, μw = 0.5):**
- **While the bed rises,** 20–30% of wall contacts **roll** up the wall. The contact does not slip,
  but the grain moves up at 0.5–0.9 d/time and spins. They carry 35–50% of the wall pressure and
  pass on only ~0.45 of μw·F_n. The others slide with full friction.
- **While it falls back,** before landing, almost all contacts slide (3–10% stuck), at full friction.
- At μw = 0.15 almost nothing rolls (1–5%). With rotation frozen, stuck contacts are really at rest
  (V ≈ 0). This is the rolling of note 08, now seen contact by contact, and only in the rising half.

**At landing (300°–20°):**
- **50–85% of the wall pressure sits on contacts that do not slide.** At Γ = 3, μw = 0.5 these
  grains first roll down the wall (V = −0.6 to −0.3), then stop. At Γ = 4, and at μw = 0.15, they are
  already at rest (V ≈ 0) while the band-averaged bulk is still falling at −1.5 to −2.3.
- The friction on them is small and of either sign (±0.1 μw F_n): static, as note 09 found for the
  landing kick.
- So **one averaged phase bin mixes two populations**: grains that have already landed (pressed very
  hard, at rest, holding nothing) and grains still falling (lightly pressed, sliding). Contact
  averages are dominated by the first, the bulk velocity by the second.
- Splitting by height (1-d bins) does not separate them. The stop sweeps up the bed within about one
  phase bin (7.5°), and its timing varies from cycle to cycle.

This is why every model fed the measured, averaged landing (notes 07–09 and §1) fails. The product
"pressure × sliding direction" it computes never happens on any one grain.

## 3. Fix: the wall holds nothing at landing
In the measured inputs, cap the wall friction at 0.05·F_n wherever the wall pressure exceeds 8 per
wall grain (the landing). Elsewhere it is μ_eff·F_n as before (`shear_band.landing_cap`).

| measured inputs (37 runs) | rms factor | mean | signs |
|---|---|---|---|
| wall-layer model, Coulomb μ_eff·F_n (note 09) | ×2.62 | ×0.58 | 24/37 |
| wall-layer model, + landing cap | ×2.32 | ×1.10 | **37/37** |
| shear band, + landing cap (μ_c = 0.1) | ×2.21 | ×1.58 | 32/37 |
| shear band, + landing cap (μ_c = 0.3) | ×1.74 | ×0.82 | 31/37 |

With the landing treated as "no hold", the measured-input wall-layer model gets every sign right.
Its mean factor is 1.10, consistent with the predicted-input version. The scatter is still ×2.3,
against ×1.6 with the rigid ball.

## 4. What this settles and what it does not
- **Settled:** the rigid-ball inputs worked because their landing has no impact pressure. The wall
  then holds the layer only weakly, which is what the real landing does for a different reason:
  rolling and already-landed grains. It is not a compensation for a missing sliding/stuck model, as
  note 09 feared. It is the right physics in a crude form.
- **The landing catch-up is not friction.** The wall layer catches up a third of its flight lag at
  landing (s_ref: −0.42 built in flight, +0.14 back at 320°–360°) while the wall friction pushes it
  *down* (impulse −0.62). The stop reaches the wall grains 7–15° before the centre grains near the
  floor. This does not happen with frictionless walls, and is ~0 with rotation frozen. Its cause is
  inside the bed. Not modelled.
- **Rolling in the rising half** gives an up/down asymmetry inside the flight, with full friction
  falling and ~70% of it rising. The models use the same μ_eff both ways. Putting the asymmetry in
  needs a rule for when wall grains roll, which these four runs do not give.
- The per-contact pressures (25–60 per contact in flight vs ~2 per wall grain) show that wall
  contacts are brief and intermittent at this stiffness. The model's "wall pressure" is a time
  average over rattling contacts.

The wall-layer model with predicted inputs (×1.61) stays the main result.
