# 12 — Checking against experiments

Until now every comparison with experiments was from memory (FINDINGS §5). For this note I read three
experimental papers:
- the abstract and HTML text of each paper, through a fetching agent;
- no figures, so only numbers stated in the text are used;
- two PDFs could not be decoded, and their content is not used.

The papers:
- **Garcimartín, Maza, Ilquimiche, Zuriguel 2002**, Phys. Rev. E 65, 031303 ("Convective motion in a
  vibrated granular layer", [arXiv cond-mat/0102015](https://arxiv.org/abs/cond-mat/0102015)).
  0.5 mm glass beads, cylinder 52 mm wide, polycarbonate wall, f = 110 Hz, Γ = 0.5–7, depth 20–70 d.
- **Pastor, Maza, Zuriguel, Garcimartín, Boudet 2007**, Physica D 232, 128 ("Time resolved particle
  dynamics in granular convection", [arXiv cond-mat/0402040](https://arxiv.org/abs/cond-mat/0402040)).
  Same beads and box, f = 110 Hz, Γ ≈ 1–6, depth 33 and 100 d.
- **Yamada & Katsuragi 2014**, Planet. Space Sci. ("Scaling of convective velocity in a vertically
  vibrated granular bed", [arXiv 1404.0136](https://arxiv.org/abs/1404.0136)). Glass beads 0.4–2 mm,
  plexiglass cylinders of radius 16.5–75 mm, bed 20–110 mm, f = 10–300 Hz, Γ = 2–6.

All three are 3D cylinders with smooth walls, and all three see grains rise in the middle and fall
along the wall (a toroidal roll). My runs are 2D disks between flat walls.

## 1. The mechanism: wall friction acts during the flight
Pastor et al. tracked single grains next to the wall through the cycle:
- They take off when the inelastic bouncing ball does, but **land lower than free flight would
  bring them**.
- Fitting their trajectories needs a downward acceleration of 11.9–12.8 m/s² during the flight,
  against 10.6 m/s² for the layer as a whole.
- The authors attribute the difference to friction with the wall during the flight. A damping
  proportional to the grain–wall relative velocity improves the fit.
- Take-off is unaffected, since the relative velocity is zero there.

This is the friction ratchet of notes 04–06, seen in a real 3D experiment: the wall layer is held
back while the block flies, and ends each flight lower. It does not settle the details. Their
analysis does not separate the rising and falling halves of the flight, nor what the landing gives
back (note 11).

## 2. The form of the law: v ∝ H · Aω · f(Γ)
Garcimartín et al. 2002:
- The wall velocity v grows with Γ, almost linearly near onset, without a sharp threshold (they call
  it an imperfect transcritical bifurcation) and without hysteresis.
- **v divided by the wall's velocity amplitude Aω and by the layer depth H collapses all depths onto
  one curve, which rises with Γ and then saturates.**

Law v2 predicts this form. The slip per cycle is ∝ N_f·I_C·g/ω², with N_f ∝ H·F(Γ). The speed is
slip × ω/2π ∝ H·(Γg/ω)·F(Γ)·I_C(Γ)/Γ = H·Aω·f(Γ). In my runs (`results/drift_budget.json`, μw = 0.5):

| | v/(Aω·H) ×10³ |
|---|---|
| Γ = 1.5 / 2 / 2.5 / 3 / 3.5 / 4 / 5 | 0.5 / 0.8–0.9 / 1.5–1.8 / 1.4–2.0 / 2.7 / 2.3 / 1.7 |
| Γ = 3: H = 15 / 29 / 59 | 1.2–1.3 / 1.4–2.0 / 1.7 |
| Γ = 3: ω = 1.4 / 2 / 3 / 4 | 2.1–2.2 / 1.4–2.0 / 1.4–2.1 / 1.2–1.3 |

- **Depth and frequency collapse within ~30%,** as in their experiment.
- The Γ curve rises and then saturates near Γ ≈ 3.5, also as theirs does. It peaks around Γ = 3.5–4
  and falls slightly at Γ = 5 (period doubling).
- Their saturation appears at a Γ I could not read without the figures.

## 3. The size: Yamada & Katsuragi's fit
They fit v/√(gd) = 3.6×10⁻³ · S^0.47 · L^0.82, with S = (Aω)²/(gd) and L = √(RH)/d (R = cylinder
radius). Γ alone does not collapse their data; S does. With L = √((W/2)·H) for my 2D box and no
tuning:
- at Γ = 2–5 (μw = 0.5, 23 runs), my wall-layer speed is **×0.6 to ×2.3 of their law, median ×1.5**;
- below Γ = 2 mine is much slower (×0.4 at Γ = 1.5, ×0.08 at 1.2), but their data start at Γ = 2.

Agreements:
- At fixed Γ both give v ∝ Aω, i.e. ∝ 1/ω. Theirs: (Aω)^0.94. Mine: ∝ 1/ω while A ≳ 0.4 d.
- Both give v ∝ g at fixed Γ and f (theirs g^0.97).
- The size of v agrees within a factor ~2. That is not a given for a 2D disk simulation compared
  with 3D beads.

Disagreements:
- **Γ dependence at fixed ω.** Mine rises ×6 from Γ = 2 to 3.5 (×2.5 in v/(Aω·H)). Their fit gives
  ×1.7 (∝ Aω ∝ Γ). Garcimartín's curve also rises then saturates, closer to mine. The two experiments
  are not in the same regime: Yamada's S = 0.01–1 means amplitudes of ~1 d or less, where my own law
  already fails (FINDINGS §5, small amplitude).
- **Depth.** Garcimartín: v ∝ H (20–70 d). Yamada: v ∝ (RH)^0.41, while also reporting v nearly
  independent of R/H at fixed Γ and f. Mine: ∝ H for 15–59 d. My W = 10/20/40 runs depend on width
  differently from √(RH): halving the width at H = 59 slows the wall layer ×0.6.
- Yamada's wall is plexiglass, Garcimartín's polycarbonate. Neither gives a wall friction
  coefficient, so the friction dependence (note 08) cannot be compared.

## 4. Onset
Garcimartín: v grows almost linearly from a smooth, imperfect onset, without hysteresis. My runs:
no sharp onset, the drift fading smoothly to Γ ≈ 1.2 (FINDINGS §3). These agree qualitatively. I
have no number for their onset Γ from the text.

## 5. What this changes
- The mechanism (wall friction during the flight) has direct experimental support (Pastor et al.).
- The law's form v ∝ H·Aω·f(Γ), with f rising and then saturating, is what Garcimartín et al.
  measured. My 2D runs reproduce their depth and frequency collapse.
- The size is within ×2 of a 3D fit over Γ = 2–5. The Γ dependence below Γ ≈ 3 is steeper in my
  runs than in Yamada's fit. Whether that is 2D vs 3D, the large amplitudes I use, or wall material
  is not known.
- Not checked: Knight et al. 1993 and Ehrichs et al. 1995 (exponential decay of the speed with depth
  below the surface; thin wall layer). I could not get their text. In my runs the wall-layer speed
  also grows toward the surface: in s_ref, −0.17 d/cycle at 5 d above the floor and −0.36 at 22 d.
