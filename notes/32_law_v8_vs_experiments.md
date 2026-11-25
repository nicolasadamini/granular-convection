# 32 — Law v8 against real experiments

Every test of law v8 so far was against my own simulations. This note puts it against two published 3D
experiments, with nothing tuned. Both papers were read in full text through a fetching agent. Figures were
not read, so only numbers stated in the text are used.

- **Yamada & Katsuragi 2014** ([arXiv 1404.0136](https://arxiv.org/abs/1404.0136)). The setup:
  - glass beads d = 0.8 mm, some at 0.4 mm;
  - plexiglass cylinders R = 16.5, 37.5 and 75 mm;
  - bed heights H = 20–110 mm;
  - f = 10–300 Hz, Γ = 2–6.

  v is the largest downward speed of the grains at the side wall, measured by PIV, in the toroidal-roll
  state (f ≳ 50 Hz). Their fit is v/√(gd) = 3.6×10⁻³·S^0.47·L^0.82, with S = (2πAf)²/(gd) and L = √(RH)/d. No
  scatter around it is given. One value is stated: Γ = 4, f = 200 Hz, d = 0.8 mm, H = 50 mm,
  R = 37.5 mm gives v = 4.9 ± 0.6 mm/s.
- **Garcimartín et al. 2002** ([arXiv cond-mat/0102015](https://arxiv.org/abs/cond-mat/0102015)). The setup:
  - 0.5 mm glass beads in a 52 mm polycarbonate cylinder;
  - f = 110 Hz, Γ = 0.5–7, depth 20–70 d.

  The wall speed is measured in the upper third of the bed. v/(v_w·H), with v_w the wall's peak speed Aω,
  collapses all depths onto one curve that rises with Γ. No absolute speeds are given in the text.

Law v8 is evaluated at their conditions in its own units (time √(d/g)): ω = 2πf·√(d/g), A = Γ/ω² d, H in d.
The speed is |drift|·d·f. Two inputs are unknown:
- **the wall friction μw** of glass on plexiglass or polycarbonate; I try 0.3 and 0.5;
- **the landing type.** It depends on the bed's wave speed, which my simulations do not match for real glass
  (real grains are far stiffer, but a loose packing under low pressure is soft). I report both types.

Script: `analysis/experiments_v8.py` → `results/experiments_v8.json`.

## 1. Garcimartín: the depth collapse comes out of law v8
At f = 110 Hz and d = 0.5 mm (ω = 4.9, A = 0.08–0.14 d), law v8 with a sharp landing gives:

| Γ | v/(Aω·H) ×10³ at H = 20, 30, 40, 47, 70 d | largest / smallest |
|---|---|---|
| 2.0 | 0.34, 0.37, 0.39, 0.39, 0.38 | 1.16 |
| 2.5 | 0.62, 0.67, 0.68, 0.68, 0.65 | 1.09 |
| 3.0 | 0.94, 0.99, 0.98, 0.97, 0.90 | 1.10 |
| 3.5 | 1.24, 1.27, 1.25, 1.22, 1.10 | 1.15 |

- **Speeds divided by Aω·H fall on one curve within 10–16% over depths 20–70 d, as in their
  experiment.** Nothing in law v8 imposes this. The lag grows only as H^0.25, and the give-back share depends on
  H·Aω. Their combination comes out close to ∝ H at these amplitudes.
- The collapsed curve rises with Γ (×3.6 from Γ = 2 to 3.5), as theirs does. Whether it saturates where
  theirs does cannot be checked without their figure.
- With a spread landing the collapse is worse: a factor of 1.6 over the same depths.

## 2. Yamada & Katsuragi: the size of the speed
Over their conditions within law v8's range (Γ = 2–3.5, f = 50–300 Hz, all H and R, d = 0.4 and 0.8 mm):

| μw | landing | law v8 / their fit, median | spread (rms) |
|---|---|---|---|
| 0.3 | sharp | ×0.26 | ×1.98 |
| 0.3 | spread | ×0.31 | ×1.65 |
| 0.5 | sharp | ×0.40 | ×1.98 |
| 0.5 | spread | ×0.47 | ×1.65 |

Two corrections are needed before reading this.
- **They measure the peak speed over depth; law v8 gives the mean over the middle 60% of the bed.** In my
  own runs the wall speed grows toward the top. The peak over height, in tenths of the bed, is ×1.3–1.6 the
  mid-band mean in slabs and 2D, and ×2.0 in the R = 8 d cylinders at ω = 4 (`lib.wall_drift` by height band).
- **Above f ≈ 150 Hz at d = 0.8 mm, the amplitude is below 0.05 d.** That is under anything law v8 was
  tested on: note 13 went down to A = 0.047 d, where an earlier law already fell to ×0.47.

Keeping A ≥ 0.05 d (f = 50–200 Hz, 348 conditions), law v8 / their fit is ×0.49 (μw 0.5, sharp) to ×0.32
(μw 0.3). With the peak correction, ×1.5–2, that becomes **×0.74–0.98 at μw = 0.5** and ×0.49–0.72 at
μw = 0.3. So the size of the speed agrees within the uncertainty set by the unknown wall friction.

The trends do not all agree (μw 0.5, sharp, A ≥ 0.05 d, median ratio law / fit):

| setting | values | ratio |
|---|---|---|
| Γ | 2 / 2.5 / 3 / 3.5 | ×0.27 / 0.44 / 0.60 / 0.68 |
| R (mm) | 16.5 / 37.5 / 75 | ×0.70 / 0.50 / 0.38 |
| H (mm) | 20 / 50 / 80 / 110 | ×0.39 / 0.50 / 0.54 / 0.55 |
| f (Hz) | 50 → 200 | ×0.57 → 0.39–0.52 |

- **Γ:** law v8 rises more steeply with Γ than their fit. This is the same disagreement note 12 found with
  the simulations. Their fit has no Γ of its own (only S ∝ Γ²/f²). By their own account, though, Γ at fixed f
  does not collapse their data.
- **Container radius:** law v8 has no radius term. Their fit grows as R^0.41. My 2D width scan (note 31)
  found the lag growing slowly with width, in the same direction.
- **Depth:** above 50 mm (60 d) law v8 follows their depth trend. Below it falls further short.
- The stated value at Γ = 4 (4.9 mm/s) is outside law v8's range. The law gives 0.9–1.9 mm/s, or
  1.4–3.8 mm/s with the peak correction.

## 3. What this shows
- **Law v8 reproduces one experiment's central finding, the depth collapse v ∝ Aω·H·f(Γ) of Garcimartín
  et al., within 10–16%,** with no tuning.
- **It gets the size of Yamada & Katsuragi's speeds within ×0.7–1.0 at a plausible wall friction (0.5),**
  once the peak over depth is accounted for. The unknown wall friction alone is worth a factor of 1.5.
- **It does not reproduce their dependence on Γ and on the container radius.** Two causes remain open: the
  law misses something in large 3D containers, or the difference comes from comparing with a fit rather
  than with their data.
- The two experiments disagree with each other on depth: Garcimartín finds ∝ H, while Yamada's fit gives
  ∝ H^0.41 at fixed R. Law v8 sides with Garcimartín.
- To test law v8 properly against experiment, one would need an experiment that reports the wall
  friction coefficient, the bed's wave speed, and v at mid-depth rather than at its peak. None of the
  three papers read does.
