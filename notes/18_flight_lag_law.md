# 18 — The flight lag is a share of the wall's slide past the flying bed

Notes 11 and 15 split the wall drift into two parts:
- the lag L built in flight;
- the share E of it that the landing gives back.

Law v2 (note 06) predicted the drift from a model of the locked wall stress. It missed low Γ by ×0.2–0.6
and low wall friction by up to ×16. This note finds a much simpler rule for L, checked on every run
(2D, 3D slab, cylinder): `analysis/flight_lag.py` → `results/flight_lag.json`. It also adds a 2D box-width
series (`runs/width`, `analysis/width.py` → `results/width.json`).

## 1. The wall slides past the flying bed by a gap fixed by kinematics
After take-off the bed flies as a nearly rigid block, while the box, pulled down at more than g, falls
away from it. The gap between bed and box opens to a maximum, then closes at the landing. For a
completely inelastic bed (it sticks to the floor until the floor pulls away faster than g) the largest
gap is pure kinematics: gap_max = g(Γ)·A.

| Γ | 1.2 | 1.3 | 1.5 | 2 | 2.5 | 3 | 3.5 | 4 | 5 |
|---|---|---|---|---|---|---|---|---|---|
| g(Γ) = gap_max / A | 0.13 | 0.25 | 0.54 | 1.27 | 1.88 | 2.37 | 2.71 | 2.61 (period 2) | 3.59 (period 2) |

The side walls belong to the box. So in flight they slide down past the bed by the opening gap, then back
up. The wall drift D(t) = ∫(V_wall layer − V_centre) follows the opening: it falls while the gap opens
and gets back only a little while the gap closes before the landing. Example, s_ref, sampled every
1/12 cycle:

| | | | | | | | | | | | | |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gap (relative) | 0.9 | 0.3 | 0.0 | 0.1 | 0.6 | 1.5 | 2.5 | 3.3 | 3.7 | 3.6 | 2.8 | 1.7 |
| D / A | 0.00 | 0.03 | 0.03 | 0.00 | −0.07 | −0.16 | −0.26 | −0.37 | −0.47 | −0.55 | −0.60 | −0.48 |

The gap row is measured as ∫(V_centre − V_box), so it is only up to the phase convention. The ideal
bouncing bed above is the reference.

## 2. Lag = κ(μw) · g(Γ) · A
The ratio κ = L / gap_max is the share of the wall's slide that the wall layer follows. It is close to
constant:

- **At μw = 0.5, κ = 0.16–0.36 in 57 of 61 runs** (median 0.25). These cover:
  - Γ = 1.2–4, ω = 1.4–8, A = 0.05–1.5 d;
  - H = 13–59, W = 8–40;
  - 2D disks, 3D spheres in a slab, and cylinders.

  As g(Γ) falls by ×18 from Γ = 3 to 1.2, the lag falls with it: κ = 0.33, 0.32, 0.26–0.31, 0.23–0.27
  at Γ = 1.2, 1.3, 1.5, 2. **The collapse of the lag at low Γ is the bouncing kinematics**, nothing
  else.
- **κ is set by the wall friction alone:**

  | μw | 0 | 0.1 | 0.15 | 0.2 | 0.25 | 0.35 | 0.5 | 0.75 | 1 | 1.5 |
  |---|---|---|---|---|---|---|---|---|---|---|
  | κ measured | 0.02 | 0.04 | 0.06–0.10 | 0.10 | 0.13 | 0.18 | 0.25 | 0.34 | 0.29–0.37 | 0.40 |
  | κ = 0.4 tanh(μw/0.7)·min(1, √(μw/0.3)) | 0 | 0.03 | 0.06 | 0.09 | 0.13 | 0.18 | 0.25 | 0.32 | 0.36 | 0.39 |

  It is about μw/2 at low friction and levels off near 0.4. This is the rolling cap of note 08: past
  μw ≈ 0.75 the wall grains roll instead of sliding.
- **Exceptions:**
  - Γ = 2 at small amplitude (A = 0.06–0.13 d): κ ≈ 0.5. At small amplitude the real bed flies less
    like an ideal block: it is airborne for 0.35–0.46 of the cycle instead of ~0.6, and lands spread
    out. There the lag stays near 0.5–0.65 A for Γ = 2–4.
  - Γ = 5 (period doubling): κ = 0.10.
  - The narrowest 2D box (W = 6): κ = 0.12. See §4.
  - A small-amplitude deep bed (ω = 6, H = 58): κ = 0.38.

This replaces the locked-stress chain of law v2 (in-flight wall stress N_f, its decay, the impulse I_C)
with one kinematic factor and one friction factor. Over all runs with Γ ≤ 4, the predicted lag is
within **median ×0.97, rms ×1.26** of the measured one (×1.21 at A ≥ 0.3 d, ×1.40 below).

## 3. Law v4
drift = κ(μw) · g(Γ) · A · (1 − ⟨exp(−z/ℓ)⟩ over 0.2H–0.8H), with ℓ = 23 d if `rest` < 0.36 and 10 d
otherwise. The second factor is the two-length rule of note 15. It still uses the measured `rest`.

| runs | law v4 / measured drift | law v2 / measured drift |
|---|---|---|
| all, Γ ≤ 4 (n = 64) | median ×0.94, **rms ×1.41** | median ×1.06, rms ×1.84 |
| A ≥ 0.3 d (n = 53) | ×0.92, rms ×1.37 | ×1.02, rms ×1.89 |
| A < 0.3 d (n = 11) | ×1.47, rms ×1.60 | ×1.24, rms ×1.57 |
| law v2's own range: Γ = 2–4, μw ≥ 0.35 (n = 57) | ×0.92, rms ×1.37 | ×1.05, rms ×1.49 |

The measured drift here is the tracked wall drift.

- **Low Γ is fixed.** Γ = 1.5: −0.036 against −0.033 measured (law v2: −0.006). Γ = 2: −0.070
  against −0.062 to −0.070 (law v2: −0.038).
- **Low wall friction is fixed** for the lag. In 2D at μw ≤ 0.2 the tracked drift is smaller than the
  wall − centre drift, and law v4 follows the second.
- It is no better at small amplitude, where the lag is ~0.5 A at every Γ (§2).

**Law v4p: no measured input.** `rest` at small amplitude is inflated: the bed barely leaves the
floor, so the floor carries it for half the cycle even when it lands sharply. Its measured give-back
there (0.4–0.6) is that of a sharp landing. So v4p picks ℓ from the control parameters alone:

ℓ = 10 d (spread landing) if H > 45 d or Γ ≥ 3.5, else ℓ = 23 d.

It is within **median ×0.89, rms ×1.37** over all runs with Γ ≤ 4, and ×1.33 at small amplitude
(law v2: ×1.84 and ×1.57). These thresholds were chosen on the same runs, so this is an in-sample
score. §5 tests it blind.

## 4. The box width (2D, Γ = 3, ω = 2)
| W | H ≈ 15: drift, E | H ≈ 30: drift | lag | E | rule / measured | H ≈ 58: drift, E |
|---|---|---|---|---|---|---|
| 6 | | −0.096 | −0.22 | 0.45 | 0.85 | |
| 8 | | −0.175 | −0.39 | 0.43 | 0.82 | |
| 10 | −0.070, 0.75 | −0.226 | −0.49 | 0.48 | 0.89 | −0.242, **0.43** |
| 12 | | −0.192 | −0.45 | 0.53 | 0.97 | |
| 14 | | | | | | −0.343, 0.14 |
| 16 | | −0.258 | −0.44 | 0.37 | 0.73 | |
| 20 | −0.126, 0.76–0.79 | −0.20 / −0.26 | −0.47 / −0.52 | 0.42 / 0.63 | 0.79 / 1.24 | −0.44, 0.05–0.08 |
| 28 | | −0.264 | −0.49 | 0.49 | 0.90 | |
| 30 | | | | | | −0.581, 0.00 |
| 40 | −0.142, 0.78 | −0.260 | −0.44 | 0.49 | 0.89 | |

- **The speed stops depending on the width from W ≈ 12–16 d.** At H ≈ 30 the wall drift is −0.26 for
  W = 16–40. Below W ≈ 10 it falls: −0.18 at W = 8, −0.10 at W = 6. There the loss is in the flight
  lag, not in the landing. With the wall layer a large share of the box, less of the bed is a rigid
  flying block for the wall to slide past.
- **The landing give-back does not depend on the width at H = 15 and 30** (E = 0.75–0.79 and
  0.37–0.63, within the run-to-run scatter). The two-length rule holds at every width (×0.73–1.26).
- **Deep beds are different.** At H = 58 the give-back falls steadily with the width: E = 0.43, 0.14,
  0.05–0.08 and 0.00 for W = 10, 14, 20 and 30 (ℓ = 76, 15, 10–12 d, and too short to fit at W = 30).
  So the drift keeps growing up to W = 30: −0.24, −0.34, −0.44 and −0.58. The lag also grows a little
  (κ = 0.36 at W = 30). The two-length rule follows this except at W = 10 (×1.59), because `rest`
  also changes (0.40 at W = 10, 0.48–0.52 at W ≥ 14).
- So the width at which the speed stops depending on W grows with depth: W ≈ 16 at H = 30, and more
  than 30 at H = 58. In a narrow deep box the landing gives back more. The cylinder runs (note 17)
  show the same in a narrow (R = 5) and in a shallow (H = 13) cylinder.

## 5. Blind test
Six new 2D runs (W = 20) at parameters never simulated before. Law v4p's predictions were committed
before the runs existed (`results/blind_predictions.json`, commit 4170120). Comparison:
`analysis/blind.py` → `results/blind_check.json`.

| run | Γ | ω | μw | H | predicted drift | measured | ratio | law v2 ratio | lag pred / meas | E measured / rule |
|---|---|---|---|---|---|---|---|---|---|---|
| b_p1 | 2.5 | 3 | 0.75 | 39 | −0.091 | −0.155 ± 0.004 | 0.58 | 0.49 | 0.75 | 0.23 / 0.45 |
| b_p2 | 1.8 | 2 | 0.3 | 29 | −0.033 | −0.012 ± 0.003 | **2.80** | 1.70 | 1.22 | **0.78** / 0.55 |
| b_p3 | 3.2 | 5 | 0.5 | 19 | −0.027 | −0.010 ± 0.003 | **2.68** | 3.14 | 1.18 | **0.86** / 0.67 |
| b_p4 | 2.2 | 1.6 | 1.0 | 24 | −0.187 | −0.271 ± 0.009 | 0.69 | 0.32 | 1.03 | 0.32 / 0.60 |
| b_p5 | 3.0 | 2.5 | 0.4 | 49 | −0.206 | −0.205 ± 0.008 | **1.00** | 1.36 | 1.03 | 0.03 / 0.10 |
| b_p6 | 1.4 | 3 | 0.6 | 29 | −0.0077 | −0.0096 ± 0.001 | 0.80 | 0.18 | 0.58 | 0.61 / 0.55 |

- **Overall: median ×0.90, rms ×1.91** (law v2: median ×0.81, rms ×2.81). Blind, the law does worse
  than in-sample (×1.37). It still does better than law v2, which was itself fitted on earlier runs.
- **The flight lag holds blind**: within 3–22% in four runs. It is low in the two runs at small
  amplitude and low Γ (×0.58–0.75), the same exception as in §2.
- **The landing give-back is what fails.** The measured E goes from 0.03 to 0.86, while the rule gives
  0.10–0.67. The two big misses (×2.7–2.8) are runs where the landing gave back ~80% of the lag, so the
  drift is small and its relative error large.
- E is mostly set by the depth (correlation −0.70 with ln H over 72 runs). A linear fit on depth, Γ and
  dimension leaves a scatter of ±0.14, about the gap between two runs with the same parameters
  (s_ref 0.42, q_ref 0.63). Fitted on the old runs, it predicts the blind ones no better (rms ×2.1).

**Is E noisy?** Four more runs of the reference with other seeds, 540 cycles each (`runs/seeds`):
E = 0.54, 0.60, 0.54, 0.55 and drift −0.207 to −0.232. Longer runs make E reproducible to ±0.03. The
200-cycle values (s_ref 0.42, q_ref 0.63) were short-run noise. So E is a real quantity to predict,
and the reference drift is −0.22 ± 0.01. A replica of b_p2 (seed 2) gives E = 0.97 and drift −0.002:
that run is at the onset of convection.

**A predictor that fails.** If the wall layer follows the wall in proportion to the wall pressure,
E would be the ratio of the pressure while the gap closes to that while it opens. The measured ratio is
3–50 and does not track E (correlation 0.16 over 78 runs). The closing includes the impact, where most
of the wall pressure sits on stuck contacts (note 10), so pressure is not the right weight. Depth
remains the best single predictor of E (correlation −0.68).

## 6. What this changes
- **The flight half of the mechanism is closed.** The lag is the wall's kinematic slide past a
  bouncing bed, g(Γ)·A, times a friction share κ(μw) that saturates at ~0.4. No locked-stress model is
  needed. This also explains three experimental facts:
  - at fixed Γ, v ∝ Aω, so v ∝ S^0.5 (Yamada & Katsuragi: S^0.47);
  - the onset of convection near Γ ≈ 1.2–1.5, where g(Γ) vanishes;
  - a factor of Γ that rises and then levels off, like g(Γ) (Garcimartín's f(Γ)).
- **The landing half (E) is still not predicted.** It carries all the dependence on depth and container
  size. A simple rule (v4p) does well in-sample (×1.37) but gives ×1.9 blind, with misses of ×2.8 where
  the landing gives back ~80%. Run-to-run scatter in E (±0.14) is a floor for any rule. Near E ≈ 0.8
  that floor alone is a factor of ~2 on the drift.
