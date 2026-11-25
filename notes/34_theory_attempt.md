# 34 — Theory attempt: where law v8's constants come from

Law v8 (note 27) has five numbers fitted on simulations:
- in the flight lag, 0.89·κ(μw)·g(Γ)·A·(H/30)^0.25: the friction function κ(μw) and the depth power 0.25;
- in the give-back share at landing, E = 1/(1 + (H·Aω/29)^1.25): the scale 29 and the power 1.25;
- the spread-landing factor 0.75.

Note 33 found no paper that derives any of them. This note tries to derive them from what happens at each
height of the bed. Result: the give-back's two constants come from one simpler law, and one constant
remains. The lag resists: a simple friction model gets its size but not its depth dependence.

Scripts:
- `analysis/giveback_profile.py` → `results/giveback_profile.json` splits the grain budgets of note 29 into
  six height bands;
- `analysis/theory_giveback.py` → `results/theory_giveback.json` runs every test below.

The data are the 40 sharp-landing grain budgets of `results/grain_pool.json` (26 in 2D, 14 in 3D,
Γ = 2–3.5, `pstrobe_every` 4, 5 or 7). Each budget is split into sixths of the bed by the wall grains'
height at phase 0. The top sixth is left out (free surface), and so are the four 2D settings that notes 30–31
flagged as outliers. That leaves 180 bands.

## 1. The give-back share at each height follows one law
Note 15 had seen, on phase averages, that the landing gives back most near the floor and less higher up.
The grain budgets show this cleanly. With z the height above the floor and Aω the plate's peak speed (in d
and √(gd)):

**E(z) = 1 / (1 + z·Aω/ℓ0),   ℓ0 = 13.5**

| fitted on | bands | ℓ0 | rms of E |
|---|---|---|---|
| 2D | 105 | 13.0 | 0.087 |
| 3D | 75 | 14.2 | 0.079 |
| all | 180 | 13.5 | 0.085 |

- **2D and 3D give the same ℓ0 within 10%.**
- An exponential, E = exp(−z·Aω/21), does a little worse (rms 0.093).
- Other variables collapse the bands less well (same form, rms of E):

  | E as a function of | z·Aω | z·Aω² | z | z·(bed's dilation in flight) | z/H | z·(dilation strain) |
  |---|---|---|---|---|---|---|
  | rms | **0.085** | 0.096 | 0.108 | 0.108 | 0.178 | 0.182 |

- A free power on Aω comes out at 1.15 (rms 0.084). The impact speed of a completely inelastic bed is
  1.8–2.1 Aω over Γ = 2–3.5, so z·v_imp fits as well (ℓ0 = 26 then). The data cannot tell Aω from the
  impact speed.
- **Two weak extra dependences remain.** Shallow beds give back a little more at the same z·Aω: a factor
  (H/30)^0.5 in front of z·Aω brings the rms to 0.072. The wall friction does a little too: a factor
  μw^0.6 gives 0.081. I keep neither (one more constant each, small gain), but they are real.
- The four outlier settings are outliers here too: their give-back stays high all the way up
  (ℓ0 = 30–150).

The law reads simply: **(lag kept)/(lag given back) = z·Aω/ℓ0.** At each height, the part of the lag the
bed keeps over the part it gives back grows in proportion to the height and to the impact speed.

## 2. Law v8's 29 and 1.25 are the mean of this law over the bed's middle
Law v8's E is measured on the wall grains between 20% and 80% of the bed height. The mean of E(z) over that
band is:

E_mid(Q) = ln[(1 + 0.8·Q/ℓ0) / (1 + 0.2·Q/ℓ0)] / (0.6·Q/ℓ0),   with Q = H·Aω.

| Q = H·Aω | 10 | 20 | 30 | 45 | 60 | 90 |
|---|---|---|---|---|---|---|
| law v8, 1/(1 + (Q/29)^1.25) | 0.79 | 0.61 | 0.49 | 0.37 | 0.29 | 0.20 |
| band mean of E(z), ℓ0 = 13.5 | 0.74 | 0.59 | 0.49 | 0.39 | 0.33 | 0.25 |

- **This explains why law v8 depends on H·Aω**, the product that note 27 found empirically: the middle
  band scales with H, and each height depends on z·Aω.
- **It explains the 29 and the 1.25.** They are what a two-constant curve needs to mimic the band mean of
  a one-constant law over Q = 10–90. Neither is a physical constant.
- On the 40 mid-band budgets, with ℓ0 taken from the bands and not refitted: rms 0.102. Law v8 scores 0.097
  with its two fitted constants.
- On the drift, replacing law v8's give-back by this band mean:

  | runs | n | law v8 | law v8 with E_mid(ℓ0 = 13.5) |
  |---|---|---|---|
  | all | 139 | ×1.00, rms ×1.32 | ×0.99, rms ×1.36 |
  | 2D / 3D | 93 / 46 | ×1.00 ×1.32 / ×1.00 ×1.32 | ×0.98 ×1.36 / ×1.00 ×1.37 |
  | drift ≥ 0.15 d per cycle | 80 | ×0.97, ×1.16 | ×0.92, ×1.18 |
  | blind test 6 | 9 | ×0.94, ×1.25 | ×0.90, ×1.28 |

  One constant does almost as well as two. The law of section 1 is the better description; law v8's
  form is its band average.

## 3. It also predicts how the wall speed changes with height
The wall drift at height z is lag(z)·(1 − E(z)). It is zero at the floor and rises toward the top. Using
the lag's own height dependence (section 5), the drift in the band at 0.67–0.83 H divided by its mean over
0.17–0.83 H is:
- **measured 1.28 (median of 36 runs); predicted 1.27.** Run by run: ×0.98, rms ×1.29.

This settles the peak-over-depth question of note 32. Yamada & Katsuragi report the largest wall speed
over depth; law v8 gives the mid-band mean. The local law gives the ratio for each of their conditions:
1.20 to 1.73, larger in shallow beds and at high frequency. With it (μw = 0.5, sharp landing,
A ≥ 0.05 d, 144 conditions), law v8 / their fit becomes:

| setting | without the peak (note 32) → with the predicted peak |
|---|---|
| all | ×0.54 → **×0.71** |
| H = 20 / 50 / 80 / 110 mm | ×0.32 / 0.54 / 0.61 / 0.62 → ×0.52 / 0.76 / 0.77 / 0.77 |
| f = 50 / 70 / 100 Hz | ×0.61 / 0.54 / 0.43 → ×0.78 / 0.70 / 0.63 |
| Γ = 2 / 2.5 / 3 / 3.5 | ×0.28 / 0.46 / 0.62 / 0.78 → ×0.38 / 0.64 / 0.86 / 1.04 |
| R = 16.5 / 37.5 / 75 mm | ×0.77 / 0.55 / 0.42 → ×1.03 / 0.74 / 0.55 |

- The depth trend nearly goes away above 50 mm, and shrinks from ×1.9 to ×1.5 over 20–110 mm.
- The Γ and radius trends stay. They are not a height-profile effect.

## 4. What sets ℓ0: two mechanisms tried, neither derives it
**(a) The bed's dilation in flight.** The bed expands in flight and compacts at landing. If what the bed
keeps were the slide of the bulk past the wall before the stop reaches height z, E would follow z times the
dilation strain. I measured the spread between the grain layers at 10% and 70% of the height over the
cycle:
- it is about 0.5 d at Aω = 1.5 whatever the depth (so the strain falls as 1/H);
- it grows as about (Aω)^1.7.

Neither the strain nor the total dilation collapses the bands (rms 0.18 and 0.11, against 0.085 for
z·Aω). **Rejected.**

**(b) The stop travelling up from the floor.** Phase by phase, each band starts giving back when the stop
reaches it. In the s_ref run the bottom band starts at bin 39–40 of 48, when that band is still about 0.6 d above its
resting height (the bed's loose bottom lands first). The band at 27 d starts at bin 43. Above the stop the wall grains keep
sinking relative to the bulk until it arrives. The stop takes 0.08–0.15 cycle to cross the bed. If it
travelled at a fixed speed c, the bulk at height z would slide past the wall by v·z/c before stopping,
which is ∝ z·Aω as section 1 needs. But 48 bins per cycle are too coarse to measure c to better than a
factor of 2, so I cannot test this. **Open.** It would need a run with phase bins about 10 times finer.

## 5. The flight lag
**By height.** Over the same bands, lag / (κ(μw)·g(Γ)·A) is 0.67, 0.70, 0.79, 0.90, 0.89 from the bottom
up. A fit gives lag ∝ z^0.14·H^0.13. So about half of law v8's (H/30)^0.25 is the lag growing with height,
seen through the middle band. The other half is a real depth effect.

**A friction model.** Take the wall layer as a block that wall friction drags relative to the flying bed. It
sticks to the wall when friction can hold it, and otherwise slides with the largest friction acceleration
a. The wall's motion relative to the bed comes from the completely inelastic bouncing bed. At landing, the
block's displacement over the largest gap is:

| Γ | a = 0.05 g | 0.1 g | 0.2 g | 0.5 g | 1 g | 2 g | 4 g |
|---|---|---|---|---|---|---|---|
| 2.0 | −0.17 | −0.33 | −0.62 | −1.11 | −0.91 | −0.27 | 0 |
| 3.0 | −0.09 | −0.19 | −0.36 | −0.78 | −1.10 | −0.71 | 0 |
| 3.5 | −0.08 | −0.15 | −0.29 | −0.65 | −1.02 | −0.82 | −0.03 |

- **It has the right sign and size.** The block ends up lower than the bulk by a fraction of the largest
  gap. The measured fraction, 0.25 at μw = 0.5, is reached at a ≈ 0.12 g.
- **It has the wrong dependence.** On that side of the curve the lag grows in proportion to a, which is
  μw times the wall pressure in flight. That pressure grows in proportion to H (note 06). The block
  therefore predicts lag ∝ μw·H. The measured lag grows as H^0.25 and about as μw^0.5. On the other side
  of the curve (a ≳ 1 g) the lag would fall with friction, which is also wrong.
- **So the lag is not limited by how much friction the wall can apply.** This agrees with note 11: the lag
  hardly grows with depth although the wall pressure does. Something inside the bed sets the share of the
  wall's slide that the wall layer follows, such as how far the shear reaches into it. κ(μw) stays fitted.

## 6. Where the constants stand
| constant | status |
|---|---|
| give-back 29 and 1.25 | **derived**: band mean of E(z) = 1/(1 + z·Aω/ℓ0) |
| ℓ0 = 13.5 (same in 2D and 3D) | fitted; one constant replaces two; mechanism open (§4b) |
| lag ∝ g(Γ)·A | kinematic (note 18): the gap between bed and box |
| lag depth power 0.25 | about half is the lag's growth with height (z^0.14); the rest is fitted |
| κ(μw) | fitted; a Coulomb block gets its size but not its depth or friction dependence |
| spread factor 0.75 | not addressed |

So law v8 can be written with one give-back constant instead of two, and the new form also predicts the
wall speed's profile over height. The give-back is local: (kept)/(given back) = z·Aω/ℓ0. That is the clearest
new piece of physics in this note. A derivation of ℓ0 and of κ from contact mechanics is still missing.

## 7. Next steps this points to
- **Time the stop.** Rerun two or three settings with 480 phase bins near landing, to measure the stop's
  speed c. Then check whether ℓ0 = c × (a fixed slide of about 0.15 d) holds.
- **Test the product μw·H for the lag.** For example, μw = 1, H = 15 against μw = 0.5, H = 30 against
  μw = 0.25, H = 60. The block model says these three are equal. Law v8 says they differ by ×1.5.
- **Apply the local law to experiments:** compare it with Yamada & Katsuragi's PIV profiles over depth
  (their figures, not read so far).
