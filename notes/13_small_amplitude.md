# 13 — Small amplitude: the regime of real experiments

Real experiments shake at 50–300 Hz, with amplitudes of ~0.1–0.3 grain diameters. For example,
Garcimartín et al.: 0.5 mm beads, 110 Hz, Γ = 3 gives A ≈ 0.12 d. Most of my runs use ω = 2, where
A = 0.75 d at Γ = 3. FINDINGS §5 said small amplitude (A < 1 d) was outside the law. This note
tests that.

New runs, `runs/smallA`: W = 20, N = 600 (H ≈ 29), μw = 0.5, kn = 5e5, 600–800 cycles:
- ω = 6 at Γ = 2, 3 and 4 (A = 0.056, 0.083, 0.111 d);
- ω = 8 at Γ = 3 (A = 0.047 d);
- ω = 6, Γ = 3 with N = 1200 (H ≈ 58).

Drift is from tracked wall grains (`lib.wall_drift`).

| run | Γ | ω | A [d] | H | drift [d/cycle] | law v2 | DEM / law | v/(Aω·H) ×10³ | vs Yamada fit |
|---|---|---|---|---|---|---|---|---|---|
| s_ref / q_ref | 3 | 2 | 0.75 | 29 | −0.26 / −0.20 | −0.26 | 1.00 / 0.78 | 1.9 / 1.5 | ×1.6 / ×1.1 |
| s_w3 / q_w3 | 3 | 3 | 0.33 | 29 | −0.089 / −0.124 | −0.115 | 0.78 / 1.07 | 1.5 / 2.0 | |
| s_w4 / q_w4 | 3 | 4 | 0.19 | 29 | −0.041 / −0.046 | −0.064 | 0.63 / 0.72 | 1.2 / 1.4 | ×0.92 / ×1.05 |
| a_w6_G2 | 2 | 6 | 0.056 | 29 | −0.0093 ± 0.002 | −0.0042 | 2.2 | 0.9 | ×0.68 |
| a_w6_G3 | 3 | 6 | 0.083 | 29 | −0.023 ± 0.004 | −0.029 | 0.81 | 1.5 | ×1.15 |
| a_w6_G4 | 4 | 6 | 0.111 | 29 | −0.034 ± 0.002 | −0.040 | 0.84 | 1.7 | ×1.27 |
| a_w8_G3 | 3 | 8 | 0.047 | 29 | −0.0075 ± 0.001 | −0.016 | **0.47** | 0.9 | ×0.66 |
| a_w6_N1200 | 3 | 6 | 0.083 | 58 | −0.054 ± 0.002 | −0.057 | 0.95 | 1.8 | ×2.0 |

## Results
- **Law v2 holds down to A ≈ 0.08 d.** At ω = 6 it is within 0.8–0.95 at Γ = 3 and 4, and for the
  deep bed. It drops to 0.47 only at A = 0.047 d (ω = 8). At Γ = 2 it under-predicts ×2.2, the same
  low-Γ miss as at ω = 2 (note 07). The earlier statement that the slip falls as ω^−2.7 below
  A ≈ 0.4 d came from the ω = 4 runs (0.63–0.72). Over ω = 2 → 6 at Γ = 3 the slip falls ×9–11,
  against ×9 for 1/ω².
- **The experimental collapse v ∝ H·Aω·f(Γ) holds at small amplitude.** v/(Aω·H) = 0.9–1.8×10⁻³
  for A = 0.05–1 d and H = 29–58: one value of f(Γ) within a factor ~2. A deeper bed doubles the speed
  at ω = 6 as at ω = 2.
- **The Γ dependence is gentler at small amplitude.** At ω = 6, v/(Aω·H) grows ×1.8 from Γ = 2 to 4,
  against ×2.8 at ω = 2. That is closer to Yamada & Katsuragi's fit (×1 in v/(Aω·H)).
- **In the experimental range of S** = (Aω)²/(gd) = 0.1–0.6 (Yamada & Katsuragi's data cover
  10⁻²–1), my wall-layer speeds are **×0.66–1.27 of their 3D fit for H = 29, with no tuning**. The
  deep bed is ×2, since their fit grows only as H^0.41.

## What this changes
- The small-amplitude limitation in FINDINGS §5 was overstated. The law works to A ≈ 0.08 d and
  degrades below ~0.05 d.
- The speed of the rolls in 2D simulations at experimental parameters is within ~30% of a 3D
  experimental fit at the reference depth. Depth is where they differ: ∝ H here and in Garcimartín's
  experiment, ∝ H^0.4 in Yamada's.
