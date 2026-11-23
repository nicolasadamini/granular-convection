# 15 — Where the landing gives the lag back

Note 11 split the wall drift into the lag built in flight (L) and the share the landing gives back (E), on
the mid band of the bed (20–80% of the depth). E carried all the depth and Γ dependence: 0.77 for
H = 15, ~0.5 for H = 29, 0.05 for H = 59, 0–0.2 at Γ ≥ 3.5. This note does the same split in six
height bands (`analysis/giveback_height.py`, all 39 runs, `results/giveback_height.json`).

## 1. The give-back is anchored at the floor
| run | E at z = 2 / 6 / 12 / 16 / 22 / 26 d | lag L (all bands) |
|---|---|---|
| H = 15 (s_N300), z = 1 … 13 | 0.94 / 0.79 / 0.78 / 0.77 / 0.73 / 0.56 | −0.37 to −0.40 |
| H = 29 (s_ref) | 0.87 / 0.63 / 0.47 / 0.34 / 0.30 / 0.19 | −0.43 to −0.50 |
| H = 29, Γ = 2 (s_G2) | 0.87 / 0.67 / 0.59 / 0.47 / 0.42 / 0.36 | −0.16 to −0.19 |
| H = 31, Γ = 4 (s_G4) | 0.65 / 0.36 / 0.22 / 0.12 / 0.02 / 0.00 | −0.38 to −0.62 |
| H = 32, Γ = 5 (s_G5) | 0.95 / 0.43 / 0.09 / 0.00 / 0.00 / 0.00 | −0.25 to −0.63 |
| H = 59 (s_N1200), z = 4 / 14 / 24 / 34 / 44 / 54 | 0.59 / 0.24 / 0.08 / 0.03 / 0.01 / 0.00 | −0.23 to −0.76 |

- **Next to the floor the landing gives back almost everything** (E = 0.6–0.95 in every run with a
  lag). Higher up it gives back less and less.
- **The lag built in flight is about the same at every height.** It grows somewhat toward the top in
  deep beds and at high Γ. So the drift profile (wall-layer speed rising toward the surface, note
  12) is mostly the give-back profile.
- **Why the floor:** the wall drift at height z is the downward flux of the wall layer at z. At the
  floor it must be zero, since the flow cannot go into the floor. In flight the whole wall column
  slides down by about L, its bottom included. In s_ref, the wall/centre ratio of the grains below
  z = 4 d rises from 0.91 to 0.98 during the flight. At landing the bottom of the wall column hits the
  floor first (it is lower) and is pushed back up. Higher up, the lag survives only where the bed can
  turn the wall material inward: the roll's return flow. So **E(z) is the shape of the roll's
  inward turn above the floor.**

## 2. A decay length
A fit E(z) = E0·exp(−z/ℓ) per run gives E0 ≈ 0.75–1, and:
- **ℓ ≈ 15–40 d when the bed lands sharply** (Γ = 2–3, ω ≤ 2, H ≤ 29, share of the cycle with the
  floor carrying > half the weight `rest` ≤ 0.3). Median 23 d.
- **ℓ ≈ 4–12 d when the bed lands spread out or is relaunched before it settles** (Γ ≥ 3.5,
  H = 59, ω ≥ 3, `rest` ≥ 0.4). Median 10 d.
- **ℓ is noisy.** q_ref and s_ref (same parameters) give 42 and 17 d. A narrow box (W = 10, H = 58)
  is an outlier at 76 d: E stays at 0.36–0.64 all the way up. Grain friction 0.2 also gives a long ℓ
  (85 d).

The depth dependence of the mid-band E now has two parts:
- a geometric one: a deeper bed puts more of its height out of the floor's reach;
- a dynamic one: deep beds land spread out, so ℓ is shorter.

## 3. A two-length rule for the drift
drift = L · (1 − ⟨exp(−z/ℓ)⟩ over 0.2H–0.8H), with ℓ = 23 d if `rest` < 0.36 and 10 d otherwise.

With the measured lag and `rest`, this gives the mid-band drift of 33 runs within **median ×0.93,
rms ×1.26, range ×0.58–1.59**. For comparison, the wall-layer model with the landing cap (note 10) is
at rms ×2.32. The worst cases:
- Γ = 3.5 (×0.58): `rest` = 0.33 classes it as sharp, although its E(z) is a spread one.
- μw = 1.5 and ω = 1.4 (×0.65–0.70): ℓ ≈ 11–18 d, shorter than 23.
- W = 10 (×1.59).

This is not a prediction from first principles. L and `rest` are measured. But it reduces the open
part of the problem to two quantities:
- **L**, the flight lag. It is nearly depth-independent and follows the wall friction (notes 08–11).
- **ℓ**, how high above the floor the roll's inward turn reaches. It is set by how the bed lands.

## 4. What this changes
- Note 11 said deep beds and strong shaking "give back less". More precisely, the give-back is always
  near-total at the floor and fades with height over ℓ. Deep beds and spread landings have a short ℓ.
- The open problem is now ℓ: a model of the inward turn of the roll near the floor during the landing.
  This is a question about the bulk's flow (the bed's rheology while it lands), not about the wall.
