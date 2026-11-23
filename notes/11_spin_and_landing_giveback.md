# 11 — Wall-grain spin, and what the landing gives back

Two questions left by notes 08–10:
- what makes wall grains roll;
- why the wall-layer model under-predicts strong shaking (Γ ≥ 3.5) and deep beds (×0.6–0.7) and
  over-predicts shallow beds (×2).

## 1. Spin of the wall grains
Four more `.wallc` runs (`runs/wallc`, Γ = 3, ω = 2): moment of inertia × 0.25 and × 4 (`Ifac`),
μw = 1, and grain friction μ = 0.2. For the grains touching a wall, q is the speed of the grain's
surface due to its spin (q = V means rolling without slip). Mid band, `analysis/wall_contacts.py`.

| run | q/V while rising (140–170°) | friction used rising / falling, of μw·F_n | drift [d/cycle] |
|---|---|---|---|
| inertia × 0.25 | 0.70 | 0.70 / 0.79 | −0.24 |
| reference | 0.52 | 0.80 / 0.95 | −0.19 |
| inertia × 4 | 0.30 | 0.90 / 0.98 | −0.21 |
| μw = 1 | 0.84 | 0.53 / 0.80 | −0.45 |
| μw = 0.15 | 0.05 | | |
| grain μ = 0.2 | 0.73 | 0.74 / 0.90 | −0.13 |

- **Spin follows the grain's sliding with a lag.**
  - It catches up more when the grain spins easily (light, or pushed hard by a rough wall), less when
    the grain is heavy or the wall is smooth.
  - When the bed turns from rising to falling, the spin cannot reverse fast enough: at 245°, q is
    still ≥ 0 while V = −0.4. So contacts slide more, and friction is used more fully, in the falling
    half than in the rising half.
- **The spin barely matters for the drift.** A 16-fold change of spin inertia moves the rolling a
  lot (q/V 0.30 → 0.70) but the drift only within noise (±0.03, the seed scatter of note 09). It
  matters only through the friction used, which it changes by ~10–20%.
- A spin variable in the wall-layer model (`wall_layer.py ms=0.5 mus=0 mur=0.45`): the wall grain's
  own inertia I/r² = 0.5, neighbours resisting spin with up to 0.45·F_n. It does as well as the
  fitted rolling cap overall (×1.68 vs ×1.61) without that fitted constant. But its drift *falls*
  above μw = 0.5 (μw = 1.5: −0.15 vs −0.50 in the DEM): a rough wall spins the grains up so fast that
  the up/down asymmetry disappears. In the DEM the friction used keeps growing with μw (rising
  0.53·μw·F_n at μw = 1, i.e. 0.53 F_n > 0.40 F_n at μw = 0.5). A Coulomb spin resistance is the
  wrong form. Not adopted. The fitted cap stays.

## 2. Lag built in flight vs share given back at landing, without a cut
Note 06 split the drift into "flight" and "landing" but warned that the split depends on where the
flight is cut. `analysis/drift_budget.py` avoids the cut:
- D(φ) is the running integral of V_layer − V_centre.
- The **lag** L is the largest drop of D within one cycle, wherever it starts.
- The **give-back** is E = (drift − L)/(−L).

| runs | lag L | give-back E | drift |
|---|---|---|---|
| shallow, H = 15 (q/s_N300) | −0.38 | **0.76–0.79** | −0.08 |
| reference, H = 29, Γ = 3 (q/s_ref) | −0.47 to −0.52 | 0.42–0.63 | −0.19 to −0.28 |
| deep, H = 59 (q/s_N1200) | −0.51 | **0.05–0.08** | −0.48 |
| Γ = 2–2.5 | −0.13 to −0.34 | 0.38–0.52 | |
| Γ = 3.5–4 | −0.51 to −0.56 | 0.15–0.20 | −0.44 |
| Γ = 5 | −0.43 | 0.00 | −0.43 |

(All 37 runs: `results/drift_budget.json`.)

- **The lag built in flight hardly grows with depth** (−0.38 / −0.47 / −0.51 for H = 15 / 29 / 59)
  or with Γ above 3, although the wall pressure in flight grows ∝ H (note 06).
- **The ×6 growth of the drift from H = 15 to 59 comes almost entirely from the landing**: it gives
  back 77% of the lag in a shallow bed and 5% in a deep one. Likewise at Γ ≥ 3.5.
- E is largest when the bed lands sharply and sits briefly. Over 37 runs it correlates best (−0.66)
  with the share of the cycle in which the floor carries more than half the weight. That share is
  0.21–0.25 for sharp landings (shallow, Γ = 3, ω ≤ 2) and 0.40–0.48 for deep beds, Γ ≥ 3.5 and
  ω ≥ 3, where the bed lands spread out and is relaunched before it settles.
- This is why the wall-layer model misses where it does. Its landing gives back about the same share
  everywhere (lithostatic pressure and the same drag), so it is low for deep beds and strong shaking
  and high for shallow beds.
- It also corrects a reading of law v2. The law's "drift ∝ N_f ∝ H" fits the numbers, but the
  mechanism is not "more pressure, more lag". The lag saturates, and deeper beds give less back.

## 3. Next
A predictive model of E: how much of the lag the landing gives back, from how sharply the bed lands.
That needs the extended bed's landing (note 07), which the rigid ball does not have. The catch-up is
internal (note 10): the stop reaches the wall grains before the centre grains. A shallow bed, which
stops all at once, gives nearly everything back. A deep or relaunched bed, still partly falling when
the floor pushes again, gives back almost nothing.
