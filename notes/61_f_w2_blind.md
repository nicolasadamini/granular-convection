# 61 — Blind test of f(w2): the two-cycle-flight law fails, w2 itself is predictable, and f = 0.75 survives again

> **Update (note 62):** `f` follows the spread bed's dilation, `f = exp(−20.4 dil)`, which passes blind on 19 pairs (log RMS `0.105` vs `0.413` for 0.75). The constant 0.75 is replaced.

Note 60 found, in-sample and after scoring, that the spread give-back factor `f` falls across settings with
`w2`. `w2` is the share of lag carried by two-cycle flights, where the spread bed skips a takeoff
(`ρ = −0.69`, 14 settings). This note froze two in-sample fits and tested them on fresh runs:
- `f = 1 − 0.578 w2`, fitted on note 59's 23 pairs (RMS `×1.36` against `×1.45` for the constant 0.75);
- `w2 = 0.284 + 0.452 ln(X/X*_47) + 0.158 [3D] − 0.25 ln(gap/d)`, fitted on 39 spread runs (`R² = 0.59`).

Code and data:
- Predictions, committed at `19361ab` before any run started: `results/note61_predictions.json`.
- Runs: 12 fresh sharp/spread pairs. Within a pair only `kn` differs; the sharp partner sits at `X/X*_47 = 0.6`.
  Seeds 21 and 22. None of these settings was used before.
  - `runs/n61`, 2D: `Γ = 2.2, 2.4, 2.8, 3.3`, flight gaps `0.9–3.0 d`, 120 recorded cycles.
  - `runs/n61_3d`, 3D: `Γ = 2.2, 2.8`, 60 recorded cycles.
- Script: `analysis/f_w2_blind.py` → `results/f_w2_blind.json`. It uses note 59's per-flight booking.

## 1. Scores (11 valid pairs)

The pair `3D Γ = 2.8, s22` is invalid: its sharp partner's floor-load rise reads 43.

| prediction | result |
|---|---|
| B1: the settings-only law `f = 1 − 0.578 w2_pred` beats `0.75` | **fail**: RMS `×1.47` vs `×1.34` |
| B2: `f(w2)` with `w2` measured in the runs beats `0.75` | **fail**: `×1.54` vs `×1.34` |
| B3: `f` falls with `w2`, `ρ ≤ −0.40` | **fail, opposite sign**: `ρ = +0.51` |
| B4: `w2` predicted from the settings (`|Δ| ≤ 0.20` on `≥ 70%`, `ρ ≥ 0.5`) | **pass**: `10/12`, `ρ = 0.78` |

**Per setting**, measured `f` (seed 21, seed 22) against measured `w2`:

| setting | `f_obs` | `w2` |
|---|---|---|
| 2D `Γ = 2.2`, gap 2.0 d | `0.95`, `0.86` | `0.29`, `0.32` |
| 2D `Γ = 2.4`, gap 0.9 d | `0.52`, `0.94` | `0.74`, `0.57` |
| 2D `Γ = 2.8`, gap 3.0 d | `0.43`, `0.46` | `0.10`, `0.10` |
| 2D `Γ = 3.3`, gap 1.0 d | `0.71`, `0.79` | `0.44`, `0.30` |
| 3D `Γ = 2.2`, gap 1.5 d | `0.91`, `1.02` | `0.79`, `0.79` |
| 3D `Γ = 2.8`, gap 1.0 d | `0.84`, (`0.79`, invalid) | `0.70`, `0.73` |

## 2. What this means

- **`f` does not follow the share of two-cycle flights.** Two blind settings break the in-sample trend:
  - 2D at `Γ = 2.8` with a 3 d gap: hardly any two-cycle flights (`w2 = 0.10`), yet the lowest `f`
    (`0.43–0.46`);
  - 3D at `Γ = 2.2`: the most two-cycle flights (`w2 = 0.79`), yet `f ≈ 1`.

  Note 60's `ρ = −0.69` was a confound of the in-sample sets. The law is withdrawn.
- **`w2` itself is predictable from the settings** (B4). How often a spread bed skips a takeoff rises with
  `X/X*`, is higher in 3D, and falls with the flight gap. That is a usable description of the spread regime's
  flight pattern, but it does not carry `f`.
- **`f` really does vary between settings.** With 120 recorded cycles, the 2D seeds agree within about 10% at
  three of four settings. The setting means run from `0.45` to `0.96`. This is not run noise.
- **The constant still wins.** The blind geometric mean is `f = 0.74`, and `0.75` has RMS `×1.34`. This is the
  third set of fresh runs (notes 58, 59 and this one) whose average sits at `0.72–0.75`.
- Looked at after scoring, `f` is not monotonic in the flight gap alone (gap 3.0 d: `0.45`; 2.0 d: `0.90`;
  0.9–1.0 d: `0.70–0.84`). No candidate is registered from this.

## 3. Consequences

- Piece #5 does not move. Progress stays at about 80%: 4 pieces of law v8 explained out of 5.
- The give-back half of piece #5 now stands as follows:
  - `f = 0.75` is the best predictor on three blind sets;
  - per setting it ranges about `0.45–1.0`, beyond run noise;
  - no mechanism tested so far predicts that range. Tested and ruled out: the landing phase (58), high-flight
    collapse (59), the cage law's nonlinearity and flight merging (59), wall-layer packing (60), and the
    two-cycle-flight share (this note).
- **Usable side result:** `w2(settings)` passes blind (B4).
