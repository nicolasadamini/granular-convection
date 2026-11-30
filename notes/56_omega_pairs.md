# 56 — ω pairs at fixed X and Γ: the crossover is not a function of X and Γ alone at Γ = 3

Note 55 found that the takeoff jitter `SD(φ_T)` collapses on `X(Γ − 1)`, note 47's crossover variable. In its
runs, though, the ideal flight gap fell from 1.86 d to 1.00 d as `Γ` rose, so gap size and `Γ` were
confounded. Every note since 47 assumes `X*` depends on `X`, `Γ` and `D` only.

This note tests that directly. Each `(Γ, X, H, seed)` is run at two `ω`, with ideal flight gaps of 1.2 d and
4.8 d (a 4× larger plate amplitude `A`, with `kn` scaled to keep `X`).

Code and data:
- Predictions, committed at `72a5190` before any run started: `results/note56_predictions.json`.
- Runs: `runs/n56`, 24 runs.
  - `Γ = 2.0, 3.0` × gaps `1.2, 4.8 d` × `X/X*_47 = 0.7, 1.0, 1.4` × seeds 11, 12.
  - Settings: 2D, `N = 600`, `W = 20`, `μ = μw = 0.5`, `e = 0.8`.
- Script: `analysis/omega_pairs.py` → `results/omega_pairs.json`. It uses note 54's return-map measure,
  unchanged.

**Three readings were registered for the jitter ratio `R`** (large gap / small gap, geometric mean over the
12 pairs):
- **J1, my bet:** a fixed grain-scale height noise, read through the ball's cubic gap growth. `R ≈ 0.63`.
- **J2, note 47's assumption:** no `ω` dependence. `R ≈ 1`.
- **J3:** noise that scales with the bed's elastic compression. `R ≈ 2.5`.

## 1. Scores

| prediction | mark | result |
|---|---|---|
| J1: `R ∈ [0.50, 0.78]` | | **fail** |
| J2: `R ∈ [0.80, 1.25]` | | **fail, at the edge:** `R = 1.26` |
| J3: `R ∈ [1.8, 3.5]` | | **fail** |
| C1: more spread runs at the small gap | `≥ +2` (out of 12) | **fail**: `4` vs `4` |
| M2 repeat: `SD(ℓ)/(|s_b^ball| SD(φ_T)) ∈ [0.75, 1.5]` | `≥ 75%` | **fail**: `15/24`. All 12 small-gap runs are in the band, but only 3 of 12 large-gap runs (ratios `1.46–2.17`). |

**By `Γ`:**
- At `Γ = 2.0`, `R = 1.08`. The jitter barely moves with the gap, and the landing class is unchanged at
  `X/X* = 0.7` and `1.0`.
- At `Γ = 3.0`, `R = 1.46`. With the larger gap the jitter grows, and the bed spreads earlier:
  - `X/X* = 1.0`: sharp/between at 1.2 d, spread/spread at 4.8 d;
  - `X/X* = 0.7`: sharp/sharp at 1.2 d, between/sharp at 4.8 d.

  Both seeds agree in direction.

**Caveat on `X`.** `H` is measured at phase bin 0 of the first recorded cycle. In the softest large-gap runs the
bed is still dilated there, so `H` (and therefore `X`) reads up to `1.44×` its target: `G30_g48_x140` and
`G30_g48_x100_s11`. `R` is computed per pair regardless, as registered. Among the pairs whose measured `X` match
within 5%, the `Γ = 3` direction is the same (`G30_x070`: `1.78`, `1.05`; `G30_x100_s12`: `1.34`).

## 2. What this changes

1. **My J1 reading is wrong.** A bigger flight does not shrink the phase jitter. So the jitter is not a fixed
   grain-scale height noise seen through the ball's gap growth.
2. **Note 47's `X*(X, Γ)` holds at `Γ = 2` but not at `Γ = 3`.**
   - At `Γ = 2`, changing `ω` (and the gap in grain diameters) at fixed `X` leaves the crossover in place
     within the seed scatter.
   - At `Γ = 3`, a 4× bigger gap moves the spread onset from `X/X*_47 ≈ 1.2–1.4` (as in note 55) down to
     `≈ 1.0`. That is a shift of roughly 20–30% in `X`.
   - All of note 47's calibration used `ω = 2`, where the gap at `Γ = 3` is 1.8 d. The law is missing a weak
     dependence on the gap in grain diameters, `A/d`, at high `Γ`.
3. **The amplification `SD(ℓ) ≈ 1.2 |s_b^ball| SD(φ_T)` is not general.**
   - It holds when the gap is 1.0–1.9 d (note 55, and the 12 small-gap runs here).
   - At 4.8 d the landing scatters `1.5–2.2×` more than the exact ball's slope at the 0.3 d crossing implies.
   - The qualitative chain survives: takeoff jitter, then landing scatter, then spread floor load. The jitter
     still rises with `X` at every gap. The factor between jitter and scatter does not survive.

## 3. Consequences

- **Piece #5 stays partial.** Its `X*` half now has:
  - a qualitative mechanism, takeoff jitter amplified into landing scatter (notes 54–55);
  - a law in `X(Γ − 1)` that holds at `Γ ≤ 2.5` across `ω`;
  - a known missing dependence on the gap in grain diameters at `Γ = 3` (this note).
- Progress: about 80%, down from 82%. Note 55's quantitative chain does not carry over to large gaps, and the
  `X*(X, Γ)` form needs a third variable at high `Γ`. The anchor stays 4 pieces explained out of 5.
- **Next steps:**
  - The jitter's source is still unknown. It is not landing memory (note 54), not a grain-scale height noise
    (this note), and not purely elastic compression (J3 fails).
  - A direct look at what varies from one takeoff to the next would narrow it down: launch velocity, the
    bed's internal dilation at takeoff, or the floor contact count. These quantities are in the `.pstrobe`
    frames already.
