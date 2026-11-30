# 57 — A disorder-free 1D elastic column jitters everywhere: it has no X* crossover

Notes 54–56 traced the `X*` crossover to cycle-to-cycle jitter in the bed's takeoff phase. That jitter has no
memory of the last landing, and its source is unknown. This note asks whether a perfectly ordered elastic
column, with elasticity and inertia but no granular disorder, produces it.

The test column is note 44's chain, calibrated on drop tests only:
- 28 layers;
- layer stiffness `k = 0.4 kn` and dashpot `c = ζ√(2k)` with `ζ = 0.3`;
- it pushes but never pulls.

Code and data:
- Predictions, committed at `6a1c7cd` before any run: `results/note57_predictions.json`.
  - The only earlier output was a 2-cycle format check of the new per-cycle mode.
  - That mode was added to `sim/chain.c` in the same commit. It prints, per phase bin, the bottom-layer gap
    and the plate force; the dynamics are unchanged.
- Script: `analysis/chain_jitter.py` → `results/chain_jitter.json`.
  - 81 chain runs, each 300 cycles with the first 100 skipped, about 12 s in total.
  - Measures as in note 54: 0.3 d takeoff and landing crossings, and the floor-load rise.

## 1. Scores

| prediction | result |
|---|---|
| P1: the chain jitters (`SD(φ_T) > 10°` somewhere, `X/X*_47 ≤ 2.5`) at every `Γ` | pass, but trivially: it jitters at every grid point |
| P2: chain onset within `[0.7, 1.4] × X*_47` | **fail**: the onset is at the lowest grid point, `0.5`, at every `Γ` |
| P3: onset ratio across `Γ` `≤ 1.5` | passes only because every onset sits on the grid floor |
| P4: larger gap gives an earlier onset at `Γ = 3` | **fail**: both onsets are at `0.5` |
| P5: no landing memory below onset | **cannot be scored**: there is no run below onset |
| P6: damping `ζ = 0.1–0.6` does not move the onset | passes only because every onset sits on the grid floor |

**What the chain does.**
- Already at `X = 0.5 X*_47`, the takeoff jitters by `14–56°` (`26–37°` at `ζ = 0.3`), and the floor-load class is
  between or spread at every `Γ`. No run on the whole grid jitters less than `11.6°`.
- The landing-memory slope stays small (`|s_m| ≤ 0.34`), as in the DEM beds.
- The flight height changes from cycle to cycle. For example, at `Γ = 2`, `X = 0.5 X*` the peak gap reads
  `1.42, 1.24, 0.72, 1.50, 1.90 d` over five cycles, and the bottom layer sometimes re-bounces after landing.

So the chain's irregularity is a property of the whole column, not only of its bottom layer.

**A post-hoc damping check** (not registered): at `Γ = 2` and `3`, `ζ = 1, 2, 4` and `X/X* = 0.5, 1, 2`.
- The chain becomes regular only at a few isolated points (`SD(φ_T) < 1°`).
- Those points do not form a monotonic threshold in `X`.

## 2. What this means

- **An ordered elastic column is not a model of the sharp regime.** The DEM beds below `X*` are more regular
  than any 1D chain tried here. Something in the granular bed kills the column's irregular rebound below `X*`.
  - Note 44 found the chain rebounds more than the beds (`e_eff` 0.47–0.50 against 0.31).
  - A dashpot cannot reproduce the bed's dissipation (no `ζ` from 0.1 to 4 gives a clean threshold).
  - In 2D or 3D, impact energy can spread into many transverse modes and contacts. A 1D chain cannot do
    that.
- **It is not grain friction.** In the existing `Γ = 3` 2D runs at `X/X*_47 = 0.6–0.8`, beds with `μ = 0` to
  `0.3` are all sharp, with takeoff jitter `5–7°`, like `μ = 0.5`. This is descriptive and looked at after the
  chain result.
- **The 1D-column route to deriving `X*`, suggested in review, is closed in this form.** `X*` needs a
  multi-dimensional dissipation mechanism, or an effective bulk damping measured from the DEM rather than
  from contact dashpots.

## 3. Consequences

- Piece #5 does not move. Progress stays at about 80%: 4 pieces of law v8 explained out of 5, the fifth
  partial.
- The `X*` half now has:
  - an empirical law `X0/(Γ − 1)`, which holds across `ω` at `Γ ≤ 2.5` (notes 55–56);
  - a qualitative chain: takeoff jitter, then landing scatter, then spread floor load;
  - a known missing gap-size dependence at `Γ = 3` (note 56);
  - no derivation, since neither landing memory (54), grain-scale noise (56) nor a 1D column (this note)
    produces it.
- The give-back factor `f` is the other open half. It acts directly on the law's drift predictions.
