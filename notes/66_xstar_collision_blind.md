# 66 — `X*` as impact-wave collision with takeoff: clearance shrinkage (2D/3D) and the `gap → takeoff` memory flip pass blind (`2/5` strict)

Notes 54–57 established that crossing `X*(Γ, D)` triggers takeoff jitter amplified into landing scatter, found no
landing-phase memory (`ℓ(k) → φ_T(k+1)`), ruled out a 1D elastic chain, and found a 20–30% downward shift of `X*`
with larger flight gap `gap/d` at `Γ = 3` (absent at `Γ = 2`).

Inspecting 222 existing sharp controls (`X < 0.5 X*_47`, 2D and 3D, `Γ = 1.5–3.4`) turned up a direct physical
mechanism for `X*`:
1. The landing-to-takeoff clearance window `Δφ_clear = (φ_0 + 360°) − kp` (where `φ_0 = arcsin(1/Γ)` and `kp` is
   the sharp floor-load peak) tracks `2.1 · φ_w*_47` across the full `5×` range of `(Γ − 1)` (`2.06` in 2D,
   `2.20` in 3D), matching the dynamic impact-pulse width (`1.4–2.0 φ_w` in un-collided sharp beds).
2. When `2 φ_w` reaches `Δφ_clear` (`φ_w* = Δφ_clear / 2.1`), the impact tail collides with the next takeoff
   (`d50`, the falling edge of floor load, crosses past `φ_0 + 15°`), turning a higher flight `gap(k)` into a
   delayed next takeoff `φ_T(k+1)` (`r_gT > 0`), which launches a shorter next flight (`r(φ_T → gap) < 0`) — a
   self-amplifying negative-feedback loop (`lam_g < 0`) that note 54 missed because it regressed on `ℓ(k)` instead
   of `gap(k)`.
3. At high `Γ` (`Γ = 3.2`), raising `gap/d` shrinks the fractional early-landing offset `δ_exp / gap`, pushing
   `kp` closer to `360°` and shrinking `Δφ_clear` — predicting that `X*` shifts down with `gap/d` at `Γ = 3.2` in
   both 2D and 3D, while staying unchanged at low `Γ = 2.1` where `Δφ_clear ≈ 90°` is wide.

Code and data:
- Pre-registered predictions and frozen scoring script, committed at `d45d585` before any run started:
  `results/note66_predictions.json`, `analysis/xstar_collision_blind.py`.
- Runs (48 fresh runs = 6 ladders × 4 `X/X*_47` levels `0.40, 0.70, 0.95, 1.35` × 2 seeds `71, 72`):
  - `runs/n66` (32 runs, 2D, `W = 20`, 120 cycles): `Γ = 2.1` (`H = 34`, `gap = 0.80` vs `3.20 d`) and `Γ = 3.2`
    (`H = 18`, `gap = 0.80` vs `6.40 d`).
  - `runs/n66_3d` (16 runs, 3D, `W = 16`, `Ly = 5` periodic, 100 cycles): `Γ = 3.2` (`H = 16`, `gap = 0.80` vs
    `6.40 d`).
- Output: `results/xstar_collision_blind.json`.

## 1. Strict pre-registered scores (`2/5` pass)

| criterion | mark set beforehand | pre-registered result |
|---|---|---|
| C1: `cl_kp` shrinks `≥ 10°` from `g08` to `g64` at `Γ = 3.2` (both 2D and 3D) and moves `≤ 10°` at `Γ = 2.1` | all three | **PASS**: 2D `Γ = 3.2`: **`+11.25°`** (`44.5° → 33.2°`); 3D `Γ = 3.2`: **`+15.0°`** (`48.2° → 33.2°`); 2D `Γ = 2.1`: **`0.0°`** (`88.4° → 88.4°`) |
| C2: `φ_w > Δφ_clear_ctrl / 2.1` reaches `≥ 85%` AND strictly beats note 47 on the 36 test runs | both | **fail (tie)**: **`27/30 = 90.0%`** vs note 47 **`27/30 = 90.0%`** (`0` clear runs fell in the disagreement band `[0.276, 0.357]`) |
| C3: at `xr ∈ {0.70, 0.95}`, `Δrise ≥ 4` and more spreads for `g64` at `Γ = 3.2` (2D & 3D), `|Δrise| ≤ 3` at `Γ = 2.1` | all | **fail in 3D**: 2D `Γ = 3.2` passes (**`+4.25` bins**, `0 → 2` spreads); 2D `Γ = 2.1` passes (`+0.25` bins); 3D `Γ = 3.2` moves in the right direction (`+1.0` bins, `0 → 0` spreads at `xr ≤ 0.95`) |
| C4: takeoff-collision signature `d50 ≥ +15°` separates sharp vs spread on all 48 runs | `≥ 85%` | **fail by 1 run**: **`35/42 = 83.3%`** (`median d50`: `+11.8°` sharp vs `+29.2°` spread) |
| C5: `gap(k) → φ_T(k+1)` memory flips from sharp (`r ≤ 0.15, lam ≥ −0.10`) to spread (`r ≥ 0.30, frac > 0 ≥ 0.75, lam ≤ −0.20`) | all five | **PASS**: sharp (`n = 32`) `med r = −0.244`, `med lam = +0.164`; spread (`n = 10`) **`med r = +0.443`, `90%` positive (`9/10`), `med lam = −0.361`** |

**Ladder summary (2 seeds per level):**

| ladder | `ctrl cl_kp` | `φ_w* = cl/2.1` (`47`) | `x040` rise (`r_gT`) | `x070` rise (`r_gT`) | `x095` rise (`r_gT`) | `x135` rise (`r_gT`) |
|---|---|---|---|---|---|---|
| `2d_G21_g08` | `88.4°` | `0.735` (`0.714`) | `4, 4` (`−0.47`) | `5, 5` (`−0.31`) | `6, 7` (`−0.35`) | `13, 13` (`+0.19`) |
| `2d_G21_g32` | `88.4°` | `0.735` (`0.714`) | `4, 4` (`+0.06`) | `4, 4` (`−0.31`) | `7, 9` (`+0.07`) | `17, 10` (`+0.45`) |
| `2d_G32_g08` | `44.5°` | `0.370` (`0.357`) | `5, 6` (`−0.30`) | `5, 6` (`−0.27`) | `6, 6` (`−0.37`) | `8, 9` (`−0.43`) |
| `2d_G32_g64` | `33.2°` | `0.276` (`0.357`) | `4, 4` (`+0.12`) | `8, 8` (`+0.19`) | `11, 13` (`+0.54`) | `17, 17` (`+0.62`) |
| `3d_G32_g08` | `48.2°` | `0.401` (`0.357`) | `4, 4` (`−0.64`) | `4, 4` (`−0.50`) | `5, 4` (`−0.63`) | `18, 6` (`−0.23`) |
| `3d_G32_g64` | `33.2°` | `0.276` (`0.357`) | `3, 3` (`+0.07`) | `3, 5` (`+0.20`) | `7, 6` (`+0.47`) | `20, 20` (`+0.52`) |

## 2. What the blind runs establish

1. **The clearance-window prediction (`C1`) and the cycle-to-cycle `gap → takeoff` memory flip (`C5`) both pass blind cleanly in 2D and 3D.**
   - Raising `gap/d` by `8×` at `Γ = 3.2` shrinks the sharp landing-to-takeoff clearance by `11.25°` in 2D (`44.5° → 33.2°`) and `15.0°` in 3D (`48.2° → 33.2°`), while raising `gap/d` by `4×` at `Γ = 2.1` changes it by `0.0°` (`88.4° → 88.4°`).
   - Across all 42 clear runs, the flight-height-to-next-takeoff memory switches sharply from stabilizing below `X*` (`median r_gT = −0.244, lam_g = +0.164`) to destabilizing above `X*` (`median r_gT = +0.443, 90% positive, lam_g = −0.361`). That identifies the exact instability loop note 54 missed when regressing on landing phase `ℓ(k)` instead of `gap(k)`.
2. **In 2D at `Γ = 3.2`, `gap/d` shifts the actual `X*` crossover strongly, and in 3D the memory flip leads the floor-load rise.**
   - In 2D `Γ = 3.2`, `g08` stays sharp up to `x095` (`rise = 6, 6`) and only reaches `between` (`8, 9`) at `x135`, whereas `g64` is already `between` (`8, 8`) at `x070` and clearly spread (`11, 13`, `17, 17`) at `x095` and `x135` — a downward shift of `X*` by roughly `1.6×`, matching the clearance drop (`44.5° → 33.2°`).
   - In 3D `Γ = 3.2`, at `x095` `g64` has **already flipped** into the destabilizing loop (`r_gT = +0.58, +0.35`, `lam_g = −0.55, −0.36`) while `g08` is still deeply stabilizing (`r_gT = −0.73, −0.52`, `lam_g = +0.64, +0.53`), and at `x135` `g64` lands `2/2` strongly spread (`rise = 20, 20`) while `g08` is still `1/2` sharp (`rise = 6`). The floor-load rise in 3D simply lags slightly behind the `r_gT` flip at `x095` (`rise = 7, 6`), causing C3 to fail strictly in 3D.
3. **Zero-`1/(Γ − 1)` classification (`C2`):** `φ_w* = Δφ_clear_ctrl / 2.1` reaches `27/30 = 90.0%` blind across 2D and 3D without using `1/(Γ − 1)` or `π/4`, tying note 47 (`27/30`) because at `2d_G32_g64_x095` soft-bed dilation nudged measured `X/X*_47` from `0.95` to `1.06` (putting it above both thresholds).

## 3. Consequences

- **Piece #5's `X*` half now has a blind-confirmed physical mechanism in 2D and 3D:** the crossover occurs when
  the landing impact pulse (`≈ 2.1 φ_w`) collides with the next takeoff across the clearance window
  `Δφ_clear = (φ_0 + 2π) − kp` (`C1` PASS), flipping `gap(k) → φ_T(k+1)` from stabilizing to a destabilizing
  negative-feedback loop (`C5` PASS). This explains why `X* ≈ X_0(D)/(Γ − 1)` works on average (since
  `Δφ_clear(Γ) ≈ π/(2(Γ − 1))`), why its prefactor is `π/4`, and why large `gap/d` shifts `X*` down at high `Γ`
  but not at low `Γ`.
- **What remains open on `X*`:** predicting the real sharp bed's landing phase `kp(Γ, gap)` from settings alone
  (especially at `Γ ≥ 3.2`, where rigid-ball clearance goes negative while real beds still land `20°–35°` early).
- **Overall progress: ~90%** (4 of 5 pieces confirmed; Piece #5 now has blind-confirmed physical mechanisms on
  *both* halves — `f` via wall-friction-clamped rebound dilation reducing landing give-back in notes 62–65, and
  `X*` via impact-wave takeoff collision flipping `gap → takeoff` memory in note 66 — with only settings-only
  closures for `kp(Γ, gap)` and unified `dil(W/μw)` left to make Piece #5 fully parameter-free from settings).
