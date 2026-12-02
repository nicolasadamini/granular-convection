# 75 — Pre-registered blind 2D/3D test of Note 74's four-gap refinements

Note 74 proposed three physical refinements to Law v9 (finite-width Janssen silo overburden in Piece 4,
2D/3D packing-fraction scaling of free dilation `A_free`, and frictional cage-locking at `μ ≤ 0.25`) and
left low-`Γ` ultra-stiff rebound unparameterized. This note runs a unified 26-run pre-registered blind
2D/3D DEM test across all four questions (13 unseen settings × 2 fresh seeds `s131, s132`).

- Pre-registration commit (strictly before launching any Note 75 simulation): `a463f5e`
  (`analysis/four_gaps_blind.py` + `results/note75_predictions.json`).
- Frozen scoring script & output: `analysis/four_gaps_blind.py` → `results/four_gaps_blind.json`
  (verified zero diff from `a463f5e` and verbatim reproducible across two runs).
- Raw runs: `runs/n75_2d` (12 2D runs, `cycles = 100`) and `runs/n75_3d` (14 3D runs, `cycles = 75`),
  all `hertz = 0, tcdiv = 20, pstrobe_every = 1`.

---

## Strict pre-registered scoreboard: `2/4` PASS

| Criterion | Question tested | Pre-registered result | Verdict |
|---|---|---|---|
| **G1** | Finite-width Janssen silo overburden in Piece 4 (8 sharp slab & cylinder runs) | `D` RMS `×1.434 → ×1.331`; all 4 narrow/wide orderings match (`2D E 0.42 > 0.36`, `D 0.177 < 0.302`; `3D cyl E 0.66 > 0.50`, `D 0.046 < 0.088`); `E` RMSE `0.0739 → 0.0798` | **FAIL** |
| **G2** | 3D porosity-scaled dilation (`A_3D = 0.2971, L_3D = 44.0`) + refined Law v9 (4 wide low-`μw` 3D pairs) | `dil` RMS **`0.0309 → 0.0159`** (`≤ 0.025`); spread drift RMS **`×2.575 → ×1.086`** | **PASS** |
| **G3** | Low-`Γ` ultra-stiff rebound probe (`Γ = 1.9, ω = 2.0`, `kn = 2e6` vs `3e5`) | `E(3e5) − E(2e6) = 0.376 − 0.309 = +0.068` (threshold `≥ 0.08`); `L_v9` RMS `×1.243` (`≤ 1.35`) | **FAIL** |
| **G4** | Zero-parameter low-`μ` frictional cage-locking `R_cage · (min(μ, 0.35)/0.35)²` (6 runs in 2D/3D) | `E` RMSE **`0.1655 → 0.0863`** (`≤ 0.12`); drift RMS **`×4.303 → ×2.836`** | **PASS** |

---

## 1. Part 1 (Gap 1) — Finite-width Janssen silo overburden (`G1`: FAIL)

Eight sharp runs comparing narrow vs wide 2D slabs (`W = 8` vs `28 d`, `H ≈ 33 d`, `Γ = 2.8, ω = 2.0`) and
small vs large 3D cylinders (`R = 4` vs `7 d`, `H ≈ 20 d`, `Γ = 2.8, ω = 2.5`):

| Setting | Seed | `H` | `gs_L` | `gs_D` | `E_obs` | `E_v9` | `E_silo` | `D_v9` | `D_silo` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `s2d_W8` | 131 | 33.14 | 0.287 | 0.173 | 0.397 | 0.359 | 0.442 | 0.233 | 0.203 |
| `s2d_W8` | 132 | 33.30 | 0.322 | 0.180 | 0.441 | 0.357 | 0.440 | 0.234 | 0.204 |
| `s2d_W28` | 131 | 32.33 | 0.491 | 0.324 | 0.341 | 0.368 | 0.393 | 0.228 | 0.219 |
| `s2d_W28` | 132 | 32.41 | 0.459 | 0.281 | 0.388 | 0.367 | 0.393 | 0.229 | 0.220 |
| `cyl_R4` | 131 | 20.29 | 0.132 | 0.051 | 0.615 | 0.580 | 0.667 | 0.081 | 0.064 |
| `cyl_R4` | 132 | 20.31 | 0.138 | 0.041 | 0.705 | 0.579 | 0.666 | 0.081 | 0.064 |
| `cyl_R7` | 131 | 19.70 | 0.178 | 0.091 | 0.491 | 0.591 | 0.643 | 0.077 | 0.067 |
| `cyl_R7` | 132 | 19.72 | 0.172 | 0.085 | 0.506 | 0.591 | 0.643 | 0.077 | 0.068 |

- **What passed (5 of 6 sub-checks):** Zero-parameter silo overburden improves tracked drift RMS from
  `×1.434` (`med ×1.09`) to **`×1.331`** (`med ×0.95`), matches the narrow-container give-back closely on
  both `s2d_W8` (`0.441` vs `0.419` observed) and `cyl_R4` (`0.667` vs `0.660` observed), and reproduces all
  four narrow-vs-wide directional shifts in 2D slabs (`E: 0.419 > 0.365`, `D: 0.177 < 0.302`) and 3D
  cylinders (`E: 0.660 > 0.499`, `D: 0.046 < 0.088`).
- **Why `G1` failed strictly (descriptive):** `E` RMSE ticked up slightly (`0.0739 → 0.0798`) solely
  because base Law v9 already overpredicted `E` on `cyl_R7` (`0.591` vs `0.499`), so raising `E` via silo
  arching pushed `cyl_R7` further to `0.643`.
- **Additional physical signal revealed (descriptive):** Flight lag `gs_L` itself drops markedly in narrow
  containers (`0.475 → 0.305`, `1.56×`, between `W = 28` and `W = 8` in 2D; `0.175 → 0.135`, `1.30×`,
  between `R = 7` and `R = 4` in 3D cylinders), whereas Law v9 predicts constant `L` (`0.360` in 2D,
  `0.191` in 3D). Finite-width suppression of drift in sharp narrow containers therefore acts through both
  silo overburden in `E` and bulk-upflow deceleration in `L`.

---

## 2. Part 2 (Gap 2) — 3D porosity-scaled free dilation (`G2`: PASS)

Four fresh wide, low-`μw` 3D sharp/spread pairs (`p3d_W18_mw35` at `W = 18, μw = 0.35, Γ = 2.8, ω = 2.0`,
`kn = 5e5 / 5e4`; `p3d_W20_mw30` at `W = 20, μw = 0.30, Γ = 2.6, ω = 1.8`, `kn = 5e5 / 3.5e4`):

| Pair | Seed | `H` | `dil_obs` | `dil_v9` | `dil_poros` | `f_obs` | `f_v9` | `f_poros` | `D_obs` | `D_v9` | `D_ref` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p3d_W18_mw35` | 131 | 18.49 | 0.1017 | 0.0678 | 0.0805 | 0.142 | 0.250 | 0.193 | 0.412 | 0.178 | 0.376 |
| `p3d_W18_mw35` | 132 | 18.53 | 0.1028 | 0.0676 | 0.0802 | 0.097 | 0.251 | 0.194 | 0.426 | 0.179 | 0.377 |
| `p3d_W20_mw30` | 131 | 16.12 | 0.1205 | 0.0979 | 0.1211 | 0.111 | 0.137 | 0.086 | 0.447 | 0.158 | 0.457 |
| `p3d_W20_mw30` | 132 | 16.21 | 0.1277 | 0.0973 | 0.1204 | 0.138 | 0.138 | 0.087 | 0.436 | 0.158 | 0.461 |

- Scaling `A_free,3D = 0.2174 × (0.82 / 0.60) = 0.2971` (with `L_3D = 44.0` from Note 64–65) cuts blind 3D
  dilation RMS in half: **`0.0309 → 0.0159`** (matching `p3d_W20_mw30` to `0.1208` vs `0.1241` observed).
- Combining porosity-scaled dilation with silo overburden and Note 71–72's frozen linear soft-bed lag term
  `ΔL_sp` (`C_sp = 67.0`) cuts blind 3D spread drift RMS from **`×2.575`** (base Law v9) to **`×1.086`**
  (median `×0.97`).

---

## 3. Part 3 (Gap 4) — Low-`μ` frictional cage-locking (`G4`: PASS)

Six unseen low-`μ` runs across 2D (`μ = 0.12, 0.18` at `Γ = 2.8, ω = 2.0, W = 20`) and 3D (`μ = 0.20` at
`Γ = 2.4, ω = 1.8, W = 16`):

| Setting | Seed | `H` | `lg_L` | `lg_D` | `E_lg` | `E_fl` | `E_v9` | `E_ref` | `D_v9` | `D_ref` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `m2d_mu12` | 131 | 29.51 | 0.179 | 0.0131 | 0.927 | 0.974 | 0.708 | 0.864 | 0.0816 | 0.0380 |
| `m2d_mu12` | 132 | 29.62 | 0.161 | 0.0041 | 1.025 | 1.026 | 0.708 | 0.863 | 0.0818 | 0.0383 |
| `m2d_mu18` | 131 | 25.79 | 0.270 | 0.0724 | 0.732 | 0.789 | 0.643 | 0.771 | 0.1175 | 0.0753 |
| `m2d_mu18` | 132 | 26.02 | 0.265 | 0.0734 | 0.723 | 0.767 | 0.640 | 0.769 | 0.1186 | 0.0763 |
| `m3d_mu20` | 131 | 16.78 | 0.206 | 0.0434 | 0.789 | 0.818 | 0.762 | 0.852 | 0.0459 | 0.0286 |
| `m3d_mu20` | 132 | 16.77 | 0.196 | 0.0453 | 0.769 | 0.804 | 0.762 | 0.852 | 0.0459 | 0.0285 |

- Zero-parameter frictional cage-locking `R_cage · (min(μ, 0.35)/0.35)²` cuts blind low-`μ` give-back RMSE
  in half (**`0.1655 → 0.0863`**, threshold `≤ 0.12`) and cuts drift RMS from **`×4.303`** to **`×2.836`**
  (driven mainly by near-arrested `m2d_mu12_s132` at `lg_D = 0.0041`; on the four convective `μ = 0.18–0.20`
  runs, drift RMS drops from `×1.408` to `×1.367`, hitting `m2d_mu18` at `0.0758` vs `0.0729` observed).

---

## 4. Part 4 (Gap 3) — Low-`Γ` ultra-stiff rebound probe (`G3`: FAIL)

Four unseen 2D runs at `Γ = 1.9, ω = 2.0, W = 20, H ≈ 25.8` comparing ultra-stiff `kn = 2.0e6` against
moderate `kn = 3.0e5`:

| Setting | Seed | `H` | `lg_L` | `L_v9` | `lg_D` | `D_v9` | `E_lg` | `E_fl` | `E_v9` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `r2d_stiff` | 131 | 25.74 | 0.070 | 0.094 | 0.0539 | 0.0457 | 0.231 | 0.272 | 0.513 |
| `r2d_stiff` | 132 | 25.71 | 0.071 | 0.094 | 0.0433 | 0.0456 | 0.386 | 0.394 | 0.513 |
| `r2d_mod` | 131 | 25.81 | 0.140 | 0.123 | 0.0842 | 0.0608 | 0.396 | 0.338 | 0.504 |
| `r2d_mod` | 132 | 25.89 | 0.113 | 0.123 | 0.0730 | 0.0612 | 0.356 | 0.342 | 0.503 |

- Ultra-stiff `kn = 2e6` gives lower mean `E_lg` (`0.309`) than moderate `kn = 3e5` (`0.376`), in the
  predicted direction, but seed-to-seed variance at `Γ = 1.9` (`0.231` vs `0.386` on `kn = 2e6`) leaves
  `ΔE = +0.068`, missing the pre-registered `0.08` bar by `0.012`.
- Meanwhile Law v9 lag RMS stays well within target at `×1.243` (`≤ 1.35`). Descriptively, frozen Law v9
  already predicts drift to **`×1.13`** on the two ultra-stiff runs (`0.0457` vs `0.0433–0.0539`) and
  **`×1.23`** across all four runs because lower `L_obs` and lower `E_obs` partially offset — supporting
  Note 74's decision to leave Gap 3 unparameterized.

---

## 5. Summary of physical status after Notes 70–75

Across the four targeted gaps of Note 74:
1. **3D porosity scaling of `A_free` (`G2` PASS)** and **zero-parameter `μ ≤ 0.25` frictional cage-locking
   (`G4` PASS)** are now blind-validated in 2D and 3D (cutting blind 3D `dil` RMS by 49%, blind 3D spread
   drift RMS from `×2.575` to `×1.086`, and blind low-`μ` give-back RMSE by 48%).
2. **Zero-parameter Janssen silo overburden in Piece 4 (`G1` FAIL on `E` RMSE by `0.006`, PASS on `D` RMS
   and all four narrow/wide orderings)** captures the narrow-container give-back shift (`s2d_W8`, `cyl_R4`)
   and reduces drift RMS on both the historical archive (`×1.320 → ×1.306`, `cyl ×1.360 → ×1.276`) and the
   blind test (`×1.434 → ×1.331`), while revealing that extreme confinement (`W = 8`, `R = 4`) also lowers
   flight lag `L` by `1.3×–1.6×`.
3. **Low-`Γ` ultra-stiff rebound (`G3` FAIL by `0.012`)** remains noisy seed-to-seed at `Γ = 1.9` and is
   already self-canceling in `D = L(1 − E)` (`×1.13–×1.23` under frozen Law v9), requiring no extra
   parameter.
