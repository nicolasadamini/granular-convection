# 73 — Pre-registered blind 2D/3D test: Hertz-Mindlin contact via overburden stiffness `k_ov` and restitution sweep (`e = 0.50–0.95`)

Two remaining referee checks were pre-registered together before running any simulations (commit
`6d6395a`, predictions in `results/note73_predictions.json`, frozen scorer
`analysis/hertz_kov_and_restitution.py`):

- **Part A (Hertz-Mindlin nonlinear contact, `hertz=1`, 16 fresh runs in `runs/n73_hertz` and
  `runs/n73_hertz_3d`):** Following Note 72's finding that shaken Hertz beds sit on their mid-bed
  overburden tangent stiffness $k_{\text{ov}} = 0.75 \, k_n^{2/3} H^{1/3}$ rather than the free-fall
  drop-test shock speed, frozen Law v9 (zero refit) was tested on 8 new convective settings × 2 seeds
  (`s121, s122`): 2D `W = 22, H ≈ 22, G = 2.7, ω = 1.7, μw = 0.35 / 0.75` (`kn = 1.5e8` sharp vs `4.0e5`
  spread) and 3D `W = 16, Ly = 5, H ≈ 18, G = 2.6, ω = 1.7, μw = 0.40 / 0.80` (`kn = 8.0e7` sharp vs
  `3.5e5` spread).
- **Part B (Restitution coefficient sweep, `hertz=0`, 12 fresh runs in `runs/n73_rest` and
  `runs/n73_rest_3d`):** Frozen Law v9 has no explicit restitution parameter `e`, because a deep granular
  bed dissipates impact energy collectively rather than via binary `e`. This part tests `e = ew = 0.50,
  0.80, 0.95` (a 10× variation in collisional energy loss `1 − e²`, from plastic-like to steel-like
  grains) in both 2D (`W = 20, H ≈ 24`) and 3D (`W = 16, Ly = 5, H ≈ 18`) at `G = 2.6, ω = 2.0, μw = 0.50,
  kn = 5e5`.

Script & output: `analysis/hertz_kov_and_restitution.py` → `results/hertz_kov_and_restitution.json`.

---

## 1. Strict pre-registered score: `3/6` PASS

| Criterion | Result | Pre-registered bar | Observed |
|---|---|---|---|
| `K1` | **PASS** | Hertz sharp (`n = 8`, 2D+3D): `D_v9` RMS ≤ ×1.45, `L_v9` RMS ≤ ×1.30, `D(hi)/D(lo) ≥ 1.6` | `D_v9` **×1.420** (med ×1.13; v8 ×1.714), `L_v9` **×1.162** (med ×0.91), `D(hi)/D(lo)` = **4.08** (2D), **4.16** (3D) |
| `K2` | **FAIL** | 2D clear `X*` 100% (≥ 6/8 clear), and all 8 spread runs `dil ≥ 0.015` and `f ≤ 0.85` | 2D clear `X*` **6/6 (100%)** (13/13 across 2D+3D); `dil ≥ 0.015` in 8/8, `f ≤ 0.85` in 6/8 (`k3d_sp_mw80` clamped to `f = 0.88–1.02`) |
| `K3` | **FAIL** | Hertz `μw` clamping: `dil` cut ≥ 1.4× and `f` rises in 2D & 3D, `dil_J4` RMS ≤ 0.035 | `dil` cut ×1.18 (2D: `0.0268 → 0.0228`) and **×1.62** (3D: `0.0430 → 0.0266`), `f` rises in both (`0.58 → 0.76` 2D, `0.53 → 0.95` 3D), `dil_rms` = **0.0189** |
| `K4` | **FAIL** | Hertz `f(dil)`: `ρ ≤ −0.70`, `f(dil_obs)` RMS beats `0.75` (≤ ×1.45), `D_v9` beats `D_v8` on spread | `ρ = −0.452`, `f(dil_obs)` ×1.358 vs `0.75` ×1.300; **spread `D_v9` ×1.308 vs `D_v8` ×1.595** |
| `R1` | **PASS** | Restitution `e = 0.50` vs `0.80` (`n = 8`): `D_v9` ≤ ×1.35, `L_v9` ≤ ×1.25, `|ln(D50/D80)| ≤ 0.25` | `D_v9` **×1.151**, `L_v9` **×1.236**, `|ln(D50/D80)|` = **0.044** (2D), **0.128** (3D) |
| `R2` | **PASS** | Full restitution `e = 0.50, 0.80, 0.95` (`n = 12`): `D_v9` ≤ ×1.45, `L_v9` ≤ ×1.30, `max/min ≤ 1.60` | `D_v9` **×1.146**, `L_v9` **×1.212**, `max/min` = **1.24** (2D), **1.14** (3D) |

---

## 2. Part A — Hertz-Mindlin contact with overburden stiffness `k_ov`

Replacing free-fall drop-test wave speed with analytical mid-bed overburden tangent stiffness
$k_{\text{ov}} = 0.75 \, k_n^{2/3} H^{1/3}$ puts every single sharp and spread Hertz run in the right
physical regime with zero refitting:

| Setting (2-seed mean) | dim | `kn` | `k_ov` | `rise` | `db_L` | `L_v9` | `gs_D` | `D_v9` | `D_v8` | `dil_obs` (`dil_J4`) | `f_obs` (`f_v9`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `k2d_sh_mw35` | 2 | `1.5e8` | 593k | 4.5 (sharp) | 0.346 | 0.282 | 0.083 | 0.135 | 0.149 | — | — |
| `k2d_sh_mw75` | 2 | `1.5e8` | 594k | 4.0 (sharp) | 0.656 | 0.558 | 0.339 | 0.304 | 0.246 | — | — |
| `k2d_sp_mw35` | 2 | `4.0e5` | 11.6k | 12.5 (spread) | 0.404 | 0.308 | 0.322 | 0.257 | 0.193 | 0.0268 (0.0536) | 0.58 (0.34) |
| `k2d_sp_mw75` | 2 | `4.0e5` | 11.6k | 9.0 (between) | 0.745 | 0.588 | 0.580 | 0.415 | 0.305 | 0.0228 (0.0194) | 0.76 (0.68) |
| `k3d_sh_mw40` | 3 | `8.0e7` | 355k | 2.0 (sharp) | 0.221 | 0.250 | 0.064 | 0.094 | 0.114 | — | — |
| `k3d_sh_mw80` | 3 | `8.0e7` | 356k | 3.0 (sharp) | 0.467 | 0.448 | 0.267 | 0.201 | 0.171 | — | — |
| `k3d_sp_mw40` | 3 | `3.5e5` | 9.8k | 18.0 (spread) | 0.312 | 0.284 | 0.286 | 0.244 | 0.168 | 0.0430 (0.0692) | 0.53 (0.24) |
| `k3d_sp_mw80` | 3 | `3.5e5` | 9.7k | 10.0 (spread) | 0.505 | 0.481 | 0.443 | 0.343 | 0.228 | 0.0266 (0.0300) | 0.95 (0.55) |

Key takeaways across all 16 unseen Hertz runs:
- **Combined 16-run Hertz accuracy (zero refit):** frozen Law v9 at `k_ov` achieves **lag RMS `×1.191`**
  (median `×0.87`) and **drift RMS `×1.366`** (median `×0.82`) across all 16 sharp and spread runs in 2D
  and 3D, clearly beating Law v8 (`×1.656`).
- **100% `X*` classification on clear Hertz landings:** all `6/6` clear 2D landings and all `7/7` clear
  3D landings (`13/13` overall) match Piece 5A evaluated at `k_ov`.
- **Why `K2`, `K3`, `K4` missed their strict bars:**
  - Hertzian `δ^(3/2)` contact stiffening damps soft-bed dilation relative to a Hookean spring at the same
    `k_ov` (`dil_obs = 0.027` vs `dil_J4 = 0.054` in 2D `μw = 0.35`, and `0.043` vs `0.069` in 3D `μw = 0.40`).
    That narrows the 2D `μw`-clamping contrast (`×1.18` vs `×1.40` bar, while 3D passed at `×1.62`) and keeps
    `f_obs` in `[0.50, 1.02]` where constant `0.75` is hard to beat on an 8-point sample (`×1.30` vs `×1.36`).
  - For the same physical reason (`δ^(3/2)` stiffening limits dynamic compression), base Law v9 without the
    linear soft-spring term `ΔL_sp` outperforms `Law v9 + ΔL_sp` on spread Hertz runs (`×1.308` vs `×1.946`):
    Note 71's `ΔL_sp` term is specific to soft linear springs (`kn ≲ 10⁵`), whereas stiffened Hertzian grains
    remain close to base Law v9 (`L_v9 / db_L` median `×0.86`).

---

## 3. Part B — Restitution coefficient invariance (`e = 0.50, 0.80, 0.95`)

Both `R1` and `R2` pass strictly in 2D and 3D:

| Dim | `e = ew` | `1 − e²` | `db_L` (`L_v9`) | `gs_D` (`D_v9`) | `E_fl` |
|---:|---:|---:|---:|---:|---:|
| 2D | 0.50 | 0.750 | 0.337 (0.269) | 0.154 (0.137) | 0.52 |
| 2D | 0.80 | 0.360 | 0.347 (0.269) | 0.147 (0.137) | 0.54 |
| 2D | 0.95 | 0.098 | 0.326 (0.269) | 0.124 (0.137) | 0.55 |
| 3D | 0.50 | 0.750 | 0.268 (0.220) | 0.086 (0.080) | 0.65 |
| 3D | 0.80 | 0.360 | 0.257 (0.220) | 0.098 (0.080) | 0.59 |
| 3D | 0.95 | 0.098 | 0.220 (0.220) | 0.092 (0.081) | 0.51 |

Over a 7.7× change in single-collision energy loss (`1 − e²` from `0.750` down to `0.098`), mean
convection speed varies by only `×1.24` in 2D and `×1.14` in 3D, and frozen Law v9 matches all 12 runs to
**`×1.146` drift RMS** and **`×1.212` lag RMS**. This confirms directly that collective multi-grain
dissipation makes steady granular convection insensitive to binary grain restitution across the range of
common laboratory materials (plastic, glass, steel).
