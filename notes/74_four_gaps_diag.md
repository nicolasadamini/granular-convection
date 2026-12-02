# 74 — Diagnosis and candidate physical closures for the four remaining gaps in Law v9

After Notes 70–73, four localized physical gaps remained in Law v9:

1. **Finite container width `W` and cylinder radius `R` on sharp beds:** Piece 4 used hydrostatic
   overburden `(H − z')` regardless of box width or cylinder radius, overpredicting drift in narrow boxes
   (`W = 10–12`) and small cylinders (`R = 5 d`).
2. **2D vs 3D free dilation `A_free` in Piece 5B (`dil_J4`):** Note 70 showed that sharing one constant
   `A_free = 0.2174` across 2D and 3D underpredicted wide/low-`μw` 3D dilation (`0.107` observed vs `0.067`
   predicted at `3D W = 15, μw = 0.30`).
3. **Low-`Γ` ultra-stiff rebound give-back drop (`Γ ≤ 2.1, kn ≥ 1.5e6`):** Note 53 and Note 70 found lower
   observed give-back (`E_obs = 0.25–0.33` vs `0.47–0.56`) on ultra-stiff low-`Γ` runs.
4. **Low grain-grain friction (`μ ≤ 0.25`):** Note 50 left an absolute give-back RMSE of `0.175` at
   `μ ≤ 0.25` (overpredicting drift on slippery 2D grains such as `q36/mu01` and `gb50_mu15`).

Script & output: `analysis/four_gaps_diag.py` → `results/four_gaps_diag.json`.
All evaluations in this note are strictly retrospective/diagnostic on the existing archive; every adopted
refinement is pre-registered for blind 2D/3D testing in Note 75.

---

## 1. Gap 1 — Finite-width Janssen silo overburden in Piece 4 (zero new parameters)

In Note 50, the overburden wall-clamping ratio `R_hold` integrated the hydrostatic vertical stress
$\sigma_{yy}(z') = \rho g (H - z')$ over $z' \in [0, z]$. In a container of finite hydraulic diameter
$D_h$ ($D_h = W$ for a 2D or 3D slab; $D_h = R = W/2$ for a vertical 3D cylinder of radius $R$), Janssen
silo arching caps the vertical overburden stress at:

$$\sigma_{yy}(z') = \rho g \, z_{\text{silo}} \left(1 - e^{-(H - z') / z_{\text{silo}}}\right),
\qquad z_{\text{silo}} = \frac{D_h}{2 K_0 \min(\mu_w, \mu, \mu_s)}$$

using the exact same $K_0 = 0.5067$ and $\mu_s = 0.35$ already in Note 50 (**zero new parameters**).
Replacing $H - z'$ by $\sigma_{yy}(z') / (\rho g)$ inside Piece 4's integral directly reduces `R_hold`
(raising `E` and lowering drift) in narrow boxes and small cylinders while recovering Note 50 verbatim as
$D_h \to \infty$.

Retrospective archive comparison (zero refitting):

| Model variant | 139-corpus RMS (med) | `blind6` RMS | 3D cylinders `cyl` (`n = 8`) | 2D `width` (`n = 6`) |
|---|---:|---:|---:|---:|
| Law v8 (fitted baseline) | ×1.319 (×1.00) | ×1.250 | ×1.377 | — |
| Law v9 (frozen, Note 69) | ×1.320 (×1.00) | ×1.121 | ×1.360 (×1.21) | ×1.228 |
| Law v9 + silo overburden (Gap 1) | ×1.306 (×0.96) | ×1.156 | ×1.276 (×1.07) | ×1.221 |
| Law v9 + silo + porosity `dil` (Gaps 1+2) | ×1.304 (×0.95) | ×1.156 | ×1.253 | ×1.221 |
| Law v9 + silo + porosity + `μ`-cage + `ΔL_sp` | **×1.298 (×0.98)** | ×1.146 | **×1.252** | **×1.192** |

Detail on the cylinder radius series (`G = 3, ω = 4, H = 26, μw = 0.5`) and 2D width series (`G = 3, ω = 2,
H = 29.5`):
- `cyl/c_R5` (`D_h = 5 d`): `D_obs = 0.030`, Law v9 `0.053` → silo `0.042` (`×1.79` → `×1.42`).
- `cyl/c_ref` (`D_h = 8 d`): `D_obs = 0.043`, Law v9 `0.056` → silo `0.049` (`×1.31` → `×1.15`).
- `cyl/c_R11` (`D_h = 11 d`): `D_obs = 0.052`, Law v9 `0.058` → silo `0.054` (`×1.12` → `×1.03`).
- `width/w_W12` (`D_h = 12 d`): `D_obs = 0.192`, Law v9 `0.247` → silo `0.227`.
- Height bands (`giveback_profile.json`) remain unchanged (`0.1097` → `0.1103` on 160 interior bands;
  `0.1244` → `0.1249` on 237 all bands).
- On Yamada & Katsuragi (`d = 0.8 mm, μw = 0.5, sharp`), silo overburden moves the small-cylinder ratio
  (`R = 16.5 mm`, `20.6 d`) from `×0.858` to `×0.812` while leaving `R = 75 mm` (`93.8 d`) unchanged
  (`×0.461` → `×0.456`), in the same direction as the experiment though accounting for only a small part of
  their `R^0.41` trend.

Note that a naive continuity factor `(1 − λ_c / D_h)` on flight lag `L` degraded the 100 sharp corpus runs
(`×1.216` → `×1.232` at `λ_c = 2 d`), so `L` is left untouched and only the exact silo overburden is kept
in Piece 4.

---

## 2. Gap 2 — Packing-fraction scaling of 2D vs 3D free dilation `A_free`

A 3D random sphere packing ($\phi_{3D} \approx 0.60$) has lower solid fraction and more accessible void
space than a 2D random disk packing ($\phi_{2D} \approx 0.82$). Scaling free landing dilation inversely
with solid fraction, $A_{\text{free}, D} = A_0 / \phi_D$, fixes the 3D free-dilation prefactor from the
existing 2D value with no free fit:

$$A_{\text{free}, 2D} = 0.2174, \qquad
A_{\text{free}, 3D} = 0.2174 \times \frac{0.82}{0.60} = 0.2971$$

Re-optimizing only the 3D Janssen clamping length on the in-sample `n64 + n65` pairs shifts `L_3D` from
`36.5 d` to `44.0 d` (closer to `L_2D = 62.0 d`). Evaluation across in-sample and out-of-sample pools:
- In-sample 3D (`n64 + n65`, `n = 12`): `dil` RMS `0.0111` → **`0.0098`**.
- Retrospective `n67 + n70` 3D (`n = 12`): `dil` RMS `0.0175` → **`0.0134`** (24% error cut).
- Retrospective `n67 + n70` all (`n = 26`): `dil` RMS `0.0151` → **`0.0131`**.

---

## 3. Gap 3 — Low-`Γ` ultra-stiff rebound audit (left unparameterized)

Inspecting the phase-resolved floor force and Lagrangian trajectory `D_L(φ)` on `runs/lowg53*` and
`n70_3d_W18_mw50_G21_sharp` confirms the physical mechanism behind the low-`Γ` stiff-bed give-back drop:
ultra-stiff beds (`kn ≥ 1.5e6`, `φ_w ≤ 11°`, peak floor overload `pk = 14.5–17.6 Mg`) undergo a brief
high-overload impact pulse followed two phase bins later by a secondary post-landing slip drop
(`drop@38–42`), lowering `E_obs` to `0.25–0.34` (vs `E_v9 = 0.47–0.56`).

However, on `lowg53` excluding the non-convective `μ = 0.15` run (`n = 9`), frozen Law v9 already gives
drift RMS `×1.367` (median `×1.06`). Testing a smooth shock factor `exp(−c · (1 − w_sp) · j_qs² ·
max(0, 0.35 − φ_w))` degraded `kn = 5e5` (`×1.24 → ×1.51`) and worsened overall `lowg53` RMS (`×1.367 →
×1.491`). Rather than overfitting two ultra-stiff settings with a sharp `kn`-cutoff, we leave Gap 3
unparameterized and include a fresh low-`Γ` stiff/soft probe in Note 75 to test whether the `E` split
reproduces cleanly at a new setting.

---

## 4. Gap 4 — Frictional cage-locking at low grain friction `μ ≤ 0.25` (zero new parameters)

In Note 50 (`E = 1 / (1 + R_cage + R_hold)`), wall clamping `R_hold ∝ min(μw, μ, μ_s)²` vanished as
`μ → 0`, whereas flight cage-breaking `R_cage = (z/H) · L / (d/2)` had no `μ` dependence. Physically,
slippery grains (`μ → 0`) cannot interlock into shear-resistant cages on landing either. Multiplying
`R_cage` by the same frictional interlocking factor $(\min(\mu, \mu_s)/\mu_s)^2$ (with Note 50's existing
$\mu_s = 0.35$, **zero new parameters**):

$$E(z, H, W) = \frac{1}{1 + \left(\min\left(\frac{\mu}{\mu_s}, 1\right)\right)^2 \frac{z}{H}\frac{L}{d/2} + R_{\text{hold}}^{\text{silo}}(z, H, D_h)}$$

leaves every `μ ≥ 0.35` prediction strictly identical while cutting give-back RMSE sharply across all 30
existing varying-`μ` runs (`q36`, `gb50`, `ko50_gb`, `lowg53`):
- All 30 varying-`μ` runs: RMSE `0.1484` → **`0.1134`** (with silo: `0.1182`).
- Low-friction `μ ≤ 0.25` (`n = 13`): RMSE `0.1753` → **`0.0909`** (with silo: **`0.0880`**, 50% error cut).
- Representative points: `q36/mu01` (`μ = 0.10`) `E_obs = 0.97`, old `0.73` → `0.90`; `ko50_mu015`
  (`μ = 0.15`) `E_obs = 0.79`, old `0.63` → `0.79`; `q36/mu02` (`μ = 0.20`) `E_obs = 0.67`, old `0.57` →
  `0.67`.

---

## 5. Next step (Note 75)

Pre-register and run a fresh blind 2D/3D DEM test targeting all three adopted refinements (`E_silo` on
narrow vs wide slabs and 3D cylinders, porosity-scaled `A_free,3D = 0.2971` on fresh 3D low-`μw` spread
pairs, and `R_cage(μ)` on fresh 2D/3D `μ = 0.15–0.22` runs) plus a clean low-`Γ` stiff/soft probe.
