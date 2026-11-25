# 36 — The give-back does not come from the walls; the friction between grains changes it, differently in 2D and 3D

Note 35 left the give-back constant ℓ0 without a mechanism. The give-back happens in the last 0.05–0.10
cycle before the bed stops. This note tests, by switching things off or changing them, which ingredient
sets it. All runs use the quick mode of note 35:
- 2D, W = 20, N = 600 (H ≈ 29), Γ = 3, ω = 2 unless stated, μw = 0.5, kn = 5e5;
- 100 cycles, every cycle recorded, three seeds per setting;
- runs in `runs/quick` (reference) and `runs/q36`.

Analysis: `analysis/friction_windows.py` → `results/friction_windows.json`. It gives the lag, the
give-back E (middle band) and the tracked drift per setting, mean ± sd over seeds, and E by sixth of the
bed height. ℓ0 is fitted per setting to E(z) = 1/(1 + z·Aω/ℓ0) on the lower five sixths.

## 1. Wall friction switched off in a phase window
Phases in degrees of the plate's sin(ωt). At this setting the give-back starts at about 290–315° and the
bed stops at about 330–357° (note 35).

| wall friction off during | lag | E | drift | ℓ0 |
|---|---|---|---|---|
| nothing (reference) | 0.418 ± 0.016 | 0.38 ± 0.06 | −0.263 ± 0.030 | 11 |
| 300–330° (late fall) | 0.440 ± 0.012 | 0.32 ± 0.06 | −0.304 ± 0.035 | 9 |
| 270–330° (whole late fall) | 0.423 ± 0.015 | 0.39 ± 0.14 | −0.264 ± 0.070 | 13 |
| 330–30° (stop and the static kick after it) | 0.410 ± 0.012 | **0.56 ± 0.05** | **−0.181 ± 0.014** | 27 |
| 270–30° (all of it) | 0.405 ± 0.029 | **0.53 ± 0.06** | **−0.191 ± 0.020** | 24 |
| ω = 1.4: nothing / 270–30° | 0.78 / 0.79 | 0.33 / 0.37 | −0.52 / −0.49 | 15 / 18 |

- **The give-back does not need wall friction.** Without it over the whole late fall and the stop, the
  wall layer gives back as much or more.
- **Wall friction during the stop works against the give-back.** Removing it raises E from 0.38 to 0.56
  and doubles ℓ0. This is the static "kick" of note 09, which holds the wall layer down. Note 09's
  single run had found no effect of removing it; with three seeds the effect is clear at ω = 2. At ω = 1.4 it
  is within the scatter.
- Removing it in the late fall changes little. For 300–330° the drift grows ×1.16, in the same direction
  as note 09's ×1.45 (one seed, window 290–335°) but within the scatter here. For 270–330° nothing
  changes. So wall friction in the late fall gives back at most a small part of the lag.

## 2. Floor friction, restitution and friction between grains
| setting | lag | E | drift | ℓ0 |
|---|---|---|---|---|
| reference (μ = 0.5, e = 0.8, floor friction = μw) | 0.418 | 0.38 | −0.263 | 11 |
| frictionless floor | 0.450 | 0.35 | −0.294 | 11 |
| restitution e = 0.5 / 0.95 | 0.418 / 0.425 | 0.37 / 0.30 | −0.265 / −0.298 | 12 / 10 |
| grain friction μ = 0.8 | 0.379 | 0.33 | −0.254 | 11 |
| μ = 0.3 | 0.465 | 0.34 | −0.312 | 11 |
| **μ = 0.2** | 0.361 | **0.67** | **−0.119** | **43** |
| **μ = 0.1** | 0.183 | **0.96** | **−0.002** | **≈ 400** |

- **In 2D, the friction between grains sets ℓ0.** Above μ ≈ 0.3, ℓ0 stays at 11. Below it, ℓ0 grows steeply: 43 at
  μ = 0.2. At μ = 0.1 the landing gives back the whole lag and the rolls stop. The lag itself halves only at
  μ = 0.1.
- **The floor's friction and the restitution do not matter** (within ±20%).
- This agrees with an experimental report found in note 33 (Advanced Powder Technology 2024, abstract
  only): no convection when the interparticle friction is low. Here the reason is located: with slippery
  grains, the landing gives the whole lag back.
- The threshold near μ ≈ 0.3 matches where the jamming density of frictional grains stops changing with
  friction (it falls from random close packing at μ = 0 and levels off around μ ≈ 0.3–0.5). This is a
  hypothesis only. My rough packing-fraction estimates from single frames are too noisy to test it.

## 3. The Aω dependence, checked at fixed depth
Γ = 3, H ≈ 29, three plate speeds. The band mean of the local law (ℓ0 = 13.5, note 34) predicts:

| ω | Aω | E measured | E predicted |
|---|---|---|---|
| 3 | 1.0 | 0.55 ± 0.07 | 0.50 |
| 2 | 1.5 | 0.38 ± 0.06 | 0.39 |
| 1.4 | 2.14 | 0.33 ± 0.07 | 0.32 |

The give-back falls with the plate speed as the local law says.

## 4. Validation (long 2D runs, quick 3D runs)
The μ result was the only large effect, so it was checked twice (`runs/v36`, `results/friction_windows_v36.json`):
- **long 2D:** μ = 0.2, same setting, 500 cycles, pstrobe_every = 5, two seeds;
- **quick 3D:** slab 20 × 5 d, N = 2050 (H ≈ 20), Γ = 3, ω = 2, μw = 0.5, 100 cycles, every cycle recorded,
  μ = 0.5 and μ = 0.2, two seeds each.

| runs | bottom layer left on the floor in flight | lag | E | drift |
|---|---|---|---|---|---|
| 2D quick, μ = 0.2 (3 seeds) | none | 0.361 | 0.67 | −0.119 |
| 2D long, μ = 0.2 | none | 0.348 ± 0.010 | 0.74 ± 0.02 | −0.096 ± 0.004 |
| 3D quick, μ = 0.5 | none | 0.375 ± 0.006 | 0.60 ± 0.00 | −0.152 ± 0.001 |
| 3D quick, μ = 0.2 | **28%** | 0.221 ± 0.004 | **0.05 ± 0.01** | **−0.225 ± 0.003** |

- **2D: confirmed.** The long runs give back even a little more than the quick ones.
- **3D: the opposite.** With slippery grains about 28% of the bed's bottom layer stays on the floor when
  the bed takes off. Late in the flight the bed comes down onto these grains: the floor already carries
  0.8 times the bed's mean load over bins 22–38, before the main impact (bin 47, peak ×11). Almost nothing
  is given back. The lag falls by 40%, but the drift grows by 50%.
- The landing classifier of note 22 calls this "between", because the load before the impact crosses its
  threshold early. The impact itself is still sharp. Note 37 measures these beds directly.
- So μ acts in two ways. In 3D low μ leaves part of the bottom layer behind, as low wall friction did in the
  deep 2D bed of note 35 (μw = 0.25, H = 59: 28% left, E = 0.02). In 2D at μ = 0.2 no grain is left behind,
  and only ℓ0 changes.
- **Not a crystal artefact in 2D:** the share of grains with six neighbours is 0.34–0.43 at every μ
  (reference 0.37), so slippery 2D beds are not more ordered.

## 5. What this changes
- **The give-back does not come from the walls.** Wall friction is not needed for it, and wall friction
  during the stop works against it.
- **The local law E(z) = 1/(1 + z·Aω/ℓ0) holds with ℓ0 ≈ 11–14 for μ ≥ 0.3** (all earlier runs used
  μ = 0.5), and its Aω dependence holds at fixed depth (§3).
- **Slippery grains break law v8, in a way that depends on the dimension.** In 2D ℓ0 grows, so the rolls
  slow down (μ = 0.1 stops them). In 3D part of the bottom layer stays on the floor, the bed comes down
  onto it slowly, the give-back vanishes, and the rolls get faster. Law v8 has no μ: it holds for μ ≥ 0.3.
- **The landing rule of law v8 is incomplete.** It decides sharp or spread from X = Hω/√kn alone. Two
  cases now leave part of the bottom layer on the floor with X below the threshold: low wall friction in a
  deep bed (note 35) and low grain friction in 3D. A rule for when this happens is needed (note 37).
- **Still open:** why grains are left behind; why μ ≈ 0.3 is the threshold in 2D (the jamming hypothesis);
  why the decay goes as z·Aω.
