# 39 — A reasoning pass on law v8's constants, and one test: the landing spreads when the bed is slow to stop

Notes 35–38 tested ideas one simulation at a time and explained no new constant. This note starts the other
way: by listing the variables and what could set each fitted constant, before running anything. Then it
tests the one idea with the best chance of being right.

## 1. The variables
In units of d, √(d/g) and mg/d, a run is set by:
- Γ = Aω²/g;
- the plate speed Aω/√(gd);
- the depth H/d;
- the contact stiffness kn;
- the grain friction μ and the wall friction μw;
- the restitution e;
- the box width W/d and the dimension (2D, 3D slab).

Law v8 uses Γ (through g(Γ)), A, Aω, H, kn (through X = Hω/√kn), μw and the dimension. It does not use μ,
which matters below μ ≈ 0.3 (notes 36–37), or e, which does not matter (note 36). In the drift, X is the only
place where the stiffness enters.

## 2. The numbers that are still fitted, and what could set each
| number | what is known | candidate mechanism | chance it can be derived and tested now |
|---|---|---|---|
| ℓ0 = 13.5 in E(z) = 1/(1 + z·Aω/ℓ0) | Same in 2D and 3D. Not set by the walls (note 36). Flat for μ ≥ 0.3, grows steeply below. | z·Aω is the momentum per floor area that the column above z brings to the landing, so ℓ0 would be a largest impulse per area that the wall layer can recover. The μ dependence points to the grains' packing (the jamming density stops changing with μ near 0.3). | low: it needs a model of how the wall layer and the bulk reorder at the stop, which none of notes 34–36 found |
| κ(μw) ≈ μw/2, levelling near 0.4 | Not limited by the wall's friction force (notes 34, 35). | The wall layer's share of the slide is set by how far shear reaches into the bed. That is the cooperative length of nonlocal granular rheology. | low: that rheology brings its own fitted constants |
| depth power 0.25 in the lag | About half is the lag's growth with height (note 34). | — | low |
| spread factor 0.75 | Noisy (note 31). | — | low |
| **X* = 0.12 (2D) and about 0.10 (3D)**, the sharp/spread switch | Measured only at Γ = 3 (note 22). X = H·ω/√kn is the time for a wave to cross the bed, in radians of the cycle. | **The landing spreads when the bed takes longer than a fixed part of the cycle to stop after its bottom hits the floor.** That stopping time is a contact property of the bed. It can be measured alone in a drop test (note 38), with no shaking. | **best**: the drop tests of note 38 already hint at it, and a clean test needs only drop runs and existing landing data |

## 3. The idea in more detail
Note 22 read X* as "the whole bed must stop within about one phase bin". It is a crossing time H/c with
c = √kn, but nothing fixes the 0.12 or why 3D differs. The drop tests of note 38 measured how long each bed
takes to stop after its bottom touches the floor (t_decel). Read again here, they show two things:
- the stopping time grows with H/√kn, but it is about 5 times the bare crossing time H/√kn, not 1 time;
- **at the same H/√kn, a 3D bed takes about 1.5 times longer to stop than a 2D bed** (2D about 5.4·H/√kn,
  3D about 8.2·H/√kn, on mixed friction settings).

If a spread landing means "stopping takes longer than θ* of the cycle", with one θ* for every bed, then the 3D
threshold must be lower than the 2D one by the same factor of about 1.5. Then X*_3D ≈ 0.12/1.5 ≈ 0.08. The
measured 3D gap is 0.084–0.116. So the rough estimate sits just below it, and a clean measurement decides.

The predictions were committed before the runs (`results/landing_time_predictions.json`, f051fb4):
- **P1:** the stopping time is proportional to H/√kn in each dimension (rms < 15%), with s_3D/s_2D = 1.2–1.8.
- **P2:** take θ* from the middle of the 2D gap (X = 0.123). Converted with the 3D fit, it must give X*_3D
  in [0.084, 0.116].
- **P3:** over every clear Γ = 3 landing in `results/landmap.json`, one threshold on the stopping time
  misclassifies no more runs than law v8's two X thresholds.

Runs: `runs/drop39` (μ = μw = 0.5, e = 0.8; 2D H ≈ 15–60, 3D H ≈ 9–36; kn = 5e5 and 2e6; same impact speed as
note 38). Analysis: `analysis/landing_time.py` → `results/landing_time.json`.

## 4. Results: P1 passes, P2 and P3 fail
| | 2D | 3D |
|---|---|---|
| fit t_land = s·H/√kn + t0 | s = 3.89, t0 = 0.060, rms 6% | s = 5.86, t0 = 0.057, rms 5% |
| through the origin | s = 5.01 | s = 7.57 |

- **P1 passes.** The stopping time follows H/√kn closely in both dimensions (8 runs each, H from 10 to 60 d,
  kn ×4). At the same H/√kn a 3D bed stops 1.51 times more slowly than a 2D bed (with or without t0), as the
  rough note 38 estimate said. So the bed's own contacts fix a stopping speed, measured here with no shaking.
- **P2 fails, narrowly.** θ* from the 2D gap is 0.60 rad (34°). Converted with the 3D fit, it gives
  X*_3D = 0.083 at ω = 2. The 3D run at X = 0.084 still lands sharp, so the rule misses it, by 1%.
  Without t0 the result is the same: 0.123/1.51 = 0.081.
- **P3 fails clearly.** One threshold on ω·t_land misclassifies 8 of the 81 clear landings; law v8's X rule
  misclassifies 2. The 8 misses all land sharp, and the rule calls them spread. Six of them are at ω = 3–6.
  The reason is t0. That part of the stopping time (about 0.06 √(d/g)) does not grow with depth or
  softness, and multiplied by a high ω it pushes fast-shaken shallow beds over θ*. The landings say it does
  not count. What decides the landing type is the part that grows with H/√kn, i.e. X, as law v8 has it.

## 5. What this changes
- **Rejected:** "the landing spreads when the whole stop takes longer than a fixed part of the cycle".
  Only the depth-dependent part of the stop matters. That is X again.
- **Kept, as a measured fact:** a 3D bed carries the impact through its depth 1.5 times more slowly than a
  2D bed with the same H/√kn. That goes the right way and covers most of the gap between law v8's two
  thresholds: it predicts X*_3D/X*_2D = 0.66, against a measured 0.68–0.94. It does not reach the measured
  range, so the two thresholds stay two fitted numbers.
- **Not tested:** whether X* depends on Γ. The rest window before the next takeoff shrinks from 93° at
  Γ = 2 to 18° at Γ = 3, and law v8 assumes X* is the same at every Γ. That is the next cheapest test, in
  2D quick runs at Γ = 2 and 2.5 across X = 0.1–0.4.
- The count of law v8's numbers that are derived does not change.
