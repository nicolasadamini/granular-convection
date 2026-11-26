# 45 — Same settings, different runs: the hidden variable is the flight, not the packing

Runs with the same settings but a different seed do not drift the same way. In 2D the drift moves by
rms ×1.16 (note 30). At Γ = 2 one pair of runs lagged 0.34 and 0.23 (note 43). This is a natural
controlled experiment: the settings are fixed, so whatever differs between the runs is a state of the bed
that the settings do not fix. This note looks for that state.

The predictions were committed before anything was computed (`results/hidden_state_predictions.json`,
8b55ebb; the time-order test P4 was added in 84c667a, after the run-level results and before its own run).

## 1. Runs and measures
Ten groups of 2D runs, 33 runs in all, each group with one setting and 2 to 8 seeds:
- the seven triplets of note 30 (Γ = 2.5–3);
- the Γ = 2 pair gx40 X0.20 and ex43 e7;
- the two 2D settings of `runs/lt37`, with the six 300-cycle seeds of `runs/bi37` added to the μw = 0.3 one.

Per run:
- **outcomes:** lag, give-back E, tracked drift, and the excursion of the bed's middle (note 43);
- **state:** at phase 0 of the recorded cycles, in the core and in the 2 d wall bands at 20–80% of the
  height:
  - packing fraction φ;
  - contacts per grain Z;
  - hexagonal order ψ6;
  - the bed's height at rest;
  - the strength of the rolls.

Each group's mean is removed before correlating, so only the differences between seeds count.

Code: `analysis/hidden_state.py` → `results/hidden_state.json`; `analysis/compaction_time.py` →
`results/compaction_time.json`.

## 2. Results: every pre-registered test fails
| test | prediction | measured | |
|---|---|---|---|
| P0 | the lag differs between seeds by ≥ 1.5× its own error | 1.0× (median over groups) | fail |
| P1 | looser beds (lower φ, Z) lag more: r ≤ −0.5 | φ: r = −0.22; Z: r = +0.58 | fail |
| P1 pair | gx40 (larger excursion) is looser than e7 | it is looser (φ 0.829 against 0.838), but has more contacts at phase 0 | fail |
| P2 | more ordered beds lag less: r ≤ −0.4 | r = −0.23 | fail |
| P3 | seed differences in drift are lag differences: r ≥ 0.6 | r = 0.55 with the lag, **0.88 with E** | fail |
| P4 | compaction comes before the give-back, not after | neither, leaning the other way (−0.10 against −0.18) | fail |

What the failures say:
- **The lag is fixed by the settings.** It differs between seeds only by its own noise, except in the
  Γ = 2 pair.
- **What differs between seeds is the give-back.** The drift differences follow E (r = 0.88).
- **Z at phase 0 measures timing, not packing.** Bins taken at other phases give from 0.2 to 2.5 contacts
  per grain in the same run, depending on whether the bed is landing or resting. Its positive link with the
  lag comes from beds that are still landing at phase 0.
- **Looser beds do give back less** (φ_c: r = +0.63 with E; height at rest: r = −0.76). But the time
  order in `runs/bi37` does not support compaction as the cause:
  - a skipped or high flight loosens the bed by 0.4 d of height;
  - the bed takes more than 8 cycles to settle back.
  
  So compaction is mostly a trace of past high flights.

## 3. What does differ: how high the bed flies
Flight height is measured as the largest rise of the bed's centre of mass in the box, per cycle. Over
`runs/bi37` it is spread widely: from 0 (skipped) to 4 d. Exploratory results:
- **Per cycle, inside a run, the lag follows the flight.**
  - Runs whose flights vary (sd ≥ 0.25 d): corr(rise, lag) is 0.44–0.94, and corr(rise, drift) is
    −0.58 to −0.96.
  - Runs whose flights barely vary (sd ≤ 0.13 d) show nothing, as expected.
  - The ratio lag/rise is about constant within a setting, and it follows the wall friction:
    - 0.17–0.20 at μw = 0.3;
    - 0.23–0.26 at μw = 0.4;
    - 0.29–0.43 at μw = 0.5;
    - 0.42–0.44 at μw = 1.
- **The Γ = 2 pair is a flight difference.**

  | run | mean rise | lag | lag/rise |
  |---|---|---|---|
  | gx40 X0.20 | 0.91 d | 0.34 | 0.42 |
  | e7 | 0.65 d | 0.23 | 0.36 |

  The flights differ by ×1.40 and the lags by ×1.47, with nearly the same lag per unit of flight. In both
  runs the flights spread from 0.4 to 1.5 d from cycle to cycle. One seed simply flies higher on average.
- **Between seeds, flight height is the best single variable:**
  - with the lag: r = +0.64;
  - with E: r = −0.61;
  - with the drift: r = −0.69.

  Once flight height is removed, the bed's height at rest keeps only r = −0.32 with E. In groups that fly
  every cycle the same way, compaction and E are unrelated (r = −0.03).
- **Lag = κ(μw)·rise works across settings** (exploratory, 33 runs):
  - median factor 1.21, rms log error 0.17;
  - law v8 on the same runs: rms 0.24;
  - the rule has no depth power.
  
  Its misses are systematic: the μw = 0.3 runs at 0.9 and the soft Γ = 2 pair at 1.5. That is the
  pre-takeoff lag of note 42. This is close to note 43's rule, because the middle's excursion and the
  centre of mass's rise are nearly the same measure (r = 0.74 between seeds).

## 4. What this changes
- **Rejected:** a hidden packing, contact or order state as what makes seeds differ. Compaction is a
  consequence of the flights.
- **Found:** the hidden variable is how high the bed flies. It varies from cycle to cycle, and its average
  can differ between seeds at Γ = 2. Lag and drift follow it cycle by cycle, with a lag per unit of
  flight set by the wall friction. So note 43's excursion rule holds inside a run as well as across
  settings.
- **Open, and now the main question:** what sets the bed's flight-height distribution? Why does it sit
  near the inelastic ball's value at Γ = 2.5–3 with a small spread, and spread widely, or settle on a
  different mean, at Γ = 2 and near the 3-cycle edge? It is a bouncing problem. The driven chain of
  note 44 is deterministic and can be run from many starting states to see whether it has more than one
  flight mode at the same settings.
- **Exploratory lead for ℓ0:** at equal flight height, denser beds still give back more (φ_c: r = +0.43).
- The count of law v8's explained constants does not change: 2 of 5.
