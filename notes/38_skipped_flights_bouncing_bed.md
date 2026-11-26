# 38 — What makes a bed skip flights: not the walls, not the bed's own rebound; its takeoff timing

Note 37 found that the beds that give nothing back skip whole flights, at Γ = 3, when wall or grain
friction is low or the bed is deep or soft. Its plan was to treat the bed as a bouncing ball with two effective
settings:
- an effective Γ, lowered by wall drag;
- an effective restitution, set by stiffness and depth.

Both were measured here. Neither explains the skips. What separates the beds that skip from the others is
when they take off. That is measured in the run itself, so there is still no prediction from the settings.

Code:
- `analysis/skips.py` → `results/skips.json`: per cycle, from the `.pstrobe` frames, 81 runs at Γ = 3 that
  record consecutive cycles (sets quick, q36, b37, lt37, bi37, v36; 78 used, see §1);
- `analysis/ball_models.py`: two one-parameter ball models;
- `analysis/drop_test.py` → `results/drop_test.json`: drop tests (`runs/drop38`, 46 runs).

## 1. A skipped cycle follows a flight that lands too late
Each cycle is classed as in note 37 §4b: skipped if more than half of the bottom 1 d is still there at bin 28.
- **Every skip follows an unusually high flight.** The centre of mass rises 2.9–3.7 d in the flight just
  before a skip, against 1.4–1.7 d in other flights (5 runs looked at in detail: 2D and 3D, low wall
  friction, deep beds). That high flight finishes settling at 440–520° (that is, 80–160° into the next
  cycle). Flights followed by a normal one finish settling at a median of 360°.
- **During flight the centre of mass falls freely.** Over the airborne bins, a parabola fitted to the
  centre of mass's height in the lab frame gives g_eff = 1.00–1.02 g in every run. That holds at μw = 0.25
  and at μw = 1, in 2D and 3D. The walls do not slow the flying bed's centre of mass, so an "effective Γ
  lowered by wall drag" does not exist. That half of the plan is rejected.
- `w3_ref` (ω = 3, A = 0.33 d) is out of this note: its flights rise less than 1 d, so the 1 d classifier
  calls flown cycles skipped. Every other run has A = 0.75 or 1.53 d.

## 2. All beds at Γ = 3 remember the previous flight
ρ is the correlation between the heights of two consecutive flights.
- **Every run has ρ between −0.2 and −0.9**, including the 59 of 78 that never skip (reference: −0.52, −0.53,
  −0.57). So a high flight is followed by a low one even far from skipping.
- **Deep, soft beds with spread landings alternate most:**
  - 2D μw = 1, H = 58, kn = 5e5: ρ = −0.80 and −0.82;
  - 3D μw = 1, H = 36: ρ = −0.66 and −0.87.

  Their skips are rare and irregular (0–15%).
- **Beds with low wall or grain friction have ordinary ρ (about −0.5),** but skip in the exact 3-cycle
  pattern of note 37 (big flight, skipped cycle, small flight):
  - 3D μ = 0.2: 28% and 30% skipped;
  - 3D μw = 0.25, H = 24: 33% and 33%.

## 3. Two ball models (`analysis/ball_models.py`, Γ = 3, A = 0.75 d)
| model | parameter | skipped | ρ | flight height |
|---|---|---|---|---|
| ball with restitution e | 0 / 0.10 / 0.20 / 0.30 | 0 / 0.03 / 0.16 / 0.33 | 0.00 / −0.16 / −0.35 / −0.49 | 1.78 / 2.25 / 2.44 / 1.84 d |
| inelastic ball that must settle for τ after landing | 30° / 40° / 60° / 90° / 100° | 0 / 0 / 0 / 0.01 / 0.12 | −0.39 / −0.60 / −0.86 / −0.96 / −0.97 | 1.74 / 1.67 / 1.52 / 1.33 / 1.69 d |

(Below τ ≈ 20° every flight is the same and ρ means nothing.)

- **The restitution ball reaches ρ ≈ −0.5 only when it skips a third of its cycles,** and its flights are
  higher than an inelastic ball's. The beds have ρ ≈ −0.5 with no skips and flights lower than an inelastic
  ball's (1.3–1.5 d against 1.78 d). So a restitution alone does not describe them.
- **The settle-time ball matches the non-skipping beds:** ρ = −0.5 to −0.6 and heights 1.5–1.7 d at
  τ = 40–60°. Above τ ≈ 90° it skips and ρ → −1, which is how the deep high-friction beds behave. It never
  makes the 3–4 d flights of the 3-cycle pattern, which need extra launch speed.

## 4. Drop test: every bed rebounds, the skippers no more than the others
`sim/dem` and `sim/dem3d` have a new option `drop=h`. After settling, every grain is lifted by h and set at
rest. Then the bed falls onto the fixed floor (Γ = 0). Without it, all outputs are byte-identical to before
(checked on a 2D and a 3D run: `.meta`, `.phase`, `.pstrobe`, `.strobe`, `.stress`, `.wallc`, `.log` apart
from the wall-clock column).

Each vibrated setting of §2 was dropped with its own grains, friction and depth, two seeds each. The
impact speed matches an inelastic ball landing at Γ = 3 (h = 4.7 d, impact 2.9–3.0 √(gd)).
- **The bed rebounds like a spring.** It compresses for 0.1–0.2 √(d/g). Then its bottom stays on the floor
  while the bed above shoots up at 0.2–0.4 of the impact speed and flies freely. That is the "stretch" seen
  in high flights.
- **The rebound does not tell which beds skip:**

| setting (vibrated) | skipped | drop e_eff | takeoff delay |
|---|---|---|---|
| 3D μ = 0.5, H = 18 | 0 | 0.26 | +13.5° |
| 3D μ = 0.2, H = 18 | **0.29** | 0.25 | **−3.9°** |
| 3D μw = 0.25, H = 24 | **0.33** | 0.26 | **−6.3°** |
| 2D reference (μw = 0.5, H = 29) | 0 | 0.36 | +6.8° |
| 2D μw = 0.25, H = 29, kn = 2e6 | 0 | 0.38 | +9.7° |
| 2D μw = 0.25, H = 58, kn = 8e6 | **0.15** | 0.36 | **−0.0°** |
| 2D μw = 0.3, H = 45, kn = 2e6 (8 seeds) | 0.03–0.23 | 0.36 | +2.8 to +4.5° |
| 2D μw = 1, H = 58, kn = 5e5 | 0.08 | **0.01** | +5.6° |
| 3D μw = 1, H = 36, kn = 5e5 | 0.07 | **0.04** | +0.3° |

e_eff is the largest upward speed of the centre of mass after contact, divided by the impact speed. Over
the 23 settings, the correlation of the skipped share with e_eff is −0.20. Its correlation with the takeoff
delay (below) is −0.81.
- **Same rebound, opposite outcome:** 3D μ = 0.2 and μ = 0.5 rebound the same (0.25 against 0.26) but one
  skips 29% of its cycles and the other none. So the "effective restitution from stiffness and depth" half
  of the plan is rejected too, at least as a property of the bed alone.
- **The deep, soft beds with spread landings barely rebound** (e_eff 0.01–0.04): they land dead and skip
  by the period-doubling route of the settle-time ball (§3), not by bouncing.

## 5. What does separate them: the takeoff
The takeoff delay is a phase. Take the time when the bed's bottom (5th percentile of grain heights) is
0.3 d above its rest height. Subtract the time when an inelastic ball, leaving the plate at sin φ = 1/Γ,
is 0.3 d above the plate. Each run's delay is the median over its cycles (`analysis/skips.py`).
- **Beds that never skip mostly lag the ball:** 56 of the 59 runs by +3.5 to +14°. The exceptions are the
  deep 2D bed at μw = 0.5, H = 58 (+0.5°, +0.8°) and one 3D μw = 1, H = 36 seed (+2.1°).
- **Beds that skip are on time or early:** setting means −6 to +6°. The correlation over the 23 settings is
  −0.81, but the two groups overlap between 0 and +6°, so the delay is a strong trend, not a sharp
  threshold. In the two pairs above with the same rebound, the bed that skips is the one that takes off
  earlier.
- So the beds that skip launch with more speed than the plate gives an inelastic ball, as if the rebound
  of the previous landing were still carrying them up at takeoff. The beds that do not skip launch late, as
  if the previous landing were not over. Both fit one picture: whether a landing's rebound has died out by
  the next takeoff, or is still adding to it. Whether it has died out depends on how the bed moves on the
  plate, not on the bed alone, since the free drop shows no difference.
- This is a measurement inside the run, not a prediction from the settings. No blind test was possible.

## 6. What this changes
- **Rejected:** wall drag as a lower effective Γ (g_eff = 1.00 in flight), and the bed's rebound, as
  measured alone, as what sets the skips.
- **Found:** a skip is a flight that lands 80–160° late. Every bed at Γ = 3 has a cycle-to-cycle memory
  (ρ ≈ −0.5) that a settle-time ball reproduces and a restitution ball does not. There are two routes to
  skipping:
  - period doubling in dead, deep or soft beds (ρ → −0.8, rare irregular skips);
  - a 3-cycle bounce in low-friction beds (big flights, ordinary ρ, a third of cycles skipped).
- **The open question has narrowed.** Why does a low-friction bed take off on time, while a high-friction one
  with the same free rebound is 10–17° late? The next step is to time the landing and takeoff finely
  (`pnph=480` in 2D) in a pair such as 2D μw = 0.25 at kn = 2e6 and 8e6, and see where the extra launch
  speed comes from.
- Law v8 and the constant count are unchanged: still 2 of its 5 constants explained.
