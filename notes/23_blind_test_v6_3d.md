# 23 — Blind test of law v6 in 3D

> **Correction (note 24).** §2's conclusion, "3D sharp landings give back about half the 2D cap", is
> wrong. A direct series of ten sharp 3D landings gives back about what the 2D cap says. Law v6 with
> the 2D constants and X* = 0.09 gives median ×1.01 on that series and ×0.98 over all 40 3D runs. The low
> k values below come from d_ref (k = 4.3 at H = 28, typical only of beds that deep) and from runs near
> the crossover, where the give-back fades.

Law v6 (note 22) is law v5 with the crossover depth H* = X*·√kn/ω, with X* = 0.10 in 3D. Its
predictions for seven new 3D runs are in `results/blind3_predictions.json`, committed (ee84910) before
the runs. Five runs are slabs (W = 20, Ly = 5) and two are cylinders (R = 8 and 6). They cover
Γ = 2.2–3.5, ω = 1.8–5, μw = 0.4–0.8, kn = 5e5, 300 cycles, seed 13. Analysis: `analysis/blind3.py` →
`results/blind3_check.json`.

**A mistake in the predictions.** For the two cylinders I took the depth per grain from c_H14 (which has
half the grains of c_ref), so their predicted depths were ×2 too large. The runs came out at H = 10 and
15 d, not 20 and 30 d. The table therefore gives both the committed prediction and the law at the
measured depth. The law itself was not changed after the runs.

## 1. Result
| run | geometry | Γ | ω | μw | H | landing: law / measured | committed v6 | v6 at measured H | measured drift |
|---|---|---|---|---|---|---|---|---|---|
| b3_1 | slab | 2.5 | 3.0 | 0.5 | 22 | sharp / sharp | ×0.50 | ×0.49 | −0.053 ± 0.005 |
| b3_2 | slab | 3.3 | 2.5 | 0.6 | 22 | sharp / sharp | ×0.92 | ×0.92 | −0.129 ± 0.003 |
| b3_3 | cylinder R = 8 | 2.8 | 5.0 | 0.5 | 10 (20 est.) | sharp / sharp | ×10.9 | ×0.67 | −0.003 |
| b3_4 | slab | 2.2 | 2.0 | 0.8 | 15 | sharp / sharp | ×0.93 | ×0.93 | −0.107 ± 0.005 |
| b3_5 | slab | 3.0 | 1.8 | 0.4 | 37 | sharp / between | ×0.53 | ×0.55 | −0.458 ± 0.012 |
| b3_6 | cylinder R = 6 | 3.5 | 3.0 | 0.5 | 15 (30 est.) | sharp / sharp | ×2.85 | ×0.58 | −0.068 ± 0.001 |
| b3_7 | slab | 2.8 | 4.0 | 0.5 | 25 | spread / between | ×0.85 | ×0.86 | −0.075 ± 0.002 |

For the cylinders, the law's landing call is the one at the measured depth; at the estimated depth it
said "spread".

- **As committed:** median ×0.92, rms ×2.86. The two cylinder misses are my depth mistake, not the law.
- **At the measured depths:** median ×0.67, rms ×1.55 (7 runs). **The law is too slow in 3D**: all seven
  runs are below ×1, three of them by about ×2.
- **The landing type is called right in six of seven.** The miss, b3_5, sits at X = 0.094, just under
  X* = 0.10. It lands "between" (floor load from bin 30, peak 7.8) and gives back nothing (E = 0.01),
  like a spread landing. So the 3D crossover is at X* ≈ 0.085–0.095, not 0.10. That one call makes the
  law ×0.55 on this run.

## 2. Where the error comes from
The measured lag is close to law v4's lag: median ×0.92, rms ×1.25. The exception is b3_4 at Γ = 2.2
(×0.73), the same low-Γ shortfall as in 2D (note 21). **So the error is in the landing.** Applied to
the measured lag, the landing rule gives median ×0.53: in 3D, sharp landings give back less than the
2D cap says.

The k that fits each sharp 3D landing, against the 2D line k = 5.9 (Γ − 1.5):

| runs | H | k fitted | k from the 2D line |
|---|---|---|---|
| Γ = 3, ω = 2 (d_ref, d_Ly10, d_mw1.0, c_w2) | 27–28 | 4.2–4.8 | 8.9 |
| Γ = 3, ω = 3, t_w3_H20 | 20 | 2.7 | 8.9 |
| b3_1 (Γ = 2.5), b3_4 (Γ = 2.2) | 15–22 | 2.3, 1.4 | 5.9, 4.1 |
| b3_2 (Γ = 3.3), b3_6 (Γ = 3.5, cylinder) | 16–22 | 6.0, 3.6 | 10.6, 11.8 |
| shallow, H ≤ 15 (d_N1600, t_w3_H15, c_H14, t_w4_H15, b3_3) | 10–15 | 8–21 | 7.7–8.9 |

- **From H ≈ 20 d up, 3D sharp landings give back about half the 2D amount** (k ≈ 0.3–0.6 of the 2D
  line). Note 20 saw the same (×0.68) without knowing the landing type.
- **Shallow 3D beds (H ≤ 15) give back nearly all their lag (E = 0.84–1.0)**, as in 2D.

So in 3D the give-back falls faster with depth than k/H. One factor on k does not fix this: scaling k by
0.45–0.6 for all 3D runs moves the 3D median to ×1.14–1.27 and the rms stays at ×1.45–1.52. A
different form is needed. I do not fit one on these runs: with the shallow beds at E ≈ 1, only seven
runs constrain it.

## 3. What this changes
- **The landing-type rule holds blind in 3D:** six of seven calls are right, and the miss is at the
  line. It is also what fixed the old 3D small-amplitude runs (note 22). The 3D crossover is at
  X* ≈ 0.09.
- **The 3D give-back is the open part.** Law v6 uses the 2D cap in 3D, so it gives back too much in 3D
  sharp landings at H ≳ 20 d. That makes the speed ×0.5–0.9 too slow. The lag holds (×0.92).
- **For real experiments** (3D, sharp landings at most depths, note 22 §5) this is the piece that sets
  the speed. It is the next thing to measure: how much a sharp 3D landing gives back, against depth
  and Γ.
- **Pre-registration lesson:** read the depth per grain from the run that will be copied, not from
  a neighbouring one.
