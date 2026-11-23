# 01 — What "solving granular convection" can mean

## The phenomenon
A container of grains shaken vertically (peak acceleration Γ = Aω²/g above ~1) develops a slow,
steady circulation: grains go **up in the middle and down in a thin layer along the side walls**,
closing into rolls. A big object ("Brazil nut") rides the upwelling to the top and stays there,
because it is too big to follow the thin downward layer back down. This is the main mechanism of
the Brazil-nut effect in most kitchen-scale and lab situations.

Background (from memory of the literature, to be checked against my own simulations rather than
trusted): Knight, Jaeger & Nagel (PRL 1993) showed intruders rise at the convection speed
whatever their size, and that convection stops if the walls are smooth or reverses if walls flare
outward; Knight et al. (PRE 1996) measured an upward velocity that decays roughly exponentially
with depth; Ehrichs et al. (Science 1995) saw the rolls by MRI; simulations by Taguchi (1992),
Gallas–Herrmann–Sokołowski (1992) and Pöschel–Herrmann (1995) reproduced wall-driven rolls.
Separate strands: void filling (Rosato et al. 1987), reverse Brazil nut (Shinbrot & Muzzio
1998; Hong, Quinn & Luding 2001; Breu et al. 2003), air effects (Möbius et al. 2001), and
buoyancy-driven "granular Rayleigh–Bénard" rolls in strongly shaken fluidised beds (Eshuis et
al. 2010), which do not need walls.

## What is actually open
Everyone agrees wall friction drives the dense-bed rolls. What is missing is a **quantitative,
predictive theory**: given Γ, ω, grain friction, wall friction, restitution and the box size,
predict

1. whether rolls exist (onset),
2. how fast they turn (the convection speed) and its depth profile,
3. the width of the downward wall layer,
4. the fate of an intruder (rise, sink, recirculate, trapped at top) and its rise time.

Existing explanations are qualitative ("the walls drag grains down more than up because the bed
is looser while the container goes down"). I found no closed formula that predicts the speed
from the parameters and survives a test across them.

## What this project tries
- Build an independent soft-disk DEM of a shaken 2D box (C, contact history, wall friction,
  measured wall tractions), so every claim can be tested numerically, not taken from papers.
- Measure the phase-resolved wall shear and bed state through the cycle, and from that
  **derive a reduced model** for the net wall slip per cycle and the resulting roll speed.
- Turn the model into predictions with no free parameter per run, then test them across
  parameters the model was not fitted on.
- Do the same for the intruder: rise speed vs local upwelling, and a trapping criterion
  (intruder size vs boundary-layer width).

Success = a formula, or a small set of them, that predicts the DEM convection speed and intruder
fate within stated error over a wide parameter range, plus an honest list of where it fails.
Limits: 2D disks, no air, one numerical model. Real-world claims need 3D and experiments.
