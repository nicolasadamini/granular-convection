# 33 — Literature review: what is known, what looks new

Before trying to derive law v8 from contact physics, I checked whether someone has already done it. This
note says what I read, what I could not read, and where my results stand against the papers.

## 0. How the search was done
- Web searches (about 15 queries) on wall-friction convection, convection speed laws, phase-resolved wall
  stress, shock waves at impact, and stiffness effects.
- Full text read (arXiv PDFs, through pdftotext or a fetching agent): Pastor et al. 2007, Fortini & Huang
  2015, Yamada & Katsuragi 2014, Garcimartín et al. 2002, Schröter et al. 2006 (abstract and excerpts only).
- Arxiv listing check, 2010–2026, about 40 hits on "granular convection" with "wall", "friction" or
  "velocity". I read the abstracts.
- **Not read (paywall or fetch failure):** Knight et al. 1996 and Knight 1997 (PRE), Lan & Rosato 1997
  (Phys. Fluids 9, 3615), Lan's 1994 NJIT thesis, the Caltech thesis 4504, Windows-Yule et al. 2013 (PRL),
  the 2013 EPJE void-penetration model, the 2024 Advanced Powder Technology paper. What I say about them
  comes from abstracts and search excerpts.

## 1. What is known (and is not mine)
- **The mechanism.** Wall friction drives the rolls: grains move down along rough walls, up in the middle.
  - Experiments: Knight et al. 1996 (upflow decays exponentially with depth), Clément et al. 1992, Gallas
    et al. 1992, Garcimartín et al. 2002.
  - Knight 1997: net downward shear at rough vertical walls; with outward-tilted walls the rolls reverse.
  - Lan & Rosato 1997 (DEM): rolls come from wall friction together with an **asymmetry of the wall
    collision rate over the cycle**. This is the closest older statement of my "lag in flight, give-back at
    landing" picture. From the abstract it is qualitative: no split into two phases with sizes, no law.
  - Schröter et al. 2006: shear from the walls spreads into the bed while it moves up, and the wall grains
    feel stronger shear while it moves down.
- **The bed is dragged by the walls during flight.** Pastor et al. 2007 fit the bed's flight with an extra
  drag term; the walls raise the effective gravity to 10.6–12.8 m/s². They mention that a shock front at
  impact matters above Γ ≈ 3 and that it "will be described elsewhere". They give no speed law and do not
  look at what happens at landing.
- **Scalings of the speed.**
  - Garcimartín et al. 2002: v/(Aω·H) collapses all depths onto one curve of Γ.
  - Yamada & Katsuragi 2014: v/√(gd) = 3.6×10⁻³·S^0.47·L^0.82, fitted to PIV. This is the only
    quantitative speed law I found. It is a fit, with no friction in it.
  - Windows-Yule et al. 2013 (abstract): convection strength grows linearly with wall dissipation.
  - A 2018 Sci. Rep. paper: the roll height follows the bed depth; the boundary flux grows with wall
    friction.
- **Onset.** Fortini & Huang 2015 (DEM, kn = 10⁶ mg/d): onset of wall-driven convection, with defects and
  an Arrhenius law. Shock waves are mentioned only in passing. No speed law.
- **Possible prior result on stiffness.** One search excerpt, from a source I could not identify (perhaps
  Lan & Rosato), says that changing grain stiffness can change the convection a lot, and that very soft or
  very hard grains remove it. Lan's 1994 thesis has a section "The influence of normal stiffness". I could
  not read either. So a stiffness effect on convection may already be known, at least qualitatively.

## 2. What I found no trace of
None of the papers I read or whose abstracts I saw has:
1. **A split of the wall drift into a flight lag and a landing give-back**, each measured grain by grain
   at each phase of the cycle.
2. **A law for the give-back share,** E = 1/(1 + (H·Aω/29)^1.25), that holds in both 2D and 3D. Its
   variable H·Aω is the landing momentum per floor area.
3. **The landing crossover X = Hω/√kn,** where the time an elastic wave needs to cross the bed compares
   with the cycle. Above it the landing spreads out and gives back less. This is the quantitative form of
   a stiffness effect. If Lan's thesis has one, it is the closest prior result.
4. **A speed law from the settings alone (Γ, ω, μw, H, kn, 2D/3D) tested blind**, 22 new settings, median
   ×0.93 (note 28).
5. **Two measuring traps:** the Lagrangian and Eulerian wall speeds differ (note 23), and sampling every
   K cycles goes wrong when K shares a factor with a bed that repeats every 2 or 3 cycles (notes 26, 29).
6. **An error budget** that separates the chance scatter between runs (×1.16 in 2D) from the law's own
   error (note 30).

## 3. Verdict
- **The physics behind the rolls is not new.** Wall friction, an asymmetry over the cycle, and wall drag
  during flight are all in papers from 1992–2007.
- **What looks new is the quantitative part:** the two-phase split with numbers, the give-back law, the
  landing crossover, and a blind-tested law. No paper I could reach turns the old picture into a speed
  you can compute.
- **Caveats.** Several key papers were not read in full. Lan & Rosato 1997 and Lan's thesis are the most
  likely to overlap (the cycle asymmetry and the stiffness). Anyone publishing this must read them first.
- **So a theory that derives law v8's constants (29, 1.25, the exponent 0.25 on depth, κ(μw)) from
  contact physics would be new,** as far as I can tell. That is the next step (note 34).
