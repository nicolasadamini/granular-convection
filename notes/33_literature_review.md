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
  (Phys. Fluids 9, 3615, since read, §4), Lan's 1994 NJIT thesis (since read, §4), the Caltech thesis 4504, Windows-Yule et al. 2013 (PRL),
  the 2013 EPJE void-penetration model, the 2024 Advanced Powder Technology paper. What I say about them
  comes from abstracts and search excerpts.

## 1. What is known (and is not mine)
- **The mechanism.** Wall friction drives the rolls: grains move down along rough walls, up in the middle.
  - Experiments: Knight et al. 1996 (upflow decays exponentially with depth), Clément et al. 1992, Gallas
    et al. 1992, Garcimartín et al. 2002.
  - Knight 1997: net downward shear at rough vertical walls; with outward-tilted walls the rolls reverse.
  - ~~Lan & Rosato 1997 (DEM): rolls come from wall friction together with an asymmetry of the wall
    collision rate over the cycle.~~ **Wrong attribution** (from a search excerpt): the paper, read since
    (§4), says nothing about a collision-rate asymmetry. The closest older two-stage pictures are
    Taguchi 1992 and Gallas et al. 1992 (§4).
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
- **Caveats.** Several key papers were not read in full. Lan & Rosato 1997 and Lan's thesis have since
  been read (§4): neither overlaps with the quantitative results.
- **So a theory that derives law v8's constants (29, 1.25, the exponent 0.25 on depth, κ(μw)) from
  contact physics would be new,** as far as I can tell. That is the next step (note 34).

## 4. Addendum (25 November): Lan's 1994 thesis, read in full
Y. Lan, *Particle dynamics modeling of vibrating granular beds*, PhD thesis, NJIT, 1994 (advisor
A. D. Rosato), 195 pages. It is open access at NJIT Digital Commons (dissertations/1078). The site's
bot check blocks scripted downloads, so I read it in a browser. It is the basis of Lan & Rosato 1997,
which is behind a paywall; a copy was supplied (kept out of git in `lit/`). Both are summarised here.

What the thesis has on convection (chapter 5, 9 pages; 3D DEM, μ = μw = 0.8, Γ = 10, cells 6–100 d long):
- convection needs both rough walls and a large enough amplitude. At Γ = 10, A = 0.25 d gives almost
  none, A = 0.5 d strong rolls (mean speed 0.005 → 0.037 m/s). High-frequency, low-amplitude shaking gives
  none;
- higher wall friction gives faster rolls. With frictionless walls (μw = 0, μ = 0.8), rolls still turn the
  usual way, with a wider downward stream;
- **smooth grains with rough walls (μ = 0, μw = 0.8) reverse the rolls:** grains rise at the walls;
- a low restitution helps convection; wide cells show wall vortices about 8 d wide and arching.

What it has on stiffness (§2.5, §4.1.3): in smooth, wall-less beds, a normal stiffness 100 times below the
Hertz value changes the temperature and density profiles insignificantly. Nothing on stiffness and
convection. The search excerpt of §1 (stiffness changing convection) is not from this thesis.

**Overlap with this work:** none of the quantitative parts of §2. There is no flight/landing split, no
give-back, no landing crossover, no law. The thesis is qualitative and shows mean velocity fields.
- **Agrees with notes 05 and 33:** wall friction drives the rolls, and a minimum amplitude is needed.
- **Differs, in another regime (Γ = 10, cells 3–6 d):** frictionless walls still give rolls there, whereas
  here μw ≤ 0.1 gives none at Γ = 3 (note 05).
- **Prior result for note 36:** grain friction can change the rolls qualitatively (reversal at μ = 0 in
  3D). Here, 3D μ = 0.2 rolls are faster and 2D μ = 0.1 rolls stop. μ → 0 in 3D is not tested yet.

What Lan & Rosato 1997 adds (3D DEM, beds 10–12 d deep, cells 6, 20 and 100 d wide and 1–3 d thick,
f = 7 Hz, Γ = 3–10, a/d = 0.1–3, μ, μw = 0–0.9):
- **Amplitude, not only Γ, controls the onset.** At fixed Γ (3, 5, 10) the mean roll speed falls with a/d
  and drops sharply below a/d ≈ 0.25. They propose (a/d)·Γ = a²ω²/(dg) as the controlling number, read as
  the energy given by the floor. In this work's units that is (Aω)². Law v8 agrees in direction (lag ∝ A at
  fixed Γ, and E falls with H·Aω), but they give no law, only this suggestion.
- **Smooth walls reverse the rolls** (μw = 0, μ = 0.8: down in the middle, up at the walls). This
  contradicts the thesis, where μw = 0 kept the usual sense and μ = 0, μw = 0.8 reversed it. I cannot
  tell which is right.
- Wide cells: vortices 8–10 d wide stay at the walls; the middle has cells of opposite sense that cancel
  on average. Periodic side walls give no lasting rolls.
- At Γ = 10 the bed does not move as one block: parts hit the floor at different times, arches form,
  the pressure pattern repeats every two cycles (period doubling), and flight times are bimodal.
- Two-stage pictures they discuss: Taguchi 1992 (pressed together while the floor pushes, vertical
  pressure released in flight while the walls keep the horizontal one) and Gallas et al. 1992 (downward
  wall drag from the pressure of the compressed packing). They find no sign of Taguchi's retained
  horizontal pressure.
- A large intruder rises at the roll speed and is trapped at the surface if the downward wall stream is
  narrower than it.

**Overlap with this work:** none of the quantitative results (§2). The closest ideas are qualitative:
- that the rolls scale with amplitude at fixed Γ (law v8's lag ∝ A);
- that wall drag acts while the bed is compressed (Gallas), close to note 09's static kick at the stop;
- a two-stage cycle (Taguchi), but with a different mechanism (horizontal pressure, not a flight lag and
  a landing give-back).
Their regime is also different: Γ = 10 with period doubling and arching, cells 1–3 d thick, against
Γ ≈ 3, a bed that lands as one block, and 5 d slabs here.
