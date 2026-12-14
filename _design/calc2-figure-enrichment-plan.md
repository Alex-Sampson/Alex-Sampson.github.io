# Calculus II figure plan: status

All figures listed under "Figures to add" (high value, worth doing and optional) are built. Polish changes to
existing figures, in the "Existing figures" table, have not been checked off here; compare each against the
live page before working on it. Read `_design/course-pages.md` before editing a lecture page.

---

# Calculus II interactive pages: figure review and enrichment plan

Reviewed 14 December 2026: the text of all 13 lectures, and all 22 figures on the local preview (same code as the live site). This is a plan only; nothing on the site changed.

**Limits of the review.** I looked at one or two stages and usually one example per figure, at a 900 px width. I did not judge the animation in motion, or phone layout beyond the earlier overflow check.

## Verdict

The stage controls were applied to every figure the same way. That made the site consistent, but not better everywhere. In the strongest figures each stage is a new mathematical idea (volumes, surface bands, completing the square, polar sectors). In the weaker ones the stages only replay a drawing, and the picture itself does not make the point.

## Fix first

**Lecture 4, improper integrals is misleading, and it is live.**
- With t pushed to 1000, the x-axis stretches to 1150, so the curve and the shaded area shrink to a sliver at the left edge.
- The right panel's horizontal axis is the slider position (0 to 1), not t, and it is unlabelled. Because t grows exponentially with the slider, ln t plots as a **straight line**, so logarithmic divergence looks like linear growth.
- My stage rebuild drives t to its maximum, which makes this much worse.

*Fix:* left panel with a fixed window (x up to about 8) and an "area continues off-screen" marker; right panel against t on a clearly labelled log axis; a slider for p in 1/x^p, so the reader watches convergence switch off at p = 1.

## Problems shared by many figures

1. **The picture does not fill its frame:** Lecture 2 circle, Lecture 7 sequence, Lecture 11 curves, Lecture 12 point.
2. **Regions and objects are named only in the legend,** not on the picture (Lectures 1, 8).
3. **Text on the canvas and the stage captions are very small and faint.**
4. **Figures open at different stages** (some finished, some midway). Each should open on stage 1, or on a chosen "poster" frame.
5. **No question up front.** Each figure should open with one question ("Can an infinitely long region have finite area?") and end with a one-line answer.

## Existing figures

| Lecture · figure | Verdict | Change |
|---|---|---|
| 1 · Parts as areas | Polish | Write ∫u dv, ∫v du and uv inside the regions; label the axes clearly. |
| 1 · Two antiderivatives | Polish | Good idea. Label the two curves and the 1/24 gap on the picture. Zoom the y-range to the data. |
| 2 · Half-disc | Redesign | Two panels: x-picture (area) beside θ-picture (r² cos² θ), filling together. Shows what substitution does to the integral. The triangle currently collapses at the end. |
| 2 · Reference triangle | Redesign | Follow the three worked examples: substitution → label the sides → read off sin θ → answer in x. Today it is a static triangle with tiny labels. |
| 2 · Partial fractions | Redesign | Four overlapping curves are hard to read. Add a draggable x with three signed bars that stack to f(x); show one piece dominating near each asymptote. |
| 3 · Completing the square | Keep | One of the best. Larger labels only. |
| 3 · Midpoint rule | Polish | Add the tangent-line trick (rotate the flat top about the midpoint: same area), which shows *why* the error has a sign. Show error against n beside it. |
| 4 · Improper integrals | **Fix** | See above. |
| 4 · Strips | Polish | Good. Label "right curve − left curve" on the strip itself; simplify the last-stage formula. |
| 5 · Solids | Keep | Add the shell "cut and unroll" animation the text describes (I did not find one in the code). Start with a larger view. |
| 5 · Arc length | Polish | Zoom in on one chord with its Δx, Δy triangle; show polygon length against true length as n grows. |
| 6 · Surface bands | Keep | Add an inset: one band unrolled into a flat strip (the frustum claim in the text). |
| 7 · ε–N | Polish | Fit the y-range to the sequence; bigger ε and N labels; offer a sequence that fails ((−1)ⁿ), so the game can be lost. |
| 7 · Partial sums | Keep | Label one bar "a₃" and one step "S₃". |
| 8 · Integral test | Redesign | The two sets of boxes overprint into mud. Show them side by side, or slide one set left by 1 as the single transition. |
| 8 · Alternating series | Redesign | Replace the many shaded rectangles with a number line: hops right and left, nested brackets closing on S. |
| 9 · Ratio and root | Redesign | The text's "why" is comparison with a geometric series; show that: terms, with an envelope Crⁿ dropping over them from some N on. |
| 10 · Taylor | Polish | Very useful. Lighten the error shading; add an error-at-x probe the reader drags; show the breakdown outside R for 1/(1−x) and ln. |
| 11 · Parametric | Polish | Fit the window to the interesting part; longer velocity arrow with readable x′, y′; mark horizontal and vertical tangents (Example 5). |
| 12 · Polar point | Polish | Scale the grid to r, and show the Cartesian right triangle (x, y) on the point. |
| 12 · Polar curve | Keep | The linked r(θ) graph is excellent. |
| 13 · Polar sectors | Keep | Add a sector-versus-rectangle comparison at the one-sector stage. |

## Figures to add

### High value (a key idea with no picture)
| Lecture | Figure | Why |
|---|---|---|
| 13 | Area between two curves: limaçon minus circle, with the circle traced twice shown | This is exactly the error in the PDF; a picture settles it. |
| 10 | Interval of convergence: partial sums of Σ(x−3)ⁿ/n as x moves along a number line, endpoints included | Power series open the lecture with no figure. |
| 8 or 9 | Comparison and limit comparison: two sets of bars, with aₙ/bₙ settling at c | Two major tests, neither illustrated. |
| 8 | "Which test?" interactive decision path | Turns the table into the lecture's story. |
| 7 | Geometric series by halving a square | The classic picture for Σ(1/2)ⁿ. |
| 1 | cos² θ averages to one half: area under cos² fills half its box | Makes the half-angle identity obvious; reused in Lectures 2 and 13. |

### Worth doing
| Lecture | Figure |
|---|---|
| 5/6 | Gabriel's horn in 3D, with volume levelling off and area climbing as the horn lengthens |
| 7 | Telescoping cancellation, terms collapsing (Example 6) |
| 11 | Cycloid drawn by a rolling wheel (practice Question 3) |
| 11 | Helix in 3D for the Lorentz-force opening |
| 13 | The cardioid trap: cos(θ/2) against its absolute value, length 0 against 16 |
| 12 | Rose explorer: slider for n, showing n or 2n petals |
| 12 | Cartesian → polar, and why arctan needs +π in two quadrants |

### Optional
- Lecture 1: the eˣ sin x "going in circles" loop diagram.
- Lecture 9: absolute against conditional convergence, signed sum beside sum of |aₙ|.
- Lecture 10: integrating e^(−x²) term by term, with the alternating error bar.

## Suggested order

1. **Repair:** Lecture 4 improper integrals, then the shared problems (framing, labels, text size, opening stage).
2. **One pilot redesign** (Lecture 2 half-disc or Lecture 9 ratio test) for you to approve the style.
3. **The other redesigns:** Lectures 2, 8, 9.
4. **High-value new figures.**
5. **The rest,** as time allows.

Each batch on its own branch, previewed before anything goes live.
