# Interactive course pages: design guide

For any AI agent (or person) turning Alex's lecture notes into web pages.
Read this before writing. The finished reference is Lecture 1 of MATH 431:

| Piece | File |
|---|---|
| Page | `teaching/m431/lecture-01.html` |
| Shared styles | `assets/css/course.css` (reuse; do not copy per page) |
| Shared behaviour | `assets/js/course/lesson.js` |
| Figures | `assets/js/course/ode-lecture-01.js` |
| Source notes | `assets/teaching-materials/m431/*-01-*.pdf` |

When this guide and the reference page disagree, the page wins; then fix the guide.

## 1. Purpose

Self-contained course pages that students can study from and Alex can lecture
from, built slowly out of existing notes. Priority courses: Calc II and III,
whose notes are mostly handwritten. Alex does not hand-convert; the agent builds
from Alex's material and Alex reviews.

## 2. Workflow

1. Read the source PDF completely (look at the pages; handwriting does not extract).
2. Outline the sections and figures. Say what you would add that is not in the notes.
3. Build on a new branch. One lecture at a time.
4. Check the math (section 8) and the page (section 9).
5. Show Alex a local preview. **Never commit, push or publish without Alex's explicit yes.**
6. After publishing, add `web: "/teaching/<course>/lecture-NN/"` to that file's entry
   in `_data/notes/<course>.yml`. The course page then shows "interactive version".

Keep the original PDF linked from the new page.

## 3. Voice

Alex's notes are heavy on exposition. A solution must read as an explanation,
not a stack of equations.

- "We": "We can…", "Notice that…", "Let $u = \dots$", "So let us give that a name".
- Say *why* before each move, then show it.
- Mathematical precision. State hypotheses and intervals, keep absolute values,
  and check for constant solutions lost by dividing.
- Keep proof, computation, numerical evidence and intuition clearly distinct.

Mark anything you wrote that is not in Alex's notes, and tell Alex.

## 4. Look

The page must feel like the rest of alex-sampson.github.io.

- Flat. Hairline rules, no shadows, no rounded cards, no pill buttons.
- Fonts from `site.css`: serif text, mono margin labels, sans controls.
- Wide on desktop (`92rem`, contents rail on the right); one column below `60em`.
- Generous space around math. Cramped is the main failure to avoid.
- Buttons are underlined text.

### Colour

| Use | Token |
|---|---|
| Defined terms, headings, step leads, links, active state | deep scarlet `--accent` / `--accent-ink` |
| Figures: rising / falling / neutral | `--rise` / `--fall` / `--flat` |
| Everything else | `--ink`, `--ink-soft`, `--ink-faint`, `--paper`, `--rule` |

**Defined terms** use `<dfn>`: bold italic scarlet, lettering only. No highlight
box. (Alex rejected a Legacy Blue box, and Legacy Blue lettering reads as black.)
Use `<em>` for ordinary stress; it stays black.

## 5. Page skeleton

```html
---
layout: default
section: teaching
permalink: /teaching/<course>/lecture-NN/
title: "…"
description: "…"
katex: true
extra_css: /assets/css/course.css
---
<main class="page lesson-page">
  <div class="content">
    <header class="page-head"><div class="title-block">
      <div class="eyebrow">UNLV · MATH 000 · Lecture N</div>
      <h1>…</h1><p class="lede">…</p>
    </div></header>
{% raw %}
    <article class="article wide lesson">
      <section id="slug">
        <h3 class="section-label">1 · Name</h3>
        …
      </section>
      <footer class="foot">…</footer>
    </article>
{% endraw %}
  </div>
  <aside class="meta-side lesson-side">
    <section><h4>On this page</h4>
      <ul class="lesson-toc"><li><a class="plain" href="#slug">Name</a></li></ul></section>
    <section><h4>Course</h4><ul>…course page and original PDF…</ul></section>
  </aside>
</main>
<!-- KaTeX auto-render, then the page script: copy the two tags from Lecture 1 -->
```

Math is `\( … \)` and `\[ … \]`. Write `\lt` and `\gt` inside math.

## 6. Examples and solutions

There are two kinds, and they behave differently.

**Instructional examples** are written out in full. Nothing is hidden: problem,
explanation, then the final answer boxed. Alex found click-to-fill working
tiresome on these.

```html
<div class="example">
  <h4>Example 1</h4>
  <p>The problem.</p>
  <div class="work">
<p><strong>What we do first.</strong> Why we do it:</p>
\[ … \]
<p><strong>Next move.</strong> …</p>
  </div>
  <div class="final">\[ \text{answer} \]</div>
</div>
```

**"Your turn" cards** go inside an instructional example, at a step where the
student has a real choice or computation (exactness test, choice of guess or
substitution). The front asks, the back shows the step, and the card replaces
that step in the text. At most one per example; not every example needs one.

```html
<div class="flip">
<div class="face front"><span class="tag">Your turn</span>
<p>The question.</p>
<button type="button">Flip to check</button></div>
<div class="face back"><span class="tag">Check</span>
<p>The step.</p>
<button type="button">Flip back</button></div>
</div>
```

**Practice questions** (`class="quiz"`), which students do on their own, keep two
layers: **Solution** (final answer only) and, inside it, **Show me how**. The
working opens all at once, unrolling smoothly while its steps fade in. A step
starts at each `<p>`. No Next, Pause or Replay buttons.

```html
<div class="quiz">
  <h4>Question 1</h4>
  <p>The problem.</p>
  <details class="answer">
    <summary>Solution</summary>
    <div class="final">\[ \text{answer} \]</div>
    <details class="how">
      <summary>Show me how</summary>
      <div class="work">…</div>
    </details>
  </details>
</div>
```

That behaviour, KaTeX rendering, the contents rail and the canvas helpers live
in `assets/js/course/lesson.js`. Load it before the page's own script, which
holds only that page's figures (`const { … } = window.Lesson;`). Use
`view(canvas, draw)` for a figure that redraws on input, and `register` for one
that animates.

For three-dimensional figures (Calculus III), load `assets/js/course/space.js`
after `lesson.js`. `Space.stage(figureId, options, draw)` gives an orthographic
camera the reader can drag to rotate (double-click resets; arrow keys work),
with x pointing lower left, y right and z up at the starting view. Inside `draw`
use `surface` (shaded, parametrized), `curve`, `arrow`, `dot`, `label`, `poly`,
`axes`, `floor`, `angle`; everything is depth-sorted. `options.inputs` lists the
slider ids, and a pill button may carry `data-set="v1,v2,…"` (slider values in
that order) or `data-view="azimuth,elevation"`.

Animation: `options.play = { sweep: sliderId, seconds, hold }` adds a Play/Pause
button that runs the slider and advances `g.clock` (for moving particles).
Nothing starts on its own, dragging the slider pauses, and the figure idles when
off screen. Animate only where motion is the idea: a solid being swept out, a
point travelling a path, fluid crossing a surface (flux), a ball carried by a
field (divergence), a paddle wheel turning (curl).

Vector fields follow the direction field in the ODE notes: many short, tapering
streaks that flow with the field (`Space.particles`), coloured by speed or by
side of a surface, faint direction marks behind them, and click-to-drop
streamlines (`options.click`, `Space.streamline`, `g.streams`). These start
moving on their own unless the reader prefers reduced motion.

What makes a 3D figure good here: a shaded surface rather than a wireframe; one
thing the slider changes, visible as geometry (a slice, a swept solid, a moving
vector); the same colour for the same object in the picture, the legend and the
note; and a shadow or contour map on the floor when depth is hard to judge. If a
height is rescaled, keep tick labels in true units or leave the ticks off.

## 7. Figures and animation

Add a figure only where seeing something move teaches it. Alex found static,
old-style vector field applets dated.

- `<figure class="demo">` with title, controls, canvas, caption and legend.
- Animate the idea in visible stages and name the stage on screen (Euler:
  *Measure, Move, Land*, with the current numbers).
- Nothing may blink in or out: draw, travel, then fade. Roughly 2 s per step.
- Offer One step, Back, Play/Pause, Start over, Show all, so students set the pace.
- Animate only while on screen, and respect `prefers-reduced-motion`.
- Canvas needs an `aria-label`; meaning must not depend on colour alone.

## 8. Check the math

- Verify every closed-form solution numerically (or with Wolfram), and every table.
- Do not copy errors forward. Fix them, tell Alex exactly what changed, and list
  errors in still-posted PDFs under `errata` in `_data/notes/<course>.yml`.
  Each entry is `text:` plus `web:` (`fixed`, `open` if the page has it too,
  `only` if just the page does; leave it out when there is no web version), and
  `lecture:` (the number). Each lecture page lists its own above the footer with
  `{% include lecture-errata.html id="m283" n="2" %}` (outside `{% raw %}`).
  In the text, a note that the PDF is wrong goes in `<details class="erratum">`.
- Each lecture's sidebar starts with `{% include lecture-tree.html id="m283" n="2" %}`;
  its names come from `short:` in the same file.

## 9. Check the page

Preview (no Jekyll install needed):

```bash
python3 _tools/preview_course_page.py teaching/m431/lecture-01.html
```

The preview serves the named page at `/` and every lecture at its permalink. If
a preview server is refused access to `~/Documents`, copy `_tools`, `_data`,
`teaching`, `assets/css` and `assets/js` elsewhere and run it from the copy.

Then confirm, on a desktop width and at 375px:

- no console errors, no `.katex-error` elements
- no sideways page scroll, no clipped text with every `details` opened
  (grid columns need `minmax(0, 1fr)`)
- controls work, figures draw
- title and headings fade in over a second or two; a screenshot taken sooner looks blank

If Alex says a change is not showing, check which browser and copy they are
viewing before redesigning anything.

## 10. Do not post

Student information of any kind, scanned student work, another instructor's or
coordinator's course materials, or borrowed figures and problems without asking
Alex. The repository (including this file) and the site are public.

All math is typeset with KaTeX, including figure titles, buttons, legends,
slider names, captions and the labels inside 3D figures. Captions that change use
`Lesson.rich(element, text)` with `\( \)` around the math (`g.note` does this
for 3D figures). `g.label` and arrow labels take bare TeX. Buttons contain KaTeX
spans, so click handlers must use `event.target.closest("button")`.
