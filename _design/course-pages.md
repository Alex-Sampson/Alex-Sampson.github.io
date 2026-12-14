# Interactive course pages: design guide

For any AI agent (or person) turning Alex's lecture notes into web pages.
Read this before writing. The finished reference is Lecture 1 of MATH 431:

| Piece | File |
|---|---|
| Page | `teaching/differential-equations/lecture-01.html` |
| Shared styles | `assets/css/course.css` (reuse; do not copy per page) |
| Shared behaviour | `assets/js/course/lesson.js` |
| Figures | `assets/js/course/ode-lecture-01.js` |
| Source notes | `assets/teaching-materials/m431/*-01-*.pdf` |
| Course data (lecture list, errata) | `_data/notes/m431.yml` |
| Sidebar lecture tree and course box | `_includes/lecture-tree.html`, `_includes/lecture-course.html` |
| Errata lists | `_includes/course-notes.html` (course page), `_includes/lecture-errata.html` (lecture page) |

When this guide and the reference page disagree, the page wins; then fix the guide.

**Names.** Each course has two names. Its *id* is the school course number it
started from (`m431`); the data file, the PDF folder, the figure scripts and
the `id="…"` of every include use it. Its *slug* is the subject (`calculus-3`,
`differential-equations`); page addresses and the page files use it
(`teaching/<slug>.html`, `teaching/<slug>/lecture-NN.html`,
`/teaching/<slug>/lecture-NN/`). The slug is the `slug:` field of the data file.
Courses are organised by subject, not by school: the same notes are revised
wherever Alex teaches the course again, and each says where it came from.

**Course data** (`_data/notes/<id>.yml`): `title`, `slug`, `summary` (one
sentence for the teaching page), `updated` (date of the last real change to the
course's web pages, shown as "(page updated …)"; it never claims the PDFs
changed; set it by hand, GitHub Pages cannot read it from Git), `origin` (a list:
`place`, `course`, `role`, optional `when`; add an entry when the notes are
revised for a course somewhere else), `errata`, and `sections` of files. Each
file has `label` and `file`, plus `short` (sidebar name), `web` and `updated`
once it has a web page. The teaching page (`teaching.html`, `_data/teaching.yml`)
lists the courses in the usual course sequence and counts PDFs and interactive
lectures itself.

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
6. In `_data/notes/<id>.yml`, give that lecture's entry
   `web: "/teaching/<slug>/lecture-NN/"` and `updated:` (the course page then shows
   "interactive version" and the sidebar tree links the page) and make sure it
   has a `short:` name for the tree. Add any errors you found to `errata`
   (section 8). Change the course's `updated:` too.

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
- Buttons are underlined text. The one exception is a collapsed section the
  reader must notice, such as Errata: a shaded bar with a scarlet left edge, an
  arrow that turns when it opens, and "Show"/"Hide" at the right (section 8).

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
permalink: /teaching/<slug>/lecture-NN/
title: "…"
description: "…"
katex: true
extra_css: /assets/css/course.css
---
<main class="page lesson-page">
  <div class="content">
    <header class="page-head"><div class="title-block">
      <div class="eyebrow">Calculus III · Lecture N</div>
      <h1>…</h1><p class="lede">…</p>
    </div></header>
{% raw %}
    <article class="article wide lesson">
      <section id="slug">
        <h3 class="section-label">1 · Name</h3>
        …
      </section>
{% endraw %}
{% include lecture-errata.html id="<id>" n="N" %}
{% raw %}
      <footer class="foot">…</footer>
    </article>
{% endraw %}
  </div>
  <aside class="meta-side lesson-side">
    {% include lecture-tree.html id="<id>" n="N" %}
    <section><h4>On this page</h4>
      <ul class="lesson-toc"><li><a class="plain" href="#slug">Name</a></li></ul></section>
    {% include lecture-course.html id="<id>" n="N" %}
  </aside>
</main>
<!-- KaTeX auto-render, then the page script: copy the two tags from Lecture 1 -->
```

Math is `\( … \)` and `\[ … \]`. Write `\lt` and `\gt` inside math.

Liquid tags (`{% include %}`) work only outside `{% raw %}`, so the errata
include closes the raw block and reopens it. `n` is the lecture number without
a leading zero.

**Sidebar.** `lecture-tree.html` lists every lecture in the course's first
section of `_data/notes/<id>.yml`, in order, by its `short:` name: past
lectures darker, the current one filled scarlet, later ones faint, and lectures
with no web page marked PDF and linked to the PDF. `lesson.js` moves the "On
this page" list under the current lecture, so leave that list in the page; its
links must be `#hash` links, because the highlight that follows scrolling reads
them. The rail scrolls on its own if it is taller than the window. Below `60em`
it sits under the article.

The eyebrow names the subject and lecture, not a school. Where the notes come
from is shown once, in the Course box (`lecture-course.html`: course page,
"First written at …", the original PDF and the page's `updated` date).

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

All math is typeset with KaTeX, including figure titles, buttons, legends,
slider names, captions and the labels inside 3D figures. Captions that change use
`Lesson.rich(element, text)` with `\( \)` around the math (`g.note` does this
for 3D figures). `g.label` and arrow labels take bare TeX. Buttons contain KaTeX
spans, so click handlers must use `event.target.closest("button")`.

The same holds for labels inside 2D canvas figures: never put a variable or a
formula in `c.fillText`. Use `mtext(c, tex, x, y, color, align, size, rotate)`
from `window.Lesson`. `fit(canvas)` clears those labels on each redraw; a figure
that repaints without `fit` must call `unmath(canvas)` first, or they pile up.
`fillText` is only for plain words and numbers.

## 8. Check the math, and record errors

- Verify every closed-form solution numerically (or with Wolfram), and every table.
- Do not copy errors forward. Fix them on the page, tell Alex exactly what
  changed, and record each error in a still-posted PDF as errata.
- Before saying a page is correct, search it for the wrong value too: a page can
  carry its own error (Lecture 3 of MATH 283 once had a plane constant of 7
  where the notes have 9).

**Errata** (the name used everywhere; not "known errors") live only in
`_data/notes/<id>.yml`, one entry per error:

```yaml
errata:
  - text: 'Gradients, Example 1: \(f_x(0,1,-1) = -1\), not \(+1\), so \(D_{\hat u} f = \tfrac{5}{13}\), not \(\tfrac{11}{13}\).'
    web: fixed
    lecture: 5
```

- `text`: where it is (topic and example), the correct value, and what the PDF
  has. Write all math in LaTeX inside `\( \)`, never as plain text
  (`D_u f`, `[[a, b], [c, d]]` and `M_y` show up as raw symbols). Use single
  quotes so backslashes survive, and double any apostrophe (`''`). Prefer
  `\tfrac` and `smallmatrix` so lines stay even.
- `web`: `fixed` when the PDF is wrong and the web page is right; `open` when
  both are wrong; `only` when just the web page is wrong. Leave it out when the
  lecture has no web page. The label reads "PDF, fixed online", "PDF and web
  page", "Web page" or "PDF only".
- `lecture`: the lecture number. Leave it out for reviews and supplements.
- Do not start `text` with "Lecture N": the label already says it.

The same entries appear in two places, so they never disagree:

- the course page, collapsed at the bottom, each tagged with its lecture and
  where the error is (`course-notes.html`; the course page front matter needs
  `katex: true`);
- the lecture page, collapsed above the footer, only that lecture's errors
  (`lecture-errata.html`). It shows nothing when there are none.

Both open themselves when the address ends in `#errata`.

**In the lecture text**, where an example's working differs from the PDF, put
one collapsed marker at that spot, so a student reading along with the PDF sees
it without the explanation getting in the way:

```html
<details class="erratum"><summary>Error in the PDF here</summary>
<p>The handwritten notes use \(f_x(P) = +1\) and get \(\tfrac{11}{13}\). The sign is wrong (see <a href="#errata">errata</a>).</p></details>
```

Use it only for errors in the PDF. A caveat that is not an error (a surface
that dips below the plane, a restriction the notes leave implicit) is ordinary
text or a `.caution` box.

## 9. Check the page

Preview (no Jekyll install needed):

```bash
python3 _tools/preview_course_page.py teaching/differential-equations/lecture-01.html
```

The preview serves the named page at `/` and every lecture at its permalink,
filling in the lecture tree and the lecture's errata list from
`_data/notes/<id>.yml`. If a preview server is refused access to
`~/Documents`, copy `_tools`, `_data`, `_includes`, `teaching`, `assets/css` and
`assets/js` elsewhere and run it from the copy.

The previewer does not serve the teaching page or course pages (`/teaching/<slug>/`), which need
Jekyll. After a change to `course-notes.html` or the errata data, check the
live course page once it is published, and say that you could not check it
beforehand.

Then confirm, on a desktop width and at 375px:

- no console errors, no `.katex-error` elements
- no sideways page scroll, no clipped text with every `details` opened
  (grid columns need `minmax(0, 1fr)`)
- controls work, figures draw
- the sidebar tree marks the right lecture, and its section links follow the scroll
- the errata bar opens and closes, `#errata` opens it, and its math is typeset
- title and headings fade in over a second or two; a screenshot taken sooner looks blank

If Alex says a change is not showing, check which browser and copy they are
viewing before redesigning anything.

## 10. Do not post

Student information of any kind, scanned student work, another instructor's or
coordinator's course materials, or borrowed figures and problems without asking
Alex. The repository (including this file) and the site are public.
