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

Every example and practice question has two layers: **Solution** (final answer
only) and, inside it, **Show me how** (the full explanation).

```html
<div class="example">            <!-- or class="quiz" -->
  <h4>Example 1</h4>
  <p>The problem.</p>
  <details class="answer">
    <summary>Solution</summary>
    <div class="final">\[ \text{answer} \]</div>
    <details class="how">
      <summary>Show me how</summary>
      <div class="work">
<p><strong>What we do first.</strong> Why we do it:</p>
\[ … \]
<p><strong>Next move.</strong> …</p>
      </div>
    </details>
  </details>
</div>
```

**Show me how** reveals itself one step at a time. A step starts at each `<p>` in
`.work` and includes the equations after it. Next step, Pause, Show all and
Replay are added by the script; it waits when scrolled off screen.

That behaviour, KaTeX rendering, the contents rail and the canvas helpers live
in `assets/js/course/lesson.js`. Load it before the page's own script, which
holds only that page's figures (`const { … } = window.Lesson;`). Use
`view(canvas, draw)` for a figure that redraws on input, and `register` for one
that animates.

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
