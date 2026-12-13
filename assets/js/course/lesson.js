// Shared behaviour for the course lesson pages: math rendering, worked solutions, flip cards,
// the contents rail, and small canvas helpers for the figures.
window.Lesson = (() => {
  const lesson = document.querySelector(".lesson");
  if (window.renderMathInElement) {
    renderMathInElement(lesson, {
      delimiters: [{ left: "\\[", right: "\\]", display: true }, { left: "\\(", right: "\\)", display: false }],
      throwOnError: false
    });
  }
  const $ = id => document.getElementById(id);
  const root = document.querySelector(".lesson-page");
  const css = name => getComputedStyle(root).getPropertyValue(name).trim();
  const C = {};
  for (const k of ["rise", "fall", "flat", "card", "grid", "ink", "ink-soft", "ink-faint", "accent"]) C[k] = css("--" + k);
  // The page's own section list hangs under the current lecture in the course tree
  const current = document.querySelector(".lecture-tree li.here"), toc = document.querySelector(".lesson-toc");
  if (current && toc) { const old = toc.closest("section"); current.append(toc); old.remove(); }
  const reduced = matchMedia("(prefers-reduced-motion: reduce)").matches;

  // Figure captions that change as the reader plays: re-render the math only when the text changes
  const tex = s => `\\(${s}\\)`;
  function rich(el, text) {
    if (!el || el.dataset.src === text) return;
    el.dataset.src = text;
    el.textContent = text;
    if (window.renderMathInElement) renderMathInElement(el, { delimiters: [{ left: "\\(", right: "\\)", display: false }], throwOnError: false });
  }

  // "Show me how" unrolls the working, and each step fades in as the page opens past it.
  if (!reduced) document.querySelectorAll(".how").forEach(how => {
    const work = how.querySelector(".work");
    how.querySelector("summary").addEventListener("click", e => {
      work.getAnimations({ subtree: true }).forEach(a => a.cancel());
      work.style.overflow = "";
      if (how.open) return;
      e.preventDefault();
      how.open = true;
      const height = work.offsetHeight, top = work.getBoundingClientRect().top;
      const ms = Math.min(2200, 900 + height);
      const offsets = [...work.children].map(el => el.getBoundingClientRect().top - top);
      work.style.overflow = "hidden";
      work.animate([{ height: "0px" }, { height: `${height}px` }], { duration: ms, easing: "cubic-bezier(0.45, 0, 0.25, 1)" })
        .onfinish = () => (work.style.overflow = "");
      [...work.children].forEach((el, i) => el.animate([{ opacity: 0 }, { opacity: 1 }],
        { duration: 900, delay: (offsets[i] / height) * ms * 0.75, easing: "ease-in-out", fill: "backwards" }));
    });
  });

  // "Your turn" cards: try the step, then flip to check it.
  document.querySelectorAll(".flip").forEach(card => {
    const faces = [...card.querySelectorAll(":scope > .face")];
    card.classList.add("ready");
    faces[1].inert = true;
    faces.forEach((face, i) => face.querySelector("button").addEventListener("click", () => {
      card.classList.toggle("turned", i === 0);
      faces[i].inert = true;
      faces[1 - i].inert = false;
      faces[1 - i].querySelector("button").focus({ preventScroll: true });
    }));
  });

  // Highlight the current section in the contents bar
  const links = [...document.querySelectorAll(".lesson-toc a")];
  const spy = () => {
    let current = null;
    for (const a of links) if (document.querySelector(a.hash).getBoundingClientRect().top < 220) current = a;
    links.forEach(a => a.setAttribute("aria-current", a === current));
  };
  addEventListener("scroll", spy, { passive: true });

  // ---- canvas helpers ----
  function fit(canvas) {
    const w = canvas.clientWidth, h = canvas.clientHeight, dpr = devicePixelRatio || 1;
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
      canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
    }
    const c = canvas.getContext("2d");
    c.setTransform(dpr, 0, 0, dpr, 0, 0);
    c.lineCap = c.lineJoin = "round";
    return { c, w, h };
  }
  // Map a data box onto a pixel rectangle, and draw a quiet grid with labels outside the data
  function axes(c, rect, box, xName, step = [1, 1]) {
    const [x0, x1, y0, y1] = box, [l, t, w, h] = rect;
    const X = x => l + (x - x0) / (x1 - x0) * w, Y = y => t + h - (y - y0) / (y1 - y0) * h;
    c.font = "11px 'IBM Plex Sans', sans-serif"; c.fillStyle = C["ink-faint"]; c.lineWidth = 1; c.strokeStyle = C.grid;
    c.textAlign = "center";
    const [sx, sy] = step, label = q => +q.toFixed(2);
    for (let x = Math.ceil(x0 / sx) * sx; x <= x1 + 1e-9; x += sx) { line(c, X(x), t, X(x), t + h); c.fillText(label(x), X(x), t + h + 15); }
    c.textAlign = "right";
    for (let y = Math.ceil(y0 / sy) * sy; y <= y1 + 1e-9; y += sy) { line(c, l, Y(y), l + w, Y(y)); c.fillText(label(y), l - 7, Y(y) + 4); }
    if (xName) { c.textAlign = "right"; c.fillText(xName, l + w - 6, t + h - 7); }
    return { X, Y, x0, x1, y0, y1, l, t, w, h };
  }
  function line(c, a, b, d, e) { c.beginPath(); c.moveTo(a, b); c.lineTo(d, e); c.stroke(); }
  function dot(c, x, y, r, fill) { c.beginPath(); c.arc(x, y, r, 0, 7); c.fillStyle = fill; c.fill(); c.lineWidth = 2; c.strokeStyle = C.card; c.stroke(); }
  function path(c, v, pts) { c.beginPath(); pts.forEach(([x, y], i) => i ? c.lineTo(v.X(x), v.Y(y)) : c.moveTo(v.X(x), v.Y(y))); c.stroke(); }
  const tone = m => Math.abs(m) < 0.06 ? C.flat : m > 0 ? C.rise : C.fall;

  // ---- one animation loop; only figures on screen are updated ----
  const figures = [];
  function register(el, tick) {
    const fig = { tick, visible: false };
    new IntersectionObserver(([e]) => (fig.visible = e.isIntersecting)).observe(el);
    figures.push(fig);
    return fig;
  }
  let last = performance.now();
  function loop(now) {
    const dt = Math.min(0.05, (now - last) / 1000); last = now;
    for (const f of figures) if (f.visible) f.tick(dt);
    requestAnimationFrame(loop);
  }

  // A figure that only needs redrawing when its inputs or its width change
  function view(canvas, draw) {
    let dirty = true, width = 0;
    register(canvas, () => {
      if (!dirty && canvas.clientWidth === width) return;
      width = canvas.clientWidth; dirty = false; draw();
    });
    return () => (dirty = true);
  }

  spy();
  requestAnimationFrame(loop);
  return { $, C, reduced, tex, rich, fit, axes, line, dot, path, tone, register, view };
})();
