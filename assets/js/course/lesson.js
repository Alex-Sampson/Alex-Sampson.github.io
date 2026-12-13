// Shared behaviour for the course lesson pages: math rendering, stepped solutions,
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
  const reduced = matchMedia("(prefers-reduced-motion: reduce)").matches;

  // "Show me how" fills in one step at a time. A step is a paragraph and the equations under it.
  document.querySelectorAll(".how").forEach(how => {
    const work = how.querySelector(".work"), steps = [];
    for (const el of [...work.children]) {
      if (el.tagName === "P" || !steps.length) steps.push([]);
      steps[steps.length - 1].push(el);
    }
    if (reduced || steps.length < 2) return;
    const bar = document.createElement("div"); bar.className = "stepper";
    bar.innerHTML = '<button type="button" class="primary">Next step</button><button type="button">Pause</button><button type="button">Show all</button><button type="button">Replay</button><span class="count" aria-live="polite"></span>';
    const [next, pause, all, replay] = bar.querySelectorAll("button"), count = bar.querySelector(".count");
    work.after(bar);
    let n = 0, timer = null, auto = true;
    const update = () => {
      const done = n >= steps.length;
      next.hidden = pause.hidden = all.hidden = done; replay.hidden = !done;
      pause.textContent = auto ? "Pause" : "Auto-play";
      count.textContent = done ? `${n} steps` : `step ${n} of ${steps.length}`;
    };
    // wait long enough to read what just appeared
    const wait = () => Math.min(7000, 1800 + steps[n - 1].reduce((t, el) => t + (el.tagName === "P" ? el.textContent.length * 22 : 1200), 0));
    function show(follow) {
      steps[n].forEach((el, i) => { el.hidden = false; el.style.animationDelay = `${i * 0.55}s`; el.classList.add("arrive"); });
      const last = steps[n][steps[n].length - 1];
      n++; update();
      if (follow && last.getBoundingClientRect().bottom > innerHeight - 40) scrollBy({ top: last.getBoundingClientRect().bottom - innerHeight + 90, behavior: "smooth" });
    }
    function schedule() {
      clearTimeout(timer);
      if (auto && how.open && n < steps.length) timer = setTimeout(() => {
        // only carry on while the reader is still looking at the end of the explanation
        const r = bar.getBoundingClientRect();
        if (r.top < innerHeight + 40 && r.bottom > 80) show(true);
        schedule();
      }, wait());
    }
    function restart() {
      clearTimeout(timer); n = 0; auto = true;
      steps.flat().forEach(el => { el.hidden = true; el.classList.remove("arrive"); });
      show(false); schedule();
    }
    how.addEventListener("toggle", () => { if (how.open && n === 0) restart(); else schedule(); });
    how.closest(".answer").addEventListener("toggle", e => { if (!e.currentTarget.open) clearTimeout(timer); });
    next.addEventListener("click", () => { show(true); schedule(); });
    pause.addEventListener("click", () => { auto = !auto; update(); schedule(); });
    all.addEventListener("click", () => { clearTimeout(timer); while (n < steps.length) show(false); });
    replay.addEventListener("click", restart);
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
  return { $, C, reduced, fit, axes, line, dot, path, tone, register, view };
})();
