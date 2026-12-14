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
  // Math in a figure is typeset by KaTeX, never drawn as canvas text. mtext places a label over the
  // canvas with its baseline at about y, as fillText would; fit() clears the labels for each redraw.
  const layers = new WeakMap();
  function place(canvas, L) {
    Object.assign(L.el.style, { left: `${canvas.offsetLeft}px`, top: `${canvas.offsetTop}px`, width: `${canvas.clientWidth}px`, height: `${canvas.clientHeight}px` });
  }
  // a figure that repaints without fit() calls this before placing its labels again
  function unmath(canvas) {
    const L = layers.get(canvas);
    if (L) { L.used = 0; place(canvas, L); for (const tag of L.el.children) tag.hidden = true; }
  }
  function mtext(c, src, x, y, color, align = "center", size = 14, rotate = 0) {
    const canvas = c.canvas;
    let L = layers.get(canvas);
    if (!L) {
      const wrap = document.createElement("div"), el = document.createElement("div");
      wrap.className = "cv-wrap"; el.className = "cv-math"; el.setAttribute("aria-hidden", "true");
      canvas.before(wrap); wrap.append(canvas, el);
      layers.set(canvas, (L = { el, used: 0 }));
      place(canvas, L);
    }
    const tag = L.el.children[L.used] || L.el.appendChild(document.createElement("span"));
    L.used++;
    if (tag.dataset.tex !== src) { tag.dataset.tex = src; katex.render(src, tag, { throwOnError: false }); }
    tag.hidden = false; tag.style.color = color; tag.style.fontSize = `${size}px`;
    const width = tag.offsetWidth;
    let left = x - (align === "right" ? width : align === "center" ? width / 2 : 0);
    if (!rotate) left = Math.max(1, Math.min(canvas.clientWidth - width - 1, left));
    tag.style.transform = `translate(${left}px, ${y - size * 0.35}px) translateY(-50%)` + (rotate ? ` rotate(${rotate}rad)` : "");
  }
  function fit(canvas) {
    const w = canvas.clientWidth, h = canvas.clientHeight, dpr = devicePixelRatio || 1;
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
      canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
    }
    const c = canvas.getContext("2d");
    c.setTransform(dpr, 0, 0, dpr, 0, 0);
    c.lineCap = c.lineJoin = "round";
    unmath(canvas);
    return { c, w, h };
  }
  // Map a data box onto a pixel rectangle, and draw a quiet grid with labels outside the data
  function axes(c, rect, box, xName, step = [1, 1]) {
    const [x0, x1, y0, y1] = box, [l, t, w, h] = rect;
    const X = x => l + (x - x0) / (x1 - x0) * w, Y = y => t + h - (y - y0) / (y1 - y0) * h;
    c.font = "11px 'IBM Plex Sans', sans-serif"; c.fillStyle = C["ink-faint"]; c.lineWidth = 1; c.strokeStyle = C.grid;
    c.textAlign = "center";
    const [sx, sy] = step, label = q => +q.toFixed(2);
    const twelfths = sx / Math.PI * 12, inPi = Math.abs(twelfths - Math.round(twelfths)) < 1e-6 && twelfths > 0.5;
    const piTex = q => {
      let n = Math.round(q / Math.PI * 12), d = 12;
      for (const k of [2, 2, 3]) if (n % k === 0 && d % k === 0) { n /= k; d /= k; }
      if (n === 0) return "0";
      const top = `${Math.abs(n) === 1 ? "" : Math.abs(n)}\\pi`;
      return (n < 0 ? "-" : "") + (d === 1 ? top : `\\tfrac{${top}}{${d}}`);
    };
    for (let x = Math.ceil(x0 / sx) * sx; x <= x1 + 1e-9; x += sx) {
      line(c, X(x), t, X(x), t + h);
      if (inPi) mtext(c, piTex(x), X(x), t + h + 17, C["ink-faint"], "center", 12);
      else c.fillText(label(x), X(x), t + h + 15);
    }
    c.textAlign = "right";
    for (let y = Math.ceil(y0 / sy) * sy; y <= y1 + 1e-9; y += sy) { line(c, l, Y(y), l + w, Y(y)); c.fillText(label(y), l - 7, Y(y) + 4); }
    if (xName) mtext(c, ({ "θ": "\\theta", "τ": "\\tau", "Re": "\\operatorname{Re}", "Re λ": "\\operatorname{Re}\\lambda" })[xName] || xName, l + w - 6, t + h - 7, C["ink-faint"], "right", 13);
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

  // ---- figures that play in named stages ----
  // steps(figure, { names, dur, redraw, formula }) adds Play / Back / Next / Start over / Jump to end,
  // a row of clickable stage labels, and (with formula: true) a strip above the picture where the
  // figure builds its formula one piece at a time. It returns an object whose st (stage) and t
  // (progress through it, 0 to 1) the figure reads when it draws; redraw is called on every change.
  // the scarlet as #rrggbb for KaTeX (the stylesheet may give it in oklch): paint one pixel, read it back
  const hotColor = (() => {
    const pc = document.createElement("canvas"); pc.width = pc.height = 1;
    const q = pc.getContext("2d", { willReadFrequently: true });
    q.fillStyle = C.accent; q.fillRect(0, 0, 1, 1);
    const [r, g, b] = q.getImageData(0, 0, 1, 1).data;
    return "#" + [r, g, b].map(v => v.toString(16).padStart(2, "0")).join("");
  })();
  const hot = s => `\\textcolor{${hotColor}}{${s}}`;
  const ease = t => (t < 0.5 ? 2 * t * t : 1 - 2 * (1 - t) ** 2);
  const clamp = t => Math.max(0, Math.min(1, t));

  function steps(fig, o) {
    const N = o.names.length, canvas = fig.querySelector("canvas");
    const anchor = () => canvas.closest(".stage-wrap") || canvas;
    const bar = document.createElement("div");
    bar.className = "stepper";
    bar.innerHTML = `<button type="button" class="play">▶ Play</button><span class="step-nav"><button type="button" class="step-btn" data-k="back" aria-label="Back one stage">◀ Back</button><span class="step-count" aria-live="polite"></span><button type="button" class="step-btn" data-k="next" aria-label="Next stage">Next ▶</button></span><span class="step-gap"></span><button type="button" class="step-btn quiet" data-k="reset">↺ Start over</button><button type="button" class="step-btn quiet" data-k="end">Jump to end</button>`;
    fig.querySelector(".demo-head").after(bar);
    let strip = null;
    if (o.formula) {
      strip = document.createElement("div");
      strip.className = "build";
      strip.setAttribute("aria-live", "polite");
      anchor().before(strip);
    }
    const ol = document.createElement("ol");
    ol.className = "stages pick";
    ol.style.setProperty("--n", N);
    ol.innerHTML = o.names.map((n, i) => `<li><button type="button"><b>${i + 1} · ${n}</b><span></span></button></li>`).join("");
    fig.querySelector("figcaption").before(ol);
    const items = [...ol.children], play = bar.querySelector(".play"), btn = k => bar.querySelector(`[data-k="${k}"]`);
    const dur = o.dur || Array(N).fill(3);

    // drive: { input, value(st, t) } lets the animation move a slider, until the reader drags it
    const s = { st: 0, t: 1, run: null, manual: false };
    let hold = 0, prev = 0, shown = "";
    const sync = () => {
      if (o.drive && !s.manual) o.drive.input.value = o.drive.value(s.st, s.t);
      items.forEach((li, i) => li.classList.toggle("on", i === s.st));
      const end = s.st === N - 1 && s.t >= 1;
      play.textContent = s.run === "play" ? "❚❚ Pause" : end ? "↺ Play again" : "▶ Play";
      bar.querySelector(".step-count").textContent = `Stage ${s.st + 1} of ${N}`;
      btn("back").disabled = s.st === 0;
      btn("next").disabled = end;
      btn("end").disabled = end;
      o.redraw();
    };
    const tick = now => {
      if (!s.run) return;
      const dt = Math.min(0.05, (now - prev) / 1000);
      prev = now;
      if (s.t < 1) s.t = reduced ? 1 : Math.min(1, s.t + dt / dur[s.st]);
      else if (s.run === "play" && s.st < N - 1) { hold += dt; if (hold > 0.7 || reduced) { s.st++; s.t = 0; hold = 0; } }
      else s.run = null;
      sync();
      if (s.run) requestAnimationFrame(tick);
    };
    const go = mode => { s.manual = false; s.run = mode; hold = 0; prev = performance.now(); sync(); requestAnimationFrame(tick); };
    play.addEventListener("click", () => {
      if (s.run === "play") { s.run = null; sync(); return; }
      if (s.st === N - 1 && s.t >= 1) { s.st = 0; s.t = 0; }
      go("play");
    });
    btn("next").addEventListener("click", () => {
      s.run = null;
      if (s.t < 1) { s.t = 1; s.manual = false; sync(); return; }
      if (s.st < N - 1) { s.st++; s.t = 0; go("step"); }
    });
    btn("back").addEventListener("click", () => { s.run = null; s.manual = false; s.st = Math.max(0, s.st - 1); s.t = 1; sync(); });
    btn("reset").addEventListener("click", () => { s.st = 0; s.t = 0; go("step"); });
    btn("end").addEventListener("click", () => { s.run = null; s.manual = false; s.st = N - 1; s.t = 1; sync(); });
    items.forEach((li, i) => li.querySelector("button").addEventListener("click", () => { s.st = i; s.t = 0; go("step"); }));

    // A formula wider than the figure shrinks to fit (phones), rather than scrolling
    const fitStrip = () => {
      if (!strip) return;
      strip.style.fontSize = "";
      const k = strip.querySelector(".katex");
      if (!k) return;
      let lo = Infinity, hi = -Infinity;
      for (const el of k.querySelectorAll("span")) {
        const r = el.getBoundingClientRect();
        if (r.width) { lo = Math.min(lo, r.left); hi = Math.max(hi, r.right); }
      }
      const room = strip.clientWidth - 28, need = hi - lo;
      if (need > room) strip.style.fontSize = `${Math.max(55, Math.floor(100 * room / need))}%`;
    };
    addEventListener("resize", fitStrip);
    if (o.drive) o.drive.input.addEventListener("input", () => { s.manual = true; s.run = null; sync(); });
    Object.assign(s, {
      sync,
      // the stage labels under the picture
      labels(list) { items.forEach((li, i) => rich(li.querySelector("span"), list[i] || "")); },
      // the formula strip: typeset only when the TeX changes, and fade it in
      formula(texStr) {
        if (!strip || texStr === shown) return;
        shown = texStr;
        if (window.katex) katex.render(texStr, strip, { displayMode: true, throwOnError: false }); else strip.textContent = texStr;
        fitStrip();
        strip.classList.remove("fresh"); void strip.offsetWidth; strip.classList.add("fresh");
      },
      // e.g. a preset changed: show the current stage complete
      settle() { s.run = null; s.t = 1; s.manual = false; sync(); }
    });
    return s;
  }

  spy();
  requestAnimationFrame(loop);
  return { $, C, reduced, tex, rich, fit, axes, line, dot, path, tone, register, view, steps, hot, ease, clamp, mtext, unmath };
})();
