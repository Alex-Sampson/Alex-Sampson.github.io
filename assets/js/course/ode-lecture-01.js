// Lecture 1: math rendering and three animated figures
(() => {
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
  function axes(c, rect, box, xName) {
    const [x0, x1, y0, y1] = box, [l, t, w, h] = rect;
    const X = x => l + (x - x0) / (x1 - x0) * w, Y = y => t + h - (y - y0) / (y1 - y0) * h;
    c.font = "11px 'IBM Plex Sans', sans-serif"; c.fillStyle = C["ink-faint"]; c.lineWidth = 1; c.strokeStyle = C.grid;
    c.textAlign = "center";
    for (let x = Math.ceil(x0); x <= x1; x++) { line(c, X(x), t, X(x), t + h); c.fillText(x, X(x), t + h + 15); }
    c.textAlign = "right";
    for (let y = Math.ceil(y0); y <= y1; y++) { line(c, l, Y(y), l + w, Y(y)); c.fillText(y, l - 7, Y(y) + 4); }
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

  // ======== Figure 1: direction field ========
  const equations = {
    logistic: { f: (x, y) => 2 * y - y * y, box: [-2, 4, -1, 3.6], eq: [[0, false], [2, true]], note: "Every positive solution tends to y = 2." },
    gompertz: { f: (x, y) => y > 0 ? -y * Math.log(y) : NaN, box: [-1, 6, 0, 3], eq: [[1, true]], note: "Defined for y > 0. Solutions tend to y = 1." },
    shift: { f: (x, y) => (x + y - 2) ** 2, box: [-2, 2, -1, 5], note: "Not autonomous, so there is no phase line." },
    cubic: { f: (x, y) => y * (y - 1) * (3 - y), box: [-2, 4, -1, 4], eq: [[0, true], [1, false], [3, true]], note: "Two stable equilibria, one unstable." }
  };
  const field = (() => {
    const canvas = $("field-canvas");
    let eq = equations.logistic, curves = [], hover = null, v, W, H, flowing = !reduced, particles = [], base;

    function trace(x, y, dir) {
      const [a, b, lo, hi] = eq.box, pts = [[x, y]], ds = (b - a) / 400;
      const slope = (x, y) => { const m = eq.f(x, y), n = Math.hypot(1, m); return [dir / n, dir * m / n]; };
      for (let i = 0; i < 3000; i++) {
        const k1 = slope(x, y), k2 = slope(x + ds / 2 * k1[0], y + ds / 2 * k1[1]);
        const k3 = slope(x + ds / 2 * k2[0], y + ds / 2 * k2[1]), k4 = slope(x + ds * k3[0], y + ds * k3[1]);
        x += ds / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
        y += ds / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
        if (!Number.isFinite(x + y) || x < a || x > b || y < lo - 0.3 || y > hi + 0.3) break;
        pts.push([x, y]);
      }
      return pts;
    }
    const curve = (x, y) => ({ x, y, fwd: trace(x, y, 1), back: trace(x, y, -1), age: reduced ? 9 : 0 });

    // direction of the field in pixels, for unit-length drawing
    function pixelDir(x, y) {
      const m = eq.f(x, y);
      const dx = v.w / (v.x1 - v.x0), dy = -m * v.h / (v.y1 - v.y0), n = Math.hypot(dx, dy);
      return [dx / n, dy / n, m];
    }
    const spawn = p => Object.assign(p, { x: v.x0 + Math.random() * (v.x1 - v.x0), y: v.y0 + Math.random() * (v.y1 - v.y0), age: 0, life: 1.2 + Math.random() * 2.5, trail: [] });

    // grid, slope marks, equilibria and phase line are drawn once and reused each frame
    function layout() {
      const s = fit(canvas); W = s.w; H = s.h;
      base = document.createElement("canvas"); base.width = canvas.width; base.height = canvas.height;
      const c = base.getContext("2d"); c.setTransform(canvas.width / W, 0, 0, canvas.height / H, 0, 0); c.lineCap = "round";
      const gutter = eq.eq ? 66 : 34;
      v = axes(c, [gutter, 10, W - gutter - 14, H - 34], eq.box, "x");
      const nx = Math.round(v.w / 34), ny = Math.round(v.h / 30);
      c.lineWidth = 1.6; c.globalAlpha = 0.34;
      for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
        const x = v.x0 + (i + 0.5) * (v.x1 - v.x0) / nx, y = v.y0 + (j + 0.5) * (v.y1 - v.y0) / ny;
        const [ux, uy, m] = pixelDir(x, y);
        if (!Number.isFinite(m)) continue;
        c.strokeStyle = tone(m);
        line(c, v.X(x) - ux * 6, v.Y(y) - uy * 6, v.X(x) + ux * 6, v.Y(y) + uy * 6);
      }
      c.globalAlpha = 1;
      if (eq.eq) phaseLine(c);
      particles = Array.from({ length: Math.round(W * H / 3200) }, () => spawn({}));
    }
    function phaseLine(c) {
      const px = 24;
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.5; line(c, px, v.t, px, v.t + v.h);
      const marks = [v.y0, ...eq.eq.map(e => e[0]), v.y1];
      for (let i = 0; i + 1 < marks.length; i++) {
        const a = marks[i], b = marks[i + 1]; if (b - a < 0.2) continue;
        const mid = (a + b) / 2, m = eq.f(0, mid), d = m > 0 ? -1 : 1, y = v.Y(mid);
        c.strokeStyle = tone(m); c.lineWidth = 3;
        c.beginPath(); c.moveTo(px - 6, y - d * 6); c.lineTo(px, y + d * 2); c.lineTo(px + 6, y - d * 6); c.stroke();
      }
      for (const [y, stable] of eq.eq) {
        c.setLineDash([5, 5]); c.strokeStyle = C["ink-soft"]; c.lineWidth = 1; line(c, v.l, v.Y(y), v.l + v.w, v.Y(y)); c.setLineDash([]);
        c.beginPath(); c.arc(px, v.Y(y), 6, 0, 7); c.fillStyle = stable ? C.ink : C.card; c.fill(); c.strokeStyle = C.ink; c.lineWidth = 2; c.stroke();
      }
    }

    function frame(dt) {
      if (canvas.clientWidth !== W || canvas.clientHeight !== H) layout();
      const c = canvas.getContext("2d"); c.setTransform(canvas.width / W, 0, 0, canvas.height / H, 0, 0);
      c.clearRect(0, 0, W, H); c.drawImage(base, 0, 0, W, H);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip(); c.lineCap = "round";
      if (flowing) {
        const sx = (v.x1 - v.x0) / v.w, sy = (v.y1 - v.y0) / v.h;
        for (const p of particles) {
          const [ux, uy, m] = pixelDir(p.x, p.y);
          p.age += dt;
          if (!Number.isFinite(m) || p.age > p.life || p.x > v.x1 || p.y < v.y0 || p.y > v.y1) { spawn(p); continue; }
          p.x += ux * 55 * dt * sx; p.y -= uy * 55 * dt * sy;
          p.trail.push([p.x, p.y]); if (p.trail.length > 14) p.trail.shift();
          const fade = Math.min(1, p.age * 3, (p.life - p.age) * 2);
          c.strokeStyle = tone(m);
          for (let i = 1; i < p.trail.length; i++) {
            c.globalAlpha = fade * i / p.trail.length; c.lineWidth = 0.8 + 2.2 * i / p.trail.length;
            line(c, v.X(p.trail[i - 1][0]), v.Y(p.trail[i - 1][1]), v.X(p.trail[i][0]), v.Y(p.trail[i][1]));
          }
        }
        c.globalAlpha = 1;
      }
      if (hover) { c.setLineDash([4, 5]); c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.5; path(c, v, hover.fwd); path(c, v, hover.back); c.setLineDash([]); }
      for (const k of curves) {
        k.age += dt;
        const g = Math.min(1, Math.max(0, k.age) / 1.1), ease = 1 - (1 - g) ** 3;
        for (const pts of [k.fwd, k.back]) {
          const part = pts.slice(0, Math.max(1, Math.ceil(pts.length * ease)));
          c.strokeStyle = C.card; c.lineWidth = 5; path(c, v, part);
          c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, part);
        }
        if (k.age > 0) dot(c, v.X(k.x), v.Y(k.y), 4.5, C.accent);
      }
      c.restore();
    }
    const at = e => {
      const r = canvas.getBoundingClientRect(), x = v.x0 + (e.clientX - r.left - v.l) / v.w * (v.x1 - v.x0), y = v.y0 + (v.t + v.h - (e.clientY - r.top)) / v.h * (v.y1 - v.y0);
      return x >= v.x0 && x <= v.x1 && Number.isFinite(eq.f(x, y)) ? [x, y] : null;
    };
    function add(x, y, delay = 0) {
      if (!Number.isFinite(x + y) || !Number.isFinite(eq.f(x, y))) return;
      const k = curve(x, y); if (!reduced) k.age = -delay; curves.push(k);
    }
    function set(name) {
      eq = equations[name]; curves = []; hover = null; layout();
      $("field-note").textContent = eq.note;
      document.querySelectorAll("#field-eq button").forEach(b => b.setAttribute("aria-pressed", b.dataset.eq === name));
    }
    canvas.addEventListener("pointermove", e => { if (e.pointerType !== "mouse") return; const p = at(e); hover = p && curve(...p); });
    canvas.addEventListener("pointerleave", () => (hover = null));
    canvas.addEventListener("click", e => { const p = at(e); if (p) add(...p); });
    $("field-eq").addEventListener("click", e => { if (e.target.dataset.eq) { set(e.target.dataset.eq); add(0, start[e.target.dataset.eq]); } });
    const start = { logistic: 0.5, gompertz: 0.3, shift: 2, cubic: 1.4 };
    $("field-draw").addEventListener("click", () => add(parseFloat($("field-x0").value), parseFloat($("field-y0").value)));
    $("field-clear").addEventListener("click", () => (curves = []));
    $("field-sweep").addEventListener("click", () => {
      curves = [];
      const n = 11;
      for (let i = 0; i < n; i++) add(0, v.y0 + (i + 0.5) / n * (v.y1 - v.y0), i * 0.12);
    });
    const flowButton = $("field-flow");
    flowButton.setAttribute("aria-pressed", flowing);
    flowButton.addEventListener("click", () => { flowing = !flowing; flowButton.setAttribute("aria-pressed", flowing); });
    set("logistic"); add(0, 0.5);
    return { frame };
  })();
  register($("field-canvas"), field.frame);

  // ======== Figure 2: Euler's method ========
  (() => {
    const canvas = $("euler-canvas"), hIn = $("euler-h"), y0In = $("euler-y0"), play = $("euler-play");
    const stages = [...document.querySelectorAll(".stages li")];
    const END = 5, f = y => 2 * y - y * y;
    let pts, exact, shown = 0, u = null, playing = false;
    const clamp = (x, a, b) => Math.min(b, Math.max(a, x));
    const ease = x => x < 0.5 ? 2 * x * x : 1 - (2 - 2 * x) ** 2 / 2;
    const total = () => pts.length - 1;
    // one step takes about two seconds; long runs speed up so Play stays watchable
    const duration = () => playing ? clamp(18 / total(), 0.16, 2.2) : 2.2;

    function reset(all) {
      const h = +hIn.value, y0 = +y0In.value;
      exact = x => 2 / (1 + (2 - y0) / y0 * Math.exp(-2 * x));
      pts = [[0, y0]];
      for (let n = 1; n * h <= END + 1e-9; n++) pts.push([n * h, pts[n - 1][1] + h * f(pts[n - 1][1])]);
      shown = all ? total() : 0; u = null; setPlaying(false);
      $("euler-h-out").textContent = h.toFixed(2); $("euler-y0-out").textContent = y0.toFixed(1);
      draw();
    }
    function setPlaying(on) { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; }
    function arrow(c, x0, y0, x1, y1) {
      const a = Math.atan2(y1 - y0, x1 - x0), L = Math.hypot(x1 - x0, y1 - y0), head = Math.min(9, L / 2);
      line(c, x0, y0, x1, y1);
      line(c, x1, y1, x1 - head * Math.cos(a - 0.45), y1 - head * Math.sin(a - 0.45));
      line(c, x1, y1, x1 - head * Math.cos(a + 0.45), y1 - head * Math.sin(a + 0.45));
    }

    function draw() {
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const v = axes(c, [34, 10, w - 48, h - 34], [0, END, 0, 3.5], "x");
      // faint direction field behind everything
      c.strokeStyle = C.flat; c.lineWidth = 1.2; c.globalAlpha = 0.3;
      for (let x = 0.125; x < END; x += 0.25) for (let y = 0.125; y < 3.5; y += 0.25) {
        const dx = v.w / END, dy = -f(y) * v.h / 3.5, n = Math.hypot(dx, dy);
        line(c, v.X(x) - dx / n * 4, v.Y(y) - dy / n * 4, v.X(x) + dx / n * 4, v.Y(y) + dy / n * 4);
      }
      c.globalAlpha = 1;
      c.strokeStyle = C.rise; c.lineWidth = 2.4;
      path(c, v, Array.from({ length: 241 }, (_, i) => [END * i / 240, exact(END * i / 240)]));

      const vis = pts.slice(0, shown + 1), small = total() > 30;
      c.strokeStyle = C.fall; c.lineWidth = 1; c.globalAlpha = 0.45; c.setLineDash([3, 3]);
      for (const [x, y] of vis) line(c, v.X(x), v.Y(y), v.X(x), v.Y(exact(x)));
      c.setLineDash([]); c.globalAlpha = 1; c.lineWidth = 2.2; path(c, v, vis);
      vis.forEach(([x, y]) => dot(c, v.X(x), v.Y(y), small ? 2.5 : 4.5, C.fall));

      if (u !== null) {
        const a = pts[shown], b = pts[shown + 1], ax = v.X(a[0]), ay = v.Y(a[1]), bx = v.X(b[0]), by = v.Y(b[1]);
        const grow = ease(clamp(u / 0.38, 0, 1)), move = ease(clamp((u - 0.45) / 0.42, 0, 1)), fade = 1 - clamp((u - 0.88) / 0.12, 0, 1);
        const detail = duration() > 0.6;
        if (detail) {
          // rise-over-run triangle, then the arrow along the measured slope
          if (bx - ax > 44) {
            c.globalAlpha = grow * fade; c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.setLineDash([4, 4]);
            line(c, ax, ay, bx, ay); line(c, bx, ay, bx, by); c.setLineDash([]);
            c.fillStyle = C["ink-soft"]; c.font = "11px 'IBM Plex Mono', monospace";
            c.textAlign = "center"; c.fillText("h", (ax + bx) / 2, ay + (by <= ay ? 14 : -6));
            if (Math.abs(by - ay) > 14) { c.textAlign = "left"; c.fillText("h·slope", bx + 7, (ay + by) / 2 + 4); }
          }
          c.globalAlpha = fade; c.strokeStyle = C.ink; c.lineWidth = 2;
          if (grow > 0.02) arrow(c, ax, ay, ax + (bx - ax) * grow, ay + (by - ay) * grow);
          c.globalAlpha = 1;
        }
        const t = detail ? move : u;
        if (t > 0) {
          const tx = ax + (bx - ax) * t, ty = ay + (by - ay) * t;
          c.strokeStyle = C.fall; c.lineWidth = 3; line(c, ax, ay, tx, ty);
          dot(c, tx, ty, small ? 3 : 6, C.fall);
        }
        if (u > 0.88) { c.globalAlpha = 0.5 * (1 - fade); c.strokeStyle = C.fall; c.lineWidth = 2; c.beginPath(); c.arc(bx, by, 6 + 12 * (1 - fade), 0, 7); c.stroke(); c.globalAlpha = 1; }
      }
      describe();
    }

    // the three stages of a step, written out with this step's numbers
    function describe() {
      const i = u === null ? Math.max(0, shown - 1) : shown, waiting = u === null && shown === 0;
      const a = pts[i], b = pts[i + 1], m = f(a[1]);
      const text = [
        `at (${a[0].toFixed(2)}, ${a[1].toFixed(3)}) the slope is ${m.toFixed(3)}`,
        waiting ? "move right by h along that slope" : `${a[1].toFixed(3)} + ${(+hIn.value).toFixed(2)} × ${m.toFixed(3)} = ${b[1].toFixed(3)}`,
        waiting ? "record the new point and repeat" : `new point (${b[0].toFixed(2)}, ${b[1].toFixed(3)})`
      ];
      const active = u === null ? -1 : u < 0.45 ? 0 : u < 0.87 ? 1 : 2;
      stages.forEach((li, k) => {
        const span = li.querySelector("span");
        if (span.textContent !== text[k]) span.textContent = text[k];
        li.classList.toggle("on", k === active);
      });
      const done = pts.slice(0, shown + 1);
      const err = Math.max(...done.map(([x, y]) => Math.abs(y - exact(x))));
      $("euler-note").textContent = `${shown} of ${total()} steps · largest error so far ${err.toFixed(3)}`;
    }

    function begin() { if (shown < total()) u = 0; else setPlaying(false); }
    let dirty = true;
    register(canvas, dt => {
      if (u !== null) {
        u += dt / duration();
        if (u >= 1) { shown++; u = null; if (playing) begin(); }
        dirty = true;
      }
      if (dirty || canvas.clientWidth !== +canvas.dataset.w) { canvas.dataset.w = canvas.clientWidth; draw(); dirty = false; }
    });
    play.addEventListener("click", () => {
      if (playing) return setPlaying(false);
      if (shown >= total()) { shown = 0; u = null; }
      setPlaying(true); if (u === null) begin(); dirty = true;
    });
    $("euler-step").addEventListener("click", () => {
      setPlaying(false);
      if (u !== null) { shown++; u = null; }
      if (shown >= total()) shown = 0;
      if (reduced) shown++; else begin();
      dirty = true;
    });
    $("euler-back").addEventListener("click", () => { setPlaying(false); if (u !== null) u = null; else shown = Math.max(0, shown - 1); dirty = true; });
    $("euler-reset").addEventListener("click", () => reset(false));
    $("euler-all").addEventListener("click", () => reset(true));
    hIn.addEventListener("input", () => reset(true));
    y0In.addEventListener("input", () => reset(true));
    reset(false);
  })();

  // ======== Figure 3: Gompertz growth ========
  (() => {
    const canvas = $("gomp-canvas"), y0In = $("gomp-y0"), aIn = $("gomp-a"), tIn = $("gomp-t"), play = $("gomp-play");
    let playing = false, t = +tIn.value;
    function draw() {
      const y0 = +y0In.value, A = +aIn.value, y = s => Math.exp(Math.log(y0) * Math.exp(-A * s));
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const side = Math.min(h, w * 0.36), cx = side / 2 + 4, cy = h / 2 - 8, unit = side * 0.27;
      const mass = y(t), r = unit * Math.sqrt(mass);
      const glow = c.createRadialGradient(cx - r * 0.3, cy - r * 0.3, r * 0.1, cx, cy, r);
      glow.addColorStop(0, "#b8776b"); glow.addColorStop(1, C.accent);
      c.beginPath();
      for (let i = 0; i <= 90; i++) {
        const q = i / 90 * Math.PI * 2, wob = 1 + 0.025 * Math.sin(7 * q + 2 * t) + 0.018 * Math.sin(11 * q - 3 * t);
        const px = cx + r * wob * Math.cos(q), py = cy + r * wob * Math.sin(q);
        i ? c.lineTo(px, py) : c.moveTo(px, py);
      }
      c.fillStyle = glow; c.fill();
      c.setLineDash([4, 5]); c.strokeStyle = C.ink; c.lineWidth = 1.2; c.beginPath(); c.arc(cx, cy, unit, 0, 7); c.stroke(); c.setLineDash([]);
      c.fillStyle = C["ink-soft"]; c.textAlign = "center"; c.font = "12px 'IBM Plex Sans', sans-serif";
      c.fillText(`mass ${mass.toFixed(3)}`, cx, h - 8);
      const v = axes(c, [side + 30, 10, w - side - 44, h - 34], [0, 8, 0, 2.6], "t");
      c.setLineDash([5, 5]); c.strokeStyle = C["ink-soft"]; c.lineWidth = 1; line(c, v.l, v.Y(1), v.l + v.w, v.Y(1)); c.setLineDash([]);
      const upto = s => Array.from({ length: 201 }, (_, i) => [s * i / 200, y(s * i / 200)]);
      c.strokeStyle = C.flat; c.globalAlpha = 0.4; c.lineWidth = 1.5; path(c, v, upto(8)); c.globalAlpha = 1;
      c.strokeStyle = C.accent; c.lineWidth = 2.6; path(c, v, upto(t));
      dot(c, v.X(t), v.Y(mass), 5, C.accent);
      $("gomp-y0-out").textContent = y0.toFixed(2); $("gomp-a-out").textContent = A.toFixed(1); $("gomp-t-out").textContent = t.toFixed(1);
      $("gomp-note").textContent = y0 < 1 ? "Below 1: the tumor grows." : y0 > 1 ? "Above 1: the tumor shrinks." : "At equilibrium.";
    }
    function setPlaying(on) { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; }
    play.addEventListener("click", () => { if (!playing && t >= 8) t = 0; setPlaying(!playing); });
    tIn.addEventListener("input", () => { setPlaying(false); t = +tIn.value; });
    register(canvas, dt => {
      if (playing) { t = Math.min(8, t + dt * 1.4); tIn.value = t; if (t >= 8) setPlaying(false); }
      draw();
    });
    draw();
  })();

  spy();
  requestAnimationFrame(loop);
})();
