// Calculus II, Lecture 13: a polar area built from sectors, in four stages with its integral
(() => {
  const { $, C, fit, line, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const PI = Math.PI;
  const canvas = $("demo-sector-canvas"), nIn = $("sector-n");
  // f: the curve; [a, b]: one sweep of the region; F(v): the TeX for f at the angle v
  const pre = {
    rose: { f: t => Math.cos(2 * t), a: -PI / 4, b: PI / 4, M: 1.1, exact: PI / 8, tex: "\\tfrac\\pi8", ghost: [0, 2 * PI],
            F: v => `\\cos 2${v}`, lim: "_{-\\pi/4}^{\\pi/4}", sweep: "-\\tfrac\\pi4 \\le \\theta \\le \\tfrac\\pi4" },
    card: { f: t => 2 * (1 + Math.cos(t)), a: 0, b: 2 * PI, M: 4.2, exact: 6 * PI, tex: "6\\pi",
            F: v => `2(1 + \\cos ${v})`, lim: "_0^{2\\pi}", sweep: "0 \\le \\theta \\le 2\\pi" },
    lima: { f: t => 2 + Math.sin(t), a: 0, b: 2 * PI, M: 3.3, exact: 4.5 * PI, tex: "\\tfrac{9\\pi}2",
            F: v => `2 + \\sin ${v}`, lim: "_0^{2\\pi}", sweep: "0 \\le \\theta \\le 2\\pi" },
    circ: { f: t => 3 * Math.sin(t), a: 0, b: PI, M: 3.3, exact: 2.25 * PI, tex: "\\tfrac{9\\pi}4",
            F: v => `3\\sin ${v}`, lim: "_0^{\\pi}", sweep: "0 \\le \\theta \\le \\pi",
            extra: " Over \\([0, 2\\pi]\\) the circle would be traced twice, and the sum would double." },
  };
  let cur = pre.rose;
  const fig = $("demo-sector");
  const S = steps(fig, {
    names: ["Sweep", "One sector", "Add up", "Limit"], dur: [3, 2.6, 3.4, 3.6], formula: true,
    redraw: () => redraw()
  });

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), p = cur, { st, t } = S, n0 = +nIn.value;
    const n = st === 3 && n0 < 80 ? Math.round(n0 + (80 - n0) * ease(clamp(t / 0.6))) : n0;
    c.clearRect(0, 0, w, h);
    const R = Math.min(w - 40, h - 30) / 2, ox = w / 2, oy = h / 2, k = R / p.M;
    const X = x => ox + k * x, Y = y => oy - k * y;
    // polar grid
    c.strokeStyle = C.grid; c.lineWidth = 1;
    for (let i = 1; i <= Math.ceil(p.M); i++) { c.beginPath(); c.arc(ox, oy, k * i, 0, 2 * PI); c.stroke(); }
    for (let j = 0; j < 12; j++) { const a = j * PI / 6; line(c, ox, oy, ox + R * Math.cos(a), oy - R * Math.sin(a)); }
    c.strokeStyle = C["ink-faint"]; line(c, ox - R, oy, ox + R, oy); line(c, ox, oy - R, ox, oy + R);

    const curve = (t0, t1, N = 500) => Array.from({ length: N }, (_, i) => { const q = t0 + (t1 - t0) * i / (N - 1), r = p.f(q); return [r * Math.cos(q), r * Math.sin(q)]; });
    // a sector from angle q0 to q1 with radius r (a negative r lies on the opposite side)
    const sector = (q0, q1, r, fill, alpha, stroke) => {
      const sh = r < 0 ? PI : 0;
      c.beginPath(); c.moveTo(ox, oy); c.arc(ox, oy, k * Math.abs(r), -(q0 + sh), -(q1 + sh), true); c.closePath();
      c.globalAlpha = alpha; c.fillStyle = fill; c.fill(); c.globalAlpha = 1;
      if (stroke) { c.strokeStyle = stroke; c.lineWidth = 1; c.stroke(); }
    };
    const d = (p.b - p.a) / n, mid = i => p.a + (i + 0.5) * d;
    const kk = Math.floor(n0 / 2), d0 = (p.b - p.a) / n0, q0 = p.a + kk * d0, rk = p.f(q0 + d0 / 2);

    // 1 · Sweep: a ray turns through one sweep and the curve is drawn behind it
    const reach = st === 0 ? p.a + (p.b - p.a) * ease(t) : p.b;
    if (p.ghost) { c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.3; path(c, { X, Y }, curve(...p.ghost)); }
    if (st === 0) {
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2; c.setLineDash([4, 4]); path(c, { X, Y }, curve(p.a, p.b)); c.setLineDash([]);
    }
    c.strokeStyle = C.ink; c.lineWidth = 2.4; path(c, { X, Y }, curve(p.a, Math.max(reach, p.a + 1e-6)));
    if (st === 0) {
      const r = p.f(reach), L = R * 1.02;
      c.strokeStyle = C.accent; c.lineWidth = 1.6;
      line(c, ox, oy, ox + L * Math.cos(reach), oy - L * Math.sin(reach));
      c.beginPath(); c.arc(X(r * Math.cos(reach)), Y(r * Math.sin(reach)), 5, 0, 2 * PI); c.fillStyle = C.accent; c.fill();
      c.font = "italic 15px 'Source Serif 4', serif"; c.fillStyle = C.accent;
      mtext(c, `\\theta = ${(reach / PI).toFixed(2)}\\pi`, ox + 12, oy - 12, C.accent, "left", 15);
    }
    // 2 · One sector: a thin wedge of the circle of radius r = f(θ*)
    if (st === 1) {
      c.strokeStyle = C.accent; c.globalAlpha = 0.5; c.setLineDash([5, 5]); c.lineWidth = 1.2;
      c.beginPath(); c.arc(ox, oy, k * Math.abs(rk), 0, 2 * PI); c.stroke(); c.setLineDash([]); c.globalAlpha = 1;
      const open = q0 + d0 * Math.max(0.02, ease(t));
      sector(q0, open, rk, C.accent, 0.4, C.accent);
      const sh = rk < 0 ? PI : 0, qm = q0 + d0 / 2 + sh;
      c.strokeStyle = C.accent; c.lineWidth = 2.2;
      line(c, ox, oy, X(Math.abs(rk) * Math.cos(qm)), Y(Math.abs(rk) * Math.sin(qm)));
      c.font = "italic 16px 'Source Serif 4', serif"; c.fillStyle = C.accent;
      const lx = X(0.55 * Math.abs(rk) * Math.cos(qm)), ly = Y(0.55 * Math.abs(rk) * Math.sin(qm));
      mtext(c, "r", lx + 8 * Math.sin(qm), ly + 8 * Math.cos(qm), C.accent, "center", 16);
      mtext(c, "\\Delta\\theta", X(1.08 * Math.abs(rk) * Math.cos(qm)), Y(1.08 * Math.abs(rk) * Math.sin(qm)) + 5, C.accent, "center", 16);
    }
    // 3 · Add up: n sectors, one after another
    let shown = 0, total = 0;
    if (st === 2) {
      const count = n * t;
      for (let i = 0; i < n; i++) {
        const a = clamp(count - i);
        if (a <= 0) break;
        const r = p.f(mid(i));
        sector(p.a + i * d, p.a + (i + 1) * d, r, i === kk ? C.accent : C.rise, (i % 2 ? 0.22 : 0.34) * a, C.rise);
        if (a >= 1) { shown++; total += 0.5 * r * r * d; }
      }
    }
    // 4 · Limit: thinner sectors, then the region itself
    if (st === 3) {
      const fade = clamp((t - 0.6) / 0.4);
      for (let i = 0; i < n; i++) { const r = p.f(mid(i)); total += 0.5 * r * r * d; if (fade < 1) sector(p.a + i * d, p.a + (i + 1) * d, r, C.rise, (i % 2 ? 0.22 : 0.34) * (1 - fade)); }
      if (fade > 0) {
        c.beginPath(); curve(p.a, p.b).forEach(([x, y], i) => (i ? c.lineTo(X(x), Y(y)) : c.moveTo(X(x), Y(y)))); c.closePath();
        c.globalAlpha = 0.35 * fade; c.fillStyle = C.rise; c.fill(); c.globalAlpha = 1;
      }
      c.strokeStyle = C.ink; c.lineWidth = 2.4; path(c, { X, Y }, curve(p.a, p.b));
    }

    // caption, stage labels and the formula
    $("sector-n-out").textContent = n0;
    const notes = [
      `The ray turns from \\(\\theta = a\\) to \\(\\theta = b\\) and its tip traces \\(r = ${p.F("\\theta")}\\) exactly once: \\(${p.sweep}\\).`,
      `One thin wedge of angle \\(\\Delta\\theta\\) is almost a sector of the circle of radius \\(r = f(\\theta^*)\\). A full circle has area \\(\\pi r^2\\); a sector of angle \\(\\Delta\\theta\\) is the fraction \\(\\Delta\\theta / 2\\pi\\) of it, so its area is \\(\\tfrac12 r^2\\,\\Delta\\theta\\).`,
      `${shown} of ${n} sectors: \\(\\sum\\tfrac12 f(\\theta_i^*)^2\\,\\Delta\\theta = ${total.toFixed(5)}\\).`,
      `${n} sectors: \\(${total.toFixed(5)}\\). As \\(n \\to \\infty\\) the sum becomes the integral: area \\(${p.tex} \\approx ${p.exact.toFixed(5)}\\).${p.extra || ""}`
    ];
    rich($("sector-note"), notes[st]);
    S.labels(["the ray traces the curve once", "one sector: \\(\\tfrac12 r^2\\,\\Delta\\theta\\)", "add up \\(n\\) sectors", "let \\(n \\to \\infty\\): the integral"]);
    const sq = v => `\\tfrac12\\big(${p.F(v)}\\big)^2`;
    S.formula([
      `${hot(`\\underbrace{r = ${p.F("\\theta")}}_{\\text{the curve}}`)},\\qquad ${hot(`\\underbrace{${p.sweep}}_{\\text{one sweep}}`)}`,
      `\\Delta A = ${hot(`\\underbrace{${sq("\\theta")}}_{\\frac12 r^2}`)}\\;\\;${hot("\\underbrace{\\Delta\\theta}_{\\text{angle}}")}`,
      `A \\approx ${hot("\\underbrace{\\sum_{i=1}^{n}}_{\\text{add up } n}")} \\underbrace{${sq("\\theta_i")}}_{\\frac12 r^2}\\;\\;\\underbrace{\\Delta\\theta}_{\\text{angle}}`,
      `A = ${hot(`\\underbrace{\\int${p.lim}}_{n \\to \\infty}`)} ${sq("\\theta")}\\,${hot("d\\theta")} ${hot(`= ${p.tex} \\approx ${p.exact.toFixed(3)}`)}`
    ][st]);
  });

  nIn.addEventListener("input", () => { if (S.st < 2) { S.st = 2; S.t = 1; } S.settle(); });
  $("sector-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-c]"); if (!b) return;
    cur = pre[b.dataset.c];
    $("sector-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    S.settle();
  });
  $("sector-pre").querySelector("button").setAttribute("aria-pressed", "true");
  S.sync();
})();

// Area between two polar curves: inside the limaçon, outside the circle, which is traced twice on [0, 2π]
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const PI = Math.PI;
  const canvas = $("demo-between-canvas");
  const lima = q => 2 + Math.sin(q), circ = q => 3 * Math.sin(q);
  // area swept from 0 to q: the integrals of r^2 / 2
  const aL = q => 2.25 * q + 2 - 2 * Math.cos(q) - Math.sin(2 * q) / 8;
  const aC = q => 2.25 * q - (9 / 8) * Math.sin(2 * q);
  const S = steps($("demo-between"), { names: ["The limaçon", "The circle, once", "The circle, again", "Subtract once"], dur: [3.4, 2.8, 2.8, 2], formula: true, redraw: () => redraw() });

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), { st, t } = S, e = ease(t);
    c.clearRect(0, 0, w, h);
    const narrow = w < 640;
    const box = narrow ? [8, 8, w - 16, h * 0.54 - 8] : [8, 8, w * 0.48 - 8, h - 16];
    const rr = narrow ? [34, h * 0.54 + 34, w - 46, h * 0.46 - 62] : [w * 0.48 + 40, 30, w * 0.52 - 52, h - 66];

    // ---- left: the two curves; the window is x in [-2.6, 2.6], y in [-1.45, 3.45] ----
    const k = Math.min(box[2] / 5.2, box[3] / 4.9), ox = box[0] + box[2] / 2, oy = box[1] + box[3] / 2 + k * 1.0;
    const X = x => ox + k * x, Y = y => oy - k * y, at = (f, q) => [f(q) * Math.cos(q), f(q) * Math.sin(q)];
    const pts = (f, a, b, n = 300) => Array.from({ length: n }, (_, i) => at(f, a + (b - a) * i / (n - 1)));
    const trace = list => list.forEach(([x, y], i) => (i ? c.lineTo(X(x), Y(y)) : c.moveTo(X(x), Y(y))));
    const swept = (f, a, b, col, alpha) => { c.beginPath(); c.moveTo(ox, oy); pts(f, a, b).forEach(([x, y]) => c.lineTo(X(x), Y(y))); c.closePath(); c.globalAlpha = alpha; c.fillStyle = col; c.fill(); c.globalAlpha = 1; };
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, X(-2.55), oy, X(2.55), oy); line(c, ox, Y(-1.35), ox, Y(3.35));

    const qL = st === 0 ? 2 * PI * e : 2 * PI;                        // how far each curve has been swept
    const qC = st === 0 ? 0 : st === 1 ? PI * e : st === 2 ? PI + PI * e : 2 * PI;
    if (st < 3) {
      if (qL > 0.01) swept(lima, 0, qL, C.rise, 0.2);
      if (qC > 0.01) swept(circ, 0, Math.min(qC, PI), C.accent, 0.28);
      if (st === 2 && qC > PI + 0.01) swept(circ, PI, qC, C.accent, 0.38);   // painted a second time
    } else {                                                          // the limaçon with the disc removed
      c.beginPath(); trace(pts(lima, 0, 2 * PI)); c.closePath(); trace(pts(circ, 0, PI)); c.closePath();
      c.globalAlpha = 0.2 + 0.18 * e; c.fillStyle = C.rise; c.fill("evenodd"); c.globalAlpha = 1;
    }
    c.lineWidth = 2.4; c.strokeStyle = C.rise; path(c, { X, Y }, pts(lima, 0, Math.max(qL, 0.01)));
    if (qC > 0.01) { c.strokeStyle = C.accent; path(c, { X, Y }, pts(circ, 0, Math.min(qC, PI))); }
    // the moving ray; when r < 0 it points one way and the curve is on the other
    const moving = (st === 0 && t < 1) || (st === 1 && t < 1) || st === 2;
    if (moving) {
      const q = st === 0 ? qL : qC, f = st === 0 ? lima : circ, [x, y] = at(f, q), back = f(q) < -0.05;
      if (back) {
        c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.3; c.setLineDash([4, 4]); line(c, ox, oy, X(1.3 * Math.cos(q)), Y(1.3 * Math.sin(q))); c.setLineDash([]);
        mtext(c, "\\theta", X(1.45 * Math.cos(q)), Y(1.45 * Math.sin(q)) + 4, C["ink-soft"], "center", 14);
      }
      c.strokeStyle = C.ink; c.lineWidth = 1.5; line(c, ox, oy, X(x), Y(y)); dot(c, X(x), Y(y), 5, st === 0 ? C.rise : C.accent);
    }
    mtext(c, "r = 2 + \\sin\\theta", X(1.25), Y(-1.12), C.rise, "left", 14);
    if (st >= 1) mtext(c, "r = 3\\sin\\theta", ox, Y(1.55), st === 2 ? C.ink : C.accent, "center", 14);
    if (st === 2 && t > 0.5) mtext(c, "\\text{lap 2}", ox, Y(1.05), C.ink, "center", 13);
    if (st === 3) mtext(c, "A", X(-1.55), Y(0.2), C.ink, "center", 18);

    // ---- right: the area swept so far, against theta ----
    const v = axes(c, rr, [0, 2 * PI, 0, 15.5], "θ", [PI / 2, 5]);
    mtext(c, "\\text{area swept by angle }\\theta", v.l, v.t - 13, C["ink-soft"], "left", 14);
    [[9 * PI / 4, "\\tfrac{9\\pi}{4}"], [9 * PI / 2, "\\tfrac{9\\pi}{2}"]].forEach(([a, tx]) => {
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.setLineDash([3, 5]); line(c, v.l, v.Y(a), v.l + v.w, v.Y(a)); c.setLineDash([]);
      mtext(c, tx, v.l + 8, v.Y(a) - 11, C["ink-soft"], "left", 14);
    });
    const graph = (fn, a, b, col, dash) => { if (b - a < 0.02) return; c.strokeStyle = col; c.lineWidth = 2.4; c.setLineDash(dash || []); path(c, v, Array.from({ length: 200 }, (_, i) => { const q = a + (b - a) * i / 199; return [q, fn(q)]; })); c.setLineDash([]); };
    graph(aL, 0, qL, C.rise);
    graph(aC, 0, Math.min(qC, PI), C.accent);
    if (st >= 2) graph(aC, PI, qC, C.accent, [7, 5]);
    if (st === 3) { c.strokeStyle = C["ink-faint"]; c.setLineDash([2, 4]); line(c, v.X(PI), v.Y(aC(PI)), v.X(2 * PI), v.Y(aC(PI))); c.setLineDash([]); }
    if (qL > 0.01) dot(c, v.X(qL), v.Y(aL(qL)), 4.5, C.rise);
    if (qC > 0.01) dot(c, v.X(st === 3 ? PI : qC), v.Y(aC(st === 3 ? PI : qC)), 4.5, C.accent);
    if (qL > 2.6) mtext(c, "\\text{limaçon}", v.X(2.55), v.Y(aL(2.55)) - 10, C.rise, "right", 14);
    if (qC >= PI - 0.01) mtext(c, "\\text{circle}", v.X(2.4), v.Y(aC(2.4)) + 22, C.accent, "left", 14);
    if (st === 3) {                                                   // the answer is the gap between them
      const x = v.X(2 * PI) - 7, a = v.Y(aL(2 * PI)), b = v.Y(aC(PI));
      c.strokeStyle = C.ink; c.lineWidth = 2; line(c, x, a, x, a + (b - a) * e); line(c, x - 5, a, x + 5, a); if (t >= 1) line(c, x - 5, b, x + 5, b);
      mtext(c, "A", x - 10, (a + b) / 2 + 6, C.ink, "right", 17);
    }

    const num = x => x.toFixed(3);
    rich($("between-note"), [
      `The limaçon is traced exactly once as \\(\\theta\\) runs from \\(0\\) to \\(2\\pi\\). Area swept so far: \\(${num(aL(qL))}\\).`,
      `The circle is finished already at \\(\\theta = \\pi\\). Area swept so far: \\(${num(aC(qC))}\\), heading for \\(\\pi\\big(\\tfrac32\\big)^2\\).`,
      `For \\(\\theta \\gt \\pi\\), \\(r = 3\\sin\\theta\\) is negative, so the point goes round the same circle again. Run to \\(2\\pi\\), the integral counts the disc twice, and limaçon minus circle would be \\(\\tfrac{9\\pi}2 - \\tfrac{9\\pi}2 = 0\\): no area at all.`,
      `Sweep each curve once, over its own range: the limaçon over \\([0, 2\\pi]\\), the circle over \\([0, \\pi]\\). The shaded region has area \\(A = \\tfrac{9\\pi}4 \\approx ${num(9 * PI / 4)}\\).`
    ][st]);
    S.labels(["\\(0 \\le \\theta \\le 2\\pi\\)", "\\(0 \\le \\theta \\le \\pi\\)", "\\(\\pi \\le \\theta \\le 2\\pi\\): the trap", "limaçon minus disc"]);
    S.formula([
      `A_{\\text{out}} = \\int_0^{2\\pi}\\tfrac12(2 + \\sin\\theta)^2\\,d\\theta = ${hot("\\tfrac{9\\pi}{2}")}`,
      `A_{\\text{in}} = \\int_0^{\\pi}\\tfrac12(3\\sin\\theta)^2\\,d\\theta = ${hot("\\tfrac{9\\pi}{4}")}`,
      `\\int_0^{${hot("2\\pi")}}\\tfrac12(3\\sin\\theta)^2\\,d\\theta = ${hot("\\tfrac{9\\pi}{2}")} = 2A_{\\text{in}}`,
      `A = \\tfrac{9\\pi}{2} - \\tfrac{9\\pi}{4} = ${hot("\\tfrac{9\\pi}{4}")}`
    ][st]);
  });
  S.st = 0; S.sync();
})();

// Example 3's trap: without the absolute value the two halves of the integral cancel
(() => {
  const { $, C, fit, axes, line, dot, view, rich, steps, hot, ease, mtext } = window.Lesson;
  const R = String.raw, PI = Math.PI;
  const canvas = $("demo-abs-canvas"), qIn = $("abs-q");
  const S = steps($("demo-abs"), { names: ["Without the bars", "Flip", "With the bars"], dur: [6, 3, 6], formula: true, redraw: () => redraw(),
    drive: { input: qIn, value: (st, t) => (st === 1 ? 2 * PI : 2 * PI * t) } });
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), { st, t } = S, q = +qIn.value;
    c.clearRect(0, 0, w, h);
    const narrow = w < 560;
    // the cardioid r = 2(1 + cos θ), traced up to θ
    const box = narrow ? [0, 0, w, h * 0.42] : [0, 0, w * 0.4, h];
    const u = Math.min(box[2] / 5.8, box[3] / 6.2), ox = box[0] + box[2] / 2 - 1.6 * u, oy = box[1] + box[3] / 2;
    const P = a => { const r = 2 * (1 + Math.cos(a)); return [ox + r * Math.cos(a) * u, oy - r * Math.sin(a) * u]; };
    const trace = (from, to, col, width) => {
      c.strokeStyle = col; c.lineWidth = width; c.beginPath();
      for (let i = 0; i <= 100; i++) { const [x, y] = P(from + (to - from) * i / 100); i ? c.lineTo(x, y) : c.moveTo(x, y); }
      c.stroke();
    };
    c.strokeStyle = C.grid; c.lineWidth = 1; line(c, ox - 0.8 * u, oy, ox + 4.4 * u, oy); line(c, ox, oy - 3 * u, ox, oy + 3 * u);
    trace(0, 2 * PI, C["ink-faint"], 1.2);
    trace(0, Math.min(q, PI), C.rise, 3);
    if (q > PI) trace(PI, q, st === 0 ? C.accent : C.rise, 3);
    dot(c, ...P(q), 5, C.ink);

    // the integrand against θ
    const rect = narrow ? [34, h * 0.45, w - 46, h * 0.55 - 28] : [w * 0.43 + 24, 18, w * 0.57 - 36, h - 48];
    const v = axes(c, rect, [0, 2 * PI, -4.8, 4.8], "θ", [PI / 2, 2]);
    const flip = st === 0 ? 0 : st === 1 ? ease(t) : 1;
    const y = a => { const f = 4 * Math.cos(a / 2); return f < 0 ? f * (1 - 2 * flip) : f; };
    const fill = (from, to, col) => {
      if (to <= from) return;
      c.beginPath(); c.moveTo(v.X(from), v.Y(0));
      for (let i = 0; i <= 80; i++) { const a = from + (to - from) * i / 80; c.lineTo(v.X(a), v.Y(y(a))); }
      c.lineTo(v.X(to), v.Y(0)); c.closePath(); c.globalAlpha = 0.28; c.fillStyle = col; c.fill(); c.globalAlpha = 1;
      c.strokeStyle = col; c.lineWidth = 2.6; c.beginPath();
      for (let i = 0; i <= 80; i++) { const a = from + (to - from) * i / 80; i ? c.lineTo(v.X(a), v.Y(y(a))) : c.moveTo(v.X(a), v.Y(y(a))); }
      c.stroke();
    };
    c.strokeStyle = C.ink; c.lineWidth = 1.2; line(c, v.X(0), v.Y(0), v.X(2 * PI), v.Y(0));
    const upTo = st === 1 ? 2 * PI : q;
    fill(0, Math.min(upTo, PI), C.rise);
    fill(PI, upTo, flip < 0.5 ? C.accent : C.rise);
    mtext(c, st === 0 ? R`4\cos\tfrac\theta2` : R`4\,\big|\cos\tfrac\theta2\big|`, v.X(0.55), v.Y(4.25), C.rise, "left", 15);
    if (upTo > 1.6) mtext(c, "+8", v.X(1.15), v.Y(1.5), C.ink, "center", 15);
    if (upTo > 4.6) mtext(c, flip < 0.5 ? "-8" : "+8", v.X(2 * PI - 1.15), v.Y(flip < 0.5 ? -1.5 : 1.5), C.ink, "center", 15);

    const signed = 8 * Math.sin(q / 2), length = q <= PI ? signed : 16 - signed;
    $("abs-q-out").textContent = q.toFixed(2);
    rich($("abs-note"), [
      R`Running total without the bars: \(8\sin\tfrac\theta2 = ${signed.toFixed(2)}\). Past \(\theta = \pi\) the integrand is negative, so the total shrinks while the curve keeps getting longer.`,
      R`A length cannot be taken away. Where \(\cos\tfrac\theta2 \lt 0\), the square root is \(-\cos\tfrac\theta2\): the lower piece flips up.`,
      R`Running length with the bars: \(${length.toFixed(2)}\). Both halves of the cardioid count, \(8 + 8 = 16\).`
    ][st]);
    S.labels([R`\(8 - 8 = 0\)`, R`\(|\cdot|\)`, R`\(8 + 8 = 16\)`]);
    S.formula([
      R`\int_0^{2\pi} 4\cos\tfrac\theta2\,d\theta = ${hot("0")}`,
      R`\sqrt{16\cos^2\tfrac\theta2} = ${hot(R`4\,\big|\cos\tfrac\theta2\big|`)}`,
      R`L = \int_0^{2\pi} 4\,\big|\cos\tfrac\theta2\big|\,d\theta = ${hot("16")}`
    ][st]);
  });
  S.st = 0; S.sync();
})();
