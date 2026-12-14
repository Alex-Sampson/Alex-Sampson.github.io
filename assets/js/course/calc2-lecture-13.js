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
