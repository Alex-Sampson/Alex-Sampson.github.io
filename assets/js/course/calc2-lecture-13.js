// Calculus II, Lecture 13: circular sectors approaching a polar area
(() => {
  const { $, C, fit, line, path, view, rich } = window.Lesson;
  const PI = Math.PI;
  const canvas = $("demo-sector-canvas"), nIn = $("sector-n");
  const pre = {
    rose: { f: t => Math.cos(2 * t), a: -PI / 4, b: PI / 4, M: 1.1, exact: PI / 8, tex: "\\tfrac\\pi8", ghost: [0, 2 * PI] },
    card: { f: t => 2 * (1 + Math.cos(t)), a: 0, b: 2 * PI, M: 4.2, exact: 6 * PI, tex: "6\\pi" },
    lima: { f: t => 2 + Math.sin(t), a: 0, b: 2 * PI, M: 3.3, exact: 4.5 * PI, tex: "\\tfrac{9\\pi}2" },
    circ: { f: t => 3 * Math.sin(t), a: 0, b: PI, M: 3.3, exact: 2.25 * PI, tex: "\\tfrac{9\\pi}4", extra: "Over \\([0, 2\\pi]\\) the circle would be swept twice, and the sum would double." },
  };
  let cur = pre.rose;
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), n = +nIn.value, p = cur;
    c.clearRect(0, 0, w, h);
    const R = Math.min(w - 40, h - 30) / 2, ox = w / 2, oy = h / 2, k = R / p.M;
    const X = x => ox + k * x, Y = y => oy - k * y;
    // grid
    c.strokeStyle = C.grid; c.lineWidth = 1;
    for (let i = 1; i <= Math.ceil(p.M); i++) { c.beginPath(); c.arc(ox, oy, k * i, 0, 2 * PI); c.stroke(); }
    for (let j = 0; j < 12; j++) { const a = j * PI / 6; line(c, ox, oy, ox + R * Math.cos(a), oy - R * Math.sin(a)); }
    c.strokeStyle = C["ink-faint"]; line(c, ox - R, oy, ox + R, oy); line(c, ox, oy - R, ox, oy + R);
    // sectors (a negative f puts the sector on the opposite side; its area is the same)
    const d = (p.b - p.a) / n; let S = 0;
    for (let i = 0; i < n; i++) {
      const t0 = p.a + i * d, r = p.f(t0 + d / 2), rr = Math.abs(r), sh = r < 0 ? PI : 0;
      S += 0.5 * r * r * d;
      c.beginPath(); c.moveTo(ox, oy); c.arc(ox, oy, k * rr, -(t0 + sh), -(t0 + d + sh), true); c.closePath();
      c.fillStyle = C.rise; c.globalAlpha = i % 2 ? 0.2 : 0.32; c.fill(); c.globalAlpha = 1;
      c.strokeStyle = C.rise; c.lineWidth = 1; c.stroke();
    }
    const N = 600, [g0, g1] = p.ghost || [p.a, p.b];
    const curve = (t0, t1) => Array.from({ length: N }, (_, i) => { const t = t0 + (t1 - t0) * i / (N - 1), r = p.f(t); return [r * Math.cos(t), r * Math.sin(t)]; });
    if (p.ghost) { c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.4; path(c, { X, Y }, curve(g0, g1)); }
    c.strokeStyle = C.ink; c.lineWidth = 2.4; path(c, { X, Y }, curve(p.a, p.b));
    $("sector-n-out").textContent = n;
    rich($("sector-note"), `${n} sectors: \\(\\sum\\tfrac12 f(\\theta_i^*)^2\\,\\Delta\\theta = ${S.toFixed(5)}\\); exact area \\(${p.tex} \\approx ${p.exact.toFixed(5)}\\).${p.extra ? " " + p.extra : ""}`);
  });
  nIn.addEventListener("input", redraw);
  $("sector-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-c]"); if (!b) return;
    cur = pre[b.dataset.c];
    $("sector-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    redraw();
  });
  $("sector-pre").querySelector("button").setAttribute("aria-pressed", "true");
})();
