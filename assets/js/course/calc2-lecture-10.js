// Calculus II, Lecture 10: Taylor polynomials approaching a function, with the interval of convergence
(() => {
  const { $, C, fit, axes, line, path, view, rich } = window.Lesson;
  const canvas = $("demo-taylor-canvas"), nIn = $("taylor-n");
  const fact = n => { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; };
  const J0 = x => { let s = 0; for (let n = 0; n < 60; n++) s += (-1) ** n * (x / 2) ** (2 * n) / fact(n) ** 2; return s; };
  const pre = {
    exp: { f: Math.exp, b: 0, c: n => 1 / fact(n), box: [-4, 4, -2, 12], step: [1, 2], I: [-Infinity, Infinity], tex: "R = \\infty" },
    sin: { f: Math.sin, b: 0, c: n => (n % 2 ? (-1) ** ((n - 1) / 2) / fact(n) : 0), box: [-10, 10, -2.5, 2.5], step: [2, 1], I: [-Infinity, Infinity], tex: "R = \\infty" },
    cos2: { f: x => Math.cos(Math.SQRT2 * x), b: 0, c: n => (n % 2 ? 0 : (-1) ** (n / 2) * 2 ** (n / 2) / fact(n)), box: [-7, 7, -2.5, 2.5], step: [1, 1], I: [-Infinity, Infinity], tex: "R = \\infty" },
    geo: { f: x => 1 / (1 - x), b: 0, c: () => 1, box: [-2, 2, -4, 8], step: [0.5, 2], I: [-1, 1], tex: "\\text{interval } (-1, 1)" },
    log: { f: x => -Math.log(4 - x), b: 3, c: n => (n ? 1 / n : 0), box: [1, 5, -3, 3], step: [0.5, 1], I: [2, 4], tex: "\\text{interval } [2, 4)" },
    bessel: { f: J0, b: 0, c: n => (n % 2 ? 0 : (-1) ** (n / 2) / (2 ** n * fact(n / 2) ** 2)), box: [-14, 14, -1, 1.4], step: [2, 0.5], I: [-Infinity, Infinity], tex: "R = \\infty" },
  };
  let cur = pre.exp;
  const T = (p, N, x) => { let s = 0, u = 1; for (let n = 0; n <= N; n++) { s += p.c(n) * u; u *= x - p.b; } return s; };
  const sample = (fn, a, b, n = 600) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  // break a polyline wherever it leaves the plot vertically, so asymptotes are not joined
  const pieces = (pts, lo, hi) => {
    const out = []; let curp = [];
    pts.forEach(([x, y]) => {
      if (Number.isFinite(y) && y > lo - (hi - lo) && y < hi + (hi - lo)) curp.push([x, y]);
      else if (curp.length) { out.push(curp); curp = []; }
    });
    if (curp.length) out.push(curp);
    return out;
  };
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), N = +nIn.value, p = cur;
    c.clearRect(0, 0, w, h);
    const v = axes(c, [46, 10, w - 60, h - 34], p.box, "x", p.step);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    const [a, b] = p.I;
    if (Number.isFinite(a)) {
      c.fillStyle = C.accent; c.globalAlpha = 0.09; c.fillRect(v.X(a), v.t, v.X(b) - v.X(a), v.h); c.globalAlpha = 1;
      c.strokeStyle = C.accent; c.lineWidth = 1.2; c.setLineDash([5, 4]);
      [a, b].forEach(x => line(c, v.X(x), v.t, v.X(x), v.t + v.h)); c.setLineDash([]);
    }
    const [lo, hi] = [p.box[2], p.box[3]];
    c.strokeStyle = C.ink; c.lineWidth = 2.4;
    pieces(sample(x => [x, p.f(x)], p.box[0], p.box[1]), lo, hi).forEach(q => path(c, v, q));
    c.strokeStyle = C.rise; c.lineWidth = 2;
    pieces(sample(x => [x, T(p, N, x)], p.box[0], p.box[1]), lo, hi).forEach(q => path(c, v, q));
    c.restore();
    $("taylor-n-out").textContent = N;
    const probe = p === pre.log ? 3.8 : p === pre.geo ? 0.8 : 1;
    const err = Math.abs(p.f(probe) - T(p, N, probe));
    rich($("taylor-note"), `\\(${p.tex}\\). At \\(x = ${probe}\\): \\(|f - T_{${N}}| = ${err < 1e-12 ? "0" : err.toExponential(2).replace("e", "\\times10^{") + "}"}\\).` +
      (Number.isFinite(a) ? " Outside the shaded interval the polynomials peel away from \\(f\\) however large \\(N\\) gets." : " Raise \\(N\\) and the agreement spreads further out."));
  });
  nIn.addEventListener("input", redraw);
  $("taylor-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-f]"); if (!b) return;
    cur = pre[b.dataset.f];
    $("taylor-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    redraw();
  });
  $("taylor-pre").querySelector("button").setAttribute("aria-pressed", "true");
})();
