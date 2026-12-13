// Calculus II, Lecture 6: frustum bands approaching a surface of revolution
(() => {
  const { $, C, fit, axes, line, path, view, rich } = window.Lesson;
  const PI = Math.PI;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));

  const canvas = $("demo-band-canvas"), nIn = $("band-n");
  // u runs along the axis, r(u) is the distance from it; "v" = vertical axis x = 0, "h" = horizontal axis y = 0
  const pre = {
    cup: { axis: "v", lo: 1, hi: 4, r: u => Math.sqrt(u), box: [-2.6, 2.6, 0, 4.4], step: [1, 1], tex: "\\tfrac\\pi6\\big(17\\sqrt{17} - 5\\sqrt5\\big)" },
    cubic: { axis: "h", lo: 0, hi: 2, r: u => u ** 3, box: [-0.2, 2.4, -8.8, 8.8], step: [0.5, 2], tex: "\\tfrac{\\pi}{27}\\big(145\\sqrt{145} - 1\\big)" },
    sphere: { axis: "h", lo: -1, hi: 1, r: u => Math.sqrt(Math.max(0, 1 - u * u)), box: [-1.6, 1.6, -1.25, 1.25], step: [0.5, 0.5], tex: "4\\pi" },
  };
  const sums = (p, n) => {
    let F = 0, Cy = 0;
    const d = (p.hi - p.lo) / n;
    for (let i = 0; i < n; i++) {
      const u0 = p.lo + i * d, u1 = u0 + d, r0 = p.r(u0), r1 = p.r(u1);
      F += PI * (r0 + r1) * Math.hypot(d, r1 - r0);
      Cy += 2 * PI * p.r(u0 + d / 2) * d;
    }
    return [F, Cy];
  };
  for (const k in pre) pre[k].exact = sums(pre[k], 20000)[0];
  let cur = pre.cup;
  const place = (p, u, r) => (p.axis === "v" ? [r, u] : [u, r]);

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), n = +nIn.value, p = cur, d = (p.hi - p.lo) / n;
    c.clearRect(0, 0, w, h);
    const v = axes(c, [46, 10, w - 60, h - 34], p.box, "x", p.step);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    // bands: filled quadrilaterals between consecutive nodes, on both sides, plus an ellipse at each node
    const nodes = Array.from({ length: n + 1 }, (_, i) => p.lo + i * d);
    for (let i = 0; i < n; i++) {
      const [u0, u1] = [nodes[i], nodes[i + 1]], [r0, r1] = [p.r(u0), p.r(u1)];
      const q = [place(p, u0, r0), place(p, u1, r1), place(p, u1, -r1), place(p, u0, -r0)];
      c.beginPath(); q.forEach(([x, y], k) => (k ? c.lineTo(v.X(x), v.Y(y)) : c.moveTo(v.X(x), v.Y(y)))); c.closePath();
      c.fillStyle = C.rise; c.globalAlpha = i % 2 ? 0.16 : 0.28; c.fill(); c.globalAlpha = 1;
    }
    c.strokeStyle = C.rise; c.lineWidth = 1.4;
    nodes.forEach(u => {
      const r = p.r(u), [x, y] = place(p, u, 0);
      const R = p.axis === "v" ? Math.abs(v.X(r) - v.X(0)) : Math.abs(v.Y(r) - v.Y(0));
      c.beginPath();
      if (p.axis === "v") c.ellipse(v.X(x), v.Y(y), R, R * 0.18, 0, 0, 2 * PI); else c.ellipse(v.X(x), v.Y(y), R * 0.18, R, 0, 0, 2 * PI);
      c.stroke();
    });
    [1, -1].forEach(s => {
      c.strokeStyle = C.rise; c.lineWidth = 2; path(c, v, nodes.map(u => place(p, u, s * p.r(u))));
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(u => place(p, u, s * p.r(u)), p.lo, p.hi, 300));
    });
    c.strokeStyle = C.accent; c.lineWidth = 2; c.setLineDash([7, 5]);
    if (p.axis === "v") line(c, v.X(0), v.t, v.X(0), v.t + v.h); else line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
    c.setLineDash([]); c.restore();
    const [F, Cy] = sums(p, n);
    $("band-n-out").textContent = n;
    rich($("band-note"), `${n} frustums: \\(${F.toFixed(3)}\\); exact \\(S = ${p.tex} \\approx ${p.exact.toFixed(3)}\\). Cylinders without the slant, \\(\\sum 2\\pi r\\,\\Delta u\\): \\(${Cy.toFixed(3)}\\), which converges to the wrong answer.`);
  });
  nIn.addEventListener("input", redraw);
  $("band-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-s]"); if (!b) return;
    cur = pre[b.dataset.s];
    $("band-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    redraw();
  });
  $("band-pre").querySelector("button").setAttribute("aria-pressed", "true");
})();
