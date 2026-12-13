// Calculus II, Lecture 5: slicing solids of revolution; polygons approaching a curve
(() => {
  const { $, C, fit, axes, line, path, view, rich } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const PI = Math.PI;

  // ======== Figure 1: disks, washers, shells ========
  // Everything is described in axis coordinates (u along the axis, r distance from it),
  // then placed on the page on either side of the axis.
  (() => {
    const canvas = $("demo-rev-canvas"), nIn = $("rev-n");
    const pre = {
      disk: { axis: "v", c: 0, box: [-8, 8, 0, 2.4], step: [2, 0.5], kind: "disk", lo: 1, hi: 2,
              out: u => Math.exp(u), inn: () => 0, exact: PI / 2 * (Math.exp(4) - Math.exp(2)), exTex: "\\tfrac\\pi2(e^4 - e^2)",
              region: () => [[1, 0], ...sample(u => [u, Math.exp(u)], 1, 2, 60), [2, 0]] },
      washer: { axis: "h", c: 0, box: [-0.25, 1.4, -4.8, 4.8], step: [0.5, 2], kind: "disk", lo: 0, hi: 1,
              out: u => 8 * u - 4 * u * u, inn: u => 4 * u, exact: 16 * PI / 5, exTex: "\\tfrac{16\\pi}{5}",
              region: () => [...sample(u => [u, 4 * u], 0, 1, 2), ...sample(u => [u, 8 * u - 4 * u * u], 1, 0, 60)] },
      shell: { axis: "v", c: 0, box: [-4, 4, 0, 6.6], step: [1, 1], kind: "shell", lo: 1, hi: 3,
              h: r => 6 / r, exact: 24 * PI, exTex: "24\\pi",
              region: () => [...sample(r => [6 / r, r], 1, 3, 60), [0, 3], [0, 1]] },
      shell3: { axis: "v", c: 3, box: [-0.6, 6.6, 0, 4.6], step: [1, 1], kind: "shell", lo: 1, hi: 3,
              h: r => (3 - r) ** 2, exact: 8 * PI, exTex: "8\\pi",
              region: () => [...sample(r => [(3 - r) ** 2, r], 1, 3, 60), [0, 3], [0, 1]] },
    };
    let cur = pre.disk;
    // (u, r, side) -> page coordinates
    const place = (p, u, r, s) => (p.axis === "v" ? [p.c + s * r, u] : [u, p.c + s * r]);
    const poly = (c, v, pts, fill, alpha, stroke, width) => {
      c.beginPath();
      pts.forEach(([x, y], i) => (i ? c.lineTo(v.X(x), v.Y(y)) : c.moveTo(v.X(x), v.Y(y))));
      c.closePath();
      if (fill) { c.fillStyle = fill; c.globalAlpha = alpha; c.fill(); c.globalAlpha = 1; }
      if (stroke) { c.strokeStyle = stroke; c.lineWidth = width; c.stroke(); }
    };
    const rect = (p, u0, u1, r0, r1, s) => [place(p, u0, r0, s), place(p, u1, r0, s), place(p, u1, r1, s), place(p, u0, r1, s)];
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), n = +nIn.value, p = cur, d = (p.hi - p.lo) / n;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], p.box, "x", p.step);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      const reg = p.region();
      poly(c, v, reg.map(([u, r]) => place(p, u, r, -1)), C["ink-faint"], 0.12, C["ink-faint"], 1.2);
      poly(c, v, reg.map(([u, r]) => place(p, u, r, 1)), C["ink-soft"], 0.2, C.ink, 2);
      let V = 0;
      for (let i = 0; i < n; i++) {
        const a = p.lo + i * d, m = a + d / 2;
        let pieces;
        if (p.kind === "disk") {
          const R = p.out(m), r = p.inn(m); V += PI * (R * R - r * r) * d;
          pieces = [rect(p, a, a + d, r, R, 1), rect(p, a, a + d, r, R, -1)];
        } else {
          const H = p.h(m); V += 2 * PI * m * H * d;
          pieces = [rect(p, 0, H, a, a + d, 1), rect(p, 0, H, a, a + d, -1)];
        }
        pieces.forEach((q, k) => poly(c, v, q, C.rise, k ? 0.16 : 0.32, C.rise, 1));
      }
      c.strokeStyle = C.accent; c.lineWidth = 2; c.setLineDash([7, 5]);
      if (p.axis === "v") line(c, v.X(p.c), v.t, v.X(p.c), v.t + v.h); else line(c, v.l, v.Y(p.c), v.l + v.w, v.Y(p.c));
      c.setLineDash([]); c.restore();
      $("rev-n-out").textContent = n;
      const what = p.kind === "shell" ? "shells" : p === pre.washer ? "washers" : "disks";
      const extra = p === pre.shell ? " For this region every midpoint sum is exact, because radius × height \\(= x\\cdot\\tfrac6x = 6\\) is constant." : "";
      rich($("rev-note"), `${n} ${what}: total \\(${V.toFixed(4)}\\); exact \\(V = ${p.exTex} \\approx ${p.exact.toFixed(4)}\\).${extra}`);
    });
    nIn.addEventListener("input", redraw);
    $("rev-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-p]"); if (!b) return;
      cur = pre[b.dataset.p];
      $("rev-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    $("rev-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();

  // ======== Figure 2: arc length ========
  (() => {
    const canvas = $("demo-arc-canvas"), nIn = $("arc-n");
    const pre = {
      wave: { P: t => [t, 2 + Math.sin(t)], a: 0.6, b: 7.2, box: [0, 7.8, 0, 3.4], step: [1, 1] },
      lncos: { P: t => [t, Math.log(Math.cos(t))], a: 0, b: PI / 3, box: [-0.05, 1.15, -0.8, 0.1], step: [0.25, 0.25], tex: "\\ln(2 + \\sqrt3)" },
      quart: { P: t => [t ** 4 / 8 + 1 / (4 * t * t), t], a: 1, b: 2, box: [0, 2.2, 0.9, 2.1], step: [0.5, 0.25], tex: "\\tfrac{33}{16}" },
    };
    const polyLen = (p, n) => {
      let L = 0, [x0, y0] = p.P(p.a);
      for (let i = 1; i <= n; i++) { const [x1, y1] = p.P(p.a + (p.b - p.a) * i / n); L += Math.hypot(x1 - x0, y1 - y0); x0 = x1; y0 = y1; }
      return L;
    };
    for (const k in pre) pre[k].exact = polyLen(pre[k], 20000);
    let cur = pre.wave;
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), n = +nIn.value, p = cur;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], p.box, "x", p.step);
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(p.P, p.a, p.b, 400));
      const pts = Array.from({ length: n + 1 }, (_, i) => p.P(p.a + (p.b - p.a) * i / n));
      c.strokeStyle = C.rise; c.lineWidth = 2; path(c, v, pts);
      pts.forEach(([x, y]) => { c.fillStyle = C.rise; c.beginPath(); c.arc(v.X(x), v.Y(y), 3.5, 0, 2 * PI); c.fill(); });
      const L = polyLen(p, n);
      $("arc-n-out").textContent = n;
      rich($("arc-note"), `polygon length \\(${L.toFixed(5)}\\); arc length \\(${p.tex ? p.tex + " \\approx " : ""}${p.exact.toFixed(5)}\\). The polygon is always shorter: a chord is the shortest path between its endpoints.`);
    });
    nIn.addEventListener("input", redraw);
    $("arc-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-c]"); if (!b) return;
      cur = pre[b.dataset.c];
      $("arc-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    $("arc-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();
})();
