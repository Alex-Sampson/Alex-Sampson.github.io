// Calculus II, Lecture 1: integration by parts as areas; two antiderivatives that differ by a constant
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const shade = (c, v, pts, color) => {
    c.fillStyle = color; c.globalAlpha = 0.22; c.beginPath();
    pts.forEach(([x, y], i) => (i ? c.lineTo(v.X(x), v.Y(y)) : c.moveTo(v.X(x), v.Y(y))));
    c.closePath(); c.fill(); c.globalAlpha = 1;
  };

  // ======== Figure 1: ∫u dv + ∫v du = uv ========
  (() => {
    const canvas = $("demo-parts-canvas"), bIn = $("parts-b");
    const pre = {
      ln: { a: 1, lo: 1, hi: 8, u: Math.log, v: x => x, box: [0, 2.3, 0, 8.6], step: [0.5, 1],
            vdu: b => b - 1, udv: b => b * Math.log(b) - b + 1,
            tex: "\\int_1^b \\ln x\\,dx = b\\ln b - \\int_1^b x\\cdot\\tfrac1x\\,dx" },
      xe: { a: 0, lo: 0, hi: 2, u: x => x, v: Math.exp, box: [0, 2.2, 0, 7.9], step: [0.5, 1],
            vdu: b => Math.exp(b) - 1, udv: b => (b - 1) * Math.exp(b) + 1,
            tex: "\\int_0^b x e^x\\,dx = b e^b - \\int_0^b e^x\\,dx" },
    };
    let cur = pre.ln;
    const fmt = q => q.toFixed(3);
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = cur, b = p.lo + (p.hi - p.lo) * +bIn.value;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], p.box, "u", p.step);
      c.fillStyle = C["ink-faint"]; c.textAlign = "left"; c.fillText("v", v.l + 6, v.t + 12);
      const curve = sample(x => [p.u(x), p.v(x)], p.a, b);
      const ua = p.u(p.a), va = p.v(p.a), ub = p.u(b), vb = p.v(b);
      shade(c, v, [[ua, 0], ...curve, [ub, 0]], C.rise);              // ∫ v du: between the curve and the u-axis
      shade(c, v, [[0, va], ...curve, [0, vb]], C.accent);             // ∫ u dv: between the curve and the v-axis
      c.strokeStyle = C["ink-soft"]; c.lineWidth = 1; c.setLineDash([4, 4]);
      line(c, v.X(0), v.Y(vb), v.X(ub), v.Y(vb)); line(c, v.X(ub), v.Y(0), v.X(ub), v.Y(vb)); c.setLineDash([]);
      c.strokeStyle = C["ink-faint"]; c.globalAlpha = 0.6; path(c, v, sample(x => [p.u(x), p.v(x)], p.a, p.hi)); c.globalAlpha = 1;
      c.strokeStyle = C.ink; c.lineWidth = 2.4; path(c, v, curve);
      dot(c, v.X(ua), v.Y(va), 4.5, C.ink); dot(c, v.X(ub), v.Y(vb), 5.5, C.accent);
      $("parts-b-out").textContent = b.toFixed(2);
      const A = p.udv(b), B = p.vdu(b);
      rich($("parts-note"), `\\(${p.tex}\\): \\(${fmt(A)} = ${fmt(ub * vb)} - ${fmt(B)}\\)`);
    });
    bIn.addEventListener("input", redraw);
    $("parts-pre").addEventListener("click", e => {
      const btn = e.target.closest("button[data-p]"); if (!btn) return;
      cur = pre[btn.dataset.p];
      $("parts-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === btn));
      redraw();
    });
    $("parts-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();

  // ======== Figure 2: two antiderivatives of cos^3 sin^5 ========
  (() => {
    const canvas = $("demo-two-canvas"), tIn = $("two-t");
    const F1 = t => -(Math.cos(t) ** 4) / 4 + Math.cos(t) ** 6 / 3 - Math.cos(t) ** 8 / 8;
    const F2 = t => Math.sin(t) ** 6 / 6 - Math.sin(t) ** 8 / 8;
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), t = +tIn.value, TAU = 2 * Math.PI;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [54, 10, w - 68, h - 34], [0, TAU, -0.05, 0.05], "θ", [Math.PI / 2, 0.025]);
      c.strokeStyle = C["ink-faint"]; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      c.lineWidth = 2.2; c.strokeStyle = C.rise; path(c, v, sample(s => [s, F2(s)], 0, TAU, 500));
      c.strokeStyle = C.fall; path(c, v, sample(s => [s, F1(s)], 0, TAU, 500));
      c.strokeStyle = C.accent; c.lineWidth = 2; line(c, v.X(t), v.Y(F2(t)), v.X(t), v.Y(F1(t)));
      dot(c, v.X(t), v.Y(F2(t)), 5, C.rise); dot(c, v.X(t), v.Y(F1(t)), 5, C.fall);
      $("two-t-out").textContent = t.toFixed(2);
      rich($("two-note"), `at \\(\\theta = ${t.toFixed(2)}\\): \\(${F2(t).toFixed(5)}\\) and \\(${F1(t).toFixed(5)}\\); the gap is \\(${(F2(t) - F1(t)).toFixed(5)} = \\tfrac{1}{24}\\) for every \\(\\theta\\)`);
    });
    tIn.addEventListener("input", redraw);
  })();
})();
