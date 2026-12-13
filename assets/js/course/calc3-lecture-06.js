// Lecture 6 (MATH 283): Lagrange multipliers on a circle, and a double-integral slice
(() => {
  const { $, C, fit, view } = window.Lesson;
  const R = 2.2;

  // Map plane coordinates to canvas pixels, centred, with equal scales
  function plane(c, w, h) {
    const s = Math.min(w, h) / (2 * R);
    const P = (x, y) => [w / 2 + s * x, h / 2 - s * y];
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.1;
    c.beginPath(); c.moveTo(0, h / 2); c.lineTo(w, h / 2); c.moveTo(w / 2, 0); c.lineTo(w / 2, h); c.stroke();
    return { P, s };
  }
  function trace(c, P, pts, style, width, dash = []) {
    c.beginPath();
    let started = false;
    pts.forEach(p => {
      if (!p) { started = false; return; }
      const [X, Y] = P(...p);
      if (started) c.lineTo(X, Y); else { c.moveTo(X, Y); started = true; }
    });
    c.strokeStyle = style; c.lineWidth = width; c.setLineDash(dash); c.stroke(); c.setLineDash([]);
  }

  // ---- Figure 1: maximize x + 2y on x² + y² = 1 ----
  {
    const canvas = $("demo-lagr-canvas"), input = $("lg-th");
    const draw = () => {
      const th = +input.value;
      $("lg-th-out").textContent = th.toFixed(2);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const { P } = plane(c, w, h);
      // The constraint circle
      trace(c, P, Array.from({ length: 201 }, (_, i) => { const t = 2 * Math.PI * i / 200; return [Math.cos(t), Math.sin(t)]; }), C.ink, 2);
      // The level line x + 2y = value at the chosen point, drawn across the plot
      const x = Math.cos(th), y = Math.sin(th), val = x + 2 * y;
      const n = [1 / Math.sqrt(5), 2 / Math.sqrt(5)], d = [2 / Math.sqrt(5), -1 / Math.sqrt(5)];
      const base = n.map(v => v * val);
      trace(c, P, Array.from({ length: 41 }, (_, i) => { const s = -R + 2 * R * i / 40; return [base[0] + s * d[0], base[1] + s * d[1]]; }), C.accent, 1.8, [6, 4]);
      const [X, Y] = P(x, y);
      c.beginPath(); c.arc(X, Y, 6, 0, 7); c.fillStyle = C.flat; c.fill();
      $("lg-note").textContent = `at (${x.toFixed(2)}, ${y.toFixed(2)}): x + 2y = ${val.toFixed(2)} · the largest value is √5 ≈ 2.24`;
    };
    const invalidate = view(canvas, draw);
    input.addEventListener("input", invalidate);
    document.querySelectorAll("#demo-lagr [data-th]").forEach(b => b.addEventListener("click", () => {
      input.value = b.dataset.th; invalidate();
    }));
  }

  // ---- Figure 2: the region between y = 3x² and y = 4 − x², with a vertical slice at x ----
  {
    const canvas = $("demo-slice-canvas"), input = $("sl-x");
    const draw = () => {
      const x0 = +input.value;
      $("sl-x-out").textContent = x0.toFixed(2);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const R2 = 2.2;
      const s = Math.min(w, h) / (2 * R2);
      const P = (x, y) => [w / 2 + s * x - 0.6 * s, h / 2 - s * y + 0.4 * s];
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.1;
      const [ax0, ay] = P(-1.2, 0), [ax1] = P(1.6, 0);
      c.beginPath(); c.moveTo(ax0, ay); c.lineTo(ax1, ay); c.stroke();
      const [ox, oy0] = P(0, -0.6), [, oy1] = P(0, 4.4);
      c.beginPath(); c.moveTo(ox, oy0); c.lineTo(ox, oy1); c.stroke();
      // Shade the region between the two curves on [0, 1]
      c.beginPath();
      for (let i = 0; i <= 100; i++) { const x = i / 100; const [X, Y] = P(x, 3 * x * x); i ? c.lineTo(X, Y) : c.moveTo(X, Y); }
      for (let i = 100; i >= 0; i--) { const x = i / 100; const [X, Y] = P(x, 4 - x * x); c.lineTo(X, Y); }
      c.closePath(); c.fillStyle = "rgba(127, 29, 45, 0.12)"; c.fill();
      // Boundary curves
      trace(c, P, Array.from({ length: 101 }, (_, i) => { const x = i / 100; return [x, 3 * x * x]; }), C.ink, 1.6);
      trace(c, P, Array.from({ length: 101 }, (_, i) => { const x = i / 100; return [x, 4 - x * x]; }), C.ink, 1.6);
      // The vertical slice at x0, from 3 x0² up to 4 − x0²
      trace(c, P, [[x0, 3 * x0 * x0], [x0, 4 - x0 * x0]], C.accent, 3);
      const inner = x0 * x0 * ((4 - x0 * x0) ** 2 - 9 * x0 ** 4) / 2;
      $("sl-note").textContent = `∫ x²y dy from 3x² to 4 − x² = ${inner.toFixed(3)} · total over D = 136/105 ≈ 1.295`;
    };
    const invalidate = view(canvas, draw);
    input.addEventListener("input", invalidate);
  }
})();
