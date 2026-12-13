// Lecture 5 (MATH 283): gradients, directional derivatives, and the boundary of a plate
(() => {
  const { $, C, fit, view } = window.Lesson;
  const fmt = v => v.toFixed(2);

  // ---- Figure 1: f = x² + 2y², its level curves, the gradient at P, and a unit direction ----
  {
    const canvas = $("demo-grad-canvas"), ids = ["gr-x", "gr-y", "gr-th"];
    const R = 3;
    const draw = () => {
      const px = +$("gr-x").value, py = +$("gr-y").value, th = +$("gr-th").value;
      $("gr-x-out").textContent = px.toFixed(2);
      $("gr-y-out").textContent = py.toFixed(2);
      $("gr-th-out").textContent = `${th}°`;
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const s = Math.min(w, h) / (2 * R);
      const P = (x, y) => [w / 2 + s * x, h / 2 - s * y];
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.1;
      c.beginPath(); c.moveTo(0, h / 2); c.lineTo(w, h / 2); c.moveTo(w / 2, 0); c.lineTo(w / 2, h); c.stroke();
      // Level curves x² + 2y² = k, as ellipses
      [0.5, 1, 2, 3, 4.5, 6].forEach(k => {
        c.beginPath();
        for (let i = 0; i <= 200; i++) {
          const t = 2 * Math.PI * i / 200;
          const [X, Y] = P(Math.sqrt(k) * Math.cos(t), Math.sqrt(k / 2) * Math.sin(t));
          i ? c.lineTo(X, Y) : c.moveTo(X, Y);
        }
        c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.stroke();
      });
      const grad = [2 * px, 4 * py];
      const u = [Math.cos(th * Math.PI / 180), Math.sin(th * Math.PI / 180)];
      const [X0, Y0] = P(px, py);
      const arrow = (v, scale, color, width) => {
        const [X1, Y1] = P(px + scale * v[0], py + scale * v[1]);
        c.beginPath(); c.moveTo(X0, Y0); c.lineTo(X1, Y1);
        c.strokeStyle = color; c.lineWidth = width; c.stroke();
        const ang = Math.atan2(Y1 - Y0, X1 - X0), L = 8;
        c.beginPath(); c.moveTo(X1, Y1);
        c.lineTo(X1 - L * Math.cos(ang - 0.4), Y1 - L * Math.sin(ang - 0.4));
        c.lineTo(X1 - L * Math.cos(ang + 0.4), Y1 - L * Math.sin(ang + 0.4));
        c.closePath(); c.fillStyle = color; c.fill();
      };
      // The gradient is shortened so it fits on the plot (its length is given in the note); the unit vector has length 0.6
      const gl = Math.hypot(...grad);
      if (gl > 1e-9) arrow(grad, Math.min(0.35, 1.2 / gl), C.accent, 2.2);
      arrow(u, 0.6, C.ink, 2);
      c.beginPath(); c.arc(X0, Y0, 4.5, 0, 7); c.fillStyle = C.flat; c.fill();
      const D = grad[0] * u[0] + grad[1] * u[1];
      $("gr-note").textContent = `∇f(P) = ⟨${fmt(grad[0])}, ${fmt(grad[1])}⟩ · |∇f| = ${gl.toFixed(2)} · D_u f = ${D.toFixed(2)}`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
    document.querySelectorAll("#demo-grad [data-th]").forEach(b => b.addEventListener("click", () => {
      $("gr-th").value = b.dataset.th; invalidate();
    }));
  }

  // ---- Figure 2: temperature around the boundary circle, T(θ) = 2cos²θ + sin²θ − sinθ + 3 ----
  {
    const canvas = $("demo-bdry-canvas"), input = $("bd-th");
    const T = th => 2 * Math.cos(th) ** 2 + Math.sin(th) ** 2 - Math.sin(th) + 3;
    const draw = () => {
      const th = +input.value;
      $("bd-th-out").textContent = th.toFixed(2);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const L = 44, Rr = w - 16, Tp = 14, Bt = h - 30;
      const X = t => L + (Rr - L) * t / (2 * Math.PI);
      const Y = v => Bt - (Bt - Tp) * (v - 2) / 4;   // temperature from 2 to 6
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1;
      c.beginPath(); c.moveTo(L, Tp); c.lineTo(L, Bt); c.lineTo(Rr, Bt); c.stroke();
      c.font = "11px 'IBM Plex Sans', sans-serif"; c.fillStyle = C["ink-faint"];
      [2, 3, 4, 5, 6].forEach(v => c.fillText(String(v), 14, Y(v) + 4));
      ["0", "π/2", "π", "3π/2", "2π"].forEach((lab, i) => c.fillText(lab, X(i * Math.PI / 2) - 8, h - 10));
      c.beginPath();
      for (let i = 0; i <= 300; i++) { const t = 2 * Math.PI * i / 300; i ? c.lineTo(X(t), Y(T(t))) : c.moveTo(X(t), Y(T(t))); }
      c.strokeStyle = C.ink; c.lineWidth = 2; c.stroke();
      // Critical points on the boundary: π/2, 3π/2, 11π/6, 7π/6
      [Math.PI / 2, 3 * Math.PI / 2, 11 * Math.PI / 6, 7 * Math.PI / 6].forEach(t => {
        c.beginPath(); c.arc(X(t), Y(T(t)), 4, 0, 7); c.fillStyle = C.flat; c.fill();
      });
      c.beginPath(); c.arc(X(th), Y(T(th)), 6, 0, 7); c.fillStyle = C.accent; c.fill();
      const x = Math.cos(th), y = Math.sin(th);
      $("bd-note").textContent = `(x, y) = (${x.toFixed(2)}, ${y.toFixed(2)}) · T = ${T(th).toFixed(2)} °C`;
    };
    const invalidate = view(canvas, draw);
    input.addEventListener("input", invalidate);
    document.querySelectorAll("#demo-bdry [data-th]").forEach(b => b.addEventListener("click", () => {
      input.value = b.dataset.th; invalidate();
    }));
  }
})();
