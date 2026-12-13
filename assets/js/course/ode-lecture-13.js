// Lecture 13: the row-reduction stepper and the determinant as signed area
(() => {
  const { $, C, reduced, fit, axes, line, dot, register, view, rich } = window.Lesson;
  // ======== Figure 1: Gauss–Jordan, one operation at a time (shared stepper in rref.js) ========
  window.RREF.stepper({
    prefix: "rref", mode: "solve", start: "ex1",
    systems: {
      ex1: [[1, 1, 2, 1], [2, 1, 1, 2], [-1, 2, 3, -5]],
      many: [[1, 1, 1, 2], [1, 2, 3, 5], [2, 3, 4, 7]],
      none: [[1, 1, 1, 2], [1, 2, 3, 5], [2, 3, 4, 6]],
      cramer: [[2, 1, -2], [3, -2, 5]],
    },
  });

  // ======== Figure 2: determinant as signed area, with draggable columns ========
  (() => {
    const canvas = $("demo-det-canvas");
    let A = [2, 1, 0.5, 1.5], drag = -1, v;   // A = [a11, a21, a12, a22]: column 1 then column 2
    const snap = q => Math.round(q * 4) / 4;
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const H = 3.2, W = H * (w - 54) / (h - 34);
      v = axes(c, [40, 10, w - 54, h - 34], [-W / 2 + 0.4, W / 2 + 0.4, -H / 2 + 0.6, H / 2 + 0.6], "", [1, 1]);
      c.strokeStyle = C["ink-faint"]; line(c, v.X(0), v.t, v.X(0), v.t + v.h); line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      const [a, b, p, q] = A, det = a * q - p * b, col = Math.abs(det) < 1e-9 ? C.flat : det > 0 ? C.rise : C.fall;
      const poly = (pts, fill, stroke) => { c.beginPath(); pts.forEach(([x, y], i) => (i ? c.lineTo(v.X(x), v.Y(y)) : c.moveTo(v.X(x), v.Y(y)))); c.closePath(); if (fill) { c.fill(); } if (stroke) c.stroke(); };
      c.setLineDash([4, 4]); c.strokeStyle = C.flat; c.lineWidth = 1.2; poly([[0, 0], [1, 0], [1, 1], [0, 1]], false, true); c.setLineDash([]);
      c.fillStyle = col; c.globalAlpha = 0.2; poly([[0, 0], [a, b], [a + p, b + q], [p, q]], true); c.globalAlpha = 1;
      c.strokeStyle = col; c.lineWidth = 1.5; poly([[0, 0], [a, b], [a + p, b + q], [p, q]], false, true);
      const arrow = (x, y, label) => {
        c.strokeStyle = C.ink; c.lineWidth = 2.4; line(c, v.X(0), v.Y(0), v.X(x), v.Y(y));
        const ang = Math.atan2(v.Y(y) - v.Y(0), v.X(x) - v.X(0));
        c.fillStyle = C.ink; c.beginPath(); c.moveTo(v.X(x), v.Y(y));
        c.lineTo(v.X(x) - 11 * Math.cos(ang - 0.4), v.Y(y) - 11 * Math.sin(ang - 0.4)); c.lineTo(v.X(x) - 11 * Math.cos(ang + 0.4), v.Y(y) - 11 * Math.sin(ang + 0.4)); c.fill();
        dot(c, v.X(x), v.Y(y), 6, C.accent);
        c.font = "italic 13px 'Iowan Old Style', Georgia, serif"; c.fillStyle = C.ink; c.textAlign = "left"; c.fillText(label, v.X(x) + 9, v.Y(y) - 8);
      };
      arrow(a, b, "a₁"); arrow(p, q, "a₂");
      const f = z => (+z.toFixed(2)).toString();
      rich($("det-note"), `\\(A = \\begin{pmatrix} ${f(a)} & ${f(p)} \\\\ ${f(b)} & ${f(q)} \\end{pmatrix}\\), \\(\\det A = ${f(det)}\\)` +
        (Math.abs(det) < 1e-9 ? ": the columns line up and \\(A\\) is not invertible" : det < 0 ? `: area \\(${f(-det)}\\), orientation reversed` : `: area \\(${f(det)}\\)`));
    });
    const at = e => { const r = canvas.getBoundingClientRect(); return [v.x0 + (e.clientX - r.left - v.l) / v.w * (v.x1 - v.x0), v.y0 + (v.t + v.h - (e.clientY - r.top)) / v.h * (v.y1 - v.y0)]; };
    canvas.addEventListener("pointerdown", e => {
      if (!v) return;
      const [x, y] = at(e), d1 = Math.hypot(x - A[0], y - A[1]), d2 = Math.hypot(x - A[2], y - A[3]);
      drag = Math.min(d1, d2) < 0.45 ? (d1 <= d2 ? 0 : 2) : -1;
      if (drag >= 0) { canvas.setPointerCapture(e.pointerId); e.preventDefault(); }
    });
    canvas.addEventListener("pointermove", e => {
      if (drag < 0) { if (v) { const [x, y] = at(e); canvas.style.cursor = Math.min(Math.hypot(x - A[0], y - A[1]), Math.hypot(x - A[2], y - A[3])) < 0.45 ? "grab" : ""; } return; }
      const [x, y] = at(e); A[drag] = Math.max(v.x0, Math.min(v.x1, snap(x))); A[drag + 1] = Math.max(v.y0, Math.min(v.y1, snap(y))); redraw();
    });
    const end = () => (drag = -1);
    canvas.addEventListener("pointerup", end); canvas.addEventListener("pointercancel", end);
    canvas.style.touchAction = "none";
    $("det-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-m]"); if (!b) return;
      const [a11, a12, a21, a22] = b.dataset.m.split(",").map(Number);  // written row by row
      A = [a11, a21, a12, a22]; redraw();
    });
  })();
})();
