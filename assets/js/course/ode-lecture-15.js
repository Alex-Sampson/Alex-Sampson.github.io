// Lecture 15: a matrix moves the plane and its inverse moves it back; Gauss–Jordan on [A | I]
(() => {
  const { $, C, reduced, fit, axes, line, register, view, rich } = window.Lesson;

  // ======== Figure 1: apply A, then A^{-1} ========
  (() => {
    const canvas = $("demo-undo-canvas"), apply = $("undo-apply"), inv = $("undo-inv");
    // the figure: a small house, as a closed polyline
    const house = [[0, 0], [1, 0], [1, 1], [0.5, 1.6], [0, 1], [0, 0], [1, 1], [0, 1], [1, 0]].map(([x, y]) => [x / 2, y / 2]);
    let A = [2, 1, 5, 3], from = [1, 0, 0, 1], to = [1, 0, 0, 1], s = 1, label = "\\(I\\)";
    const det = M => M[0] * M[3] - M[1] * M[2];
    const mul = (M, N) => [M[0] * N[0] + M[1] * N[2], M[0] * N[1] + M[1] * N[3], M[2] * N[0] + M[3] * N[2], M[2] * N[1] + M[3] * N[3]];
    const inverse = M => { const d = det(M); return [M[3] / d, -M[1] / d, -M[2] / d, M[0] / d]; };
    const fmt = x => { const r = Math.round(x * 100) / 100; return Object.is(r, -0) ? "0" : `${r}`; };
    const cur = () => from.map((v, i) => v + (to[i] - v) * s);
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), half = 5;
      c.clearRect(0, 0, w, h);
      const side = Math.min(w - 40, h - 30), bx = (w - side) / 2;
      const v = axes(c, [bx, 6, bx + side, 6 + side], [-half, half, -half, half], "", [1, 1]);
      const M = cur(), P = ([x, y]) => [v.X(M[0] * x + M[1] * y), v.Y(M[2] * x + M[3] * y)];
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      // moved grid lines
      c.strokeStyle = C["ink-faint"]; c.globalAlpha = 0.45; c.lineWidth = 1;
      for (let k = -8; k <= 8; k++) {
        let a = P([k, -12]), b = P([k, 12]); line(c, a[0], a[1], b[0], b[1]);
        a = P([-12, k]); b = P([12, k]); line(c, a[0], a[1], b[0], b[1]);
      }
      c.globalAlpha = 1;
      // the house where it started, then moved
      const poly = (pts, map) => { c.beginPath(); pts.forEach((p, i) => { const [x, y] = map(p); i ? c.lineTo(x, y) : c.moveTo(x, y); }); c.stroke(); };
      c.strokeStyle = C.flat; c.lineWidth = 1.5; c.setLineDash([4, 4]); poly(house, ([x, y]) => [v.X(x), v.Y(y)]); c.setLineDash([]);
      c.strokeStyle = C.ink; c.lineWidth = 2.2; poly(house, P);
      // images of e1, e2
      c.strokeStyle = C.accent; c.fillStyle = C.accent; c.lineWidth = 2.5;
      [[1, 0], [0, 1]].forEach(e => {
        const [x, y] = P(e), x0 = v.X(0), y0 = v.Y(0), ang = Math.atan2(y - y0, x - x0);
        line(c, x0, y0, x, y);
        if (Math.hypot(x - x0, y - y0) > 6) { c.beginPath(); c.moveTo(x, y); c.lineTo(x - 9 * Math.cos(ang - 0.4), y - 9 * Math.sin(ang - 0.4)); c.lineTo(x - 9 * Math.cos(ang + 0.4), y - 9 * Math.sin(ang + 0.4)); c.fill(); }
      });
      c.restore();
      const d = det(A), sing = Math.abs(d) < 1e-9;
      const mat = M => `\\begin{pmatrix} ${fmt(M[0])} & ${fmt(M[1])} \\\\ ${fmt(M[2])} & ${fmt(M[3])} \\end{pmatrix}`;
      rich($("undo-note"), `\\(A = ${mat(A)}\\), \\(\\det A = ${fmt(d)}\\); showing ${label}. ` + (sing
        ? "\\(\\det A = 0\\): \\(A\\) flattens the plane onto a line, so no matrix can undo it"
        : `\\(A^{-1} = ${mat(inverse(A))}\\), and areas scale by \\(|\\det A| = ${fmt(Math.abs(d))}\\)`));
      inv.disabled = sing;
    });
    let anim = false;
    const go = (target, name) => { from = cur(); to = target; label = name; s = reduced ? 1 : 0; anim = !reduced; redraw(); };
    apply.addEventListener("click", () => go(A, "\\(A\\)"));
    inv.addEventListener("click", () => { if (Math.abs(det(A)) > 1e-9) go(mul(inverse(A), to), to === A || label === "\\(A\\)" ? "\\(A^{-1}A = I\\)" : "\\(A^{-1}\\) applied"); });
    $("undo-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-m]"); if (!b) return;
      A = b.dataset.m.split(",").map(Number);
      $("undo-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      from = to = [1, 0, 0, 1]; s = 1; label = "\\(I\\)"; anim = false; redraw();
    });
    register(canvas, dt => { if (anim) { s = Math.min(1, s + dt * 1.2); if (s >= 1) anim = false; redraw(); } });
    $("undo-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();

  // ======== Figure 2: [A | I] -> [I | A^{-1}] (shared stepper in rref.js) ========
  window.RREF.stepper({
    prefix: "inv", mode: "inverse", start: "ex4",
    systems: {
      ex4: [[2, 1, 1, 0], [5, 3, 0, 1]],
      ex5: [[1, 0, 2, 1, 0, 0], [2, -1, 3, 0, 1, 0], [4, 1, 8, 0, 0, 1]],
      ex6: [[1, 2, 1, 0], [2, 4, 0, 1]],
      q4: [[1, 1, 0, 1, 0, 0], [0, 1, 1, 0, 1, 0], [0, 0, 1, 0, 0, 1]],
    },
  });
})();
