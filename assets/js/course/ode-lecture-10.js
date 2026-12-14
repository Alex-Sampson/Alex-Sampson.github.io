// Lecture 10: phase portrait of x' = A x, with A's place in the trace-determinant plane
(() => {
  const { $, C, line, dot, rich, mtext } = window.Lesson;
  const ids = ["a", "b", "c", "d"], inputs = ids.map(k => $("ph-" + k));
  let M = inputs.map(i => +i.value);
  const field = (x, y) => [M[0] * x + M[1] * y, M[2] * x + M[3] * y];

  const classify = ([a, b, c, d]) => {
    const tau = a + d, det = a * d - b * c, disc = tau * tau - 4 * det, eps = 1e-9;
    let type, lam;
    if (disc >= -eps) { const r = Math.sqrt(Math.max(0, disc)) / 2; lam = r < eps ? `\\lambda = ${fmt(tau / 2)}\\ \\text{(repeated)}` : `\\lambda = ${fmt(tau / 2 + r)},\\ ${fmt(tau / 2 - r)}`; }
    else lam = `\\lambda = ${fmt(tau / 2)} \\pm ${fmt(Math.sqrt(-disc) / 2)}i`;
    if (Math.abs(det) < eps) type = "a zero eigenvalue: a whole line of equilibria (borderline)";
    else if (det < 0) type = "a saddle (unstable)";
    else if (Math.abs(disc) < eps) type = Math.abs(b) < eps && Math.abs(c) < eps ? `a star node (${tau < 0 ? "stable" : "unstable"})` : `an improper node (${tau < 0 ? "stable" : "unstable"})`;
    else if (disc > 0) type = tau < 0 ? "a stable node" : "an unstable node";
    else type = Math.abs(tau) < eps ? "a center (stable, not asymptotically)" : tau < 0 ? "a stable spiral" : "an unstable spiral";
    return { tau, det, disc, type, lam };
  };
  const fmt = q => { const s = (+q.toFixed(2)).toString(); return s === "-0" ? "0" : s; };
  const eigenLines = ([a, b, c, d]) => {
    const tau = a + d, det = a * d - b * c, disc = tau * tau / 4 - det;
    if (disc < -1e-9) return [];
    if (Math.abs(b) < 1e-9 && Math.abs(c) < 1e-9) return Math.abs(a - d) < 1e-9 ? [] : [[1, 0], [0, 1]];
    const out = [];
    for (const s of disc < 1e-9 ? [1] : [1, -1]) {
      const l = tau / 2 + s * Math.sqrt(Math.max(0, disc));
      out.push(Math.abs(b) > 1e-9 ? [b, l - a] : [l - d, c]);
    }
    return out;
  };

  const canvas = $("demo-phase-canvas");
  const P = window.Phase.portrait(canvas, {
    field, half: 3, labels: ["u", "v"],
    overlay(c, v) {
      // eigenvector lines
      c.strokeStyle = C.accent; c.lineWidth = 2; c.setLineDash([9, 6]); c.globalAlpha = 0.85;
      for (const [p, q] of eigenLines(M)) { const n = Math.hypot(p, q), k = 20 / n; line(c, v.X(-p * k), v.Y(-q * k), v.X(p * k), v.Y(q * k)); }
      c.setLineDash([]); c.globalAlpha = 1;
      dot(c, v.X(0), v.Y(0), 5, C.ink);
      // trace-determinant inset in the top right corner
      const w = Math.min(190, v.w * 0.36), h = w * 0.72, x0 = v.l + v.w - w - 8, y0 = v.t + 8;
      c.fillStyle = C.card; c.globalAlpha = 0.92; c.fillRect(x0, y0, w, h); c.globalAlpha = 1;
      c.strokeStyle = C.rule || C["ink-faint"]; c.lineWidth = 1; c.strokeRect(x0, y0, w, h);
      const T = 12, D = 40, X = t => x0 + w / 2 + t / T * (w / 2 - 6), Y = d => y0 + h * 0.72 - d / D * (h * 0.66);
      c.strokeStyle = C["ink-faint"]; line(c, x0 + 4, Y(0), x0 + w - 4, Y(0)); line(c, X(0), y0 + 4, X(0), y0 + h - 4);
      c.strokeStyle = C.accent; c.lineWidth = 1.5; c.beginPath();
      for (let i = 0; i <= 60; i++) { const t = -T + 2 * T * i / 60, d = t * t / 4; if (d <= D * 1.05) { const px = X(t), py = Y(d); i && c.lineTo ? c.lineTo(px, py) : c.moveTo(px, py); } else c.moveTo(X(t), Y(D * 1.05)); }
      c.stroke();
      c.font = "10px 'IBM Plex Sans', sans-serif"; c.fillStyle = C["ink-faint"]; c.textAlign = "left";
      mtext(c, "\\tau", x0 + w - 12, Y(0) - 4, C["ink-faint"], "left", 13); mtext(c, "\\Delta", X(0) + 4, y0 + 12, C["ink-faint"], "left", 13);
      c.fillText("spirals", X(-3.2), Y(30)); c.fillText("nodes", x0 + 6, Y(16)); c.fillText("saddles", x0 + 6, y0 + h - 8);
      const { tau, det } = classify(M);
      const px = Math.max(x0 + 4, Math.min(x0 + w - 4, X(tau))), py = Math.max(y0 + 4, Math.min(y0 + h - 4, Y(det)));
      dot(c, px, py, 5, C.ink);
    },
  });

  const update = () => {
    M = inputs.map(i => +i.value);
    ids.forEach((k, i) => ($("ph-" + k + "-out").textContent = M[i]));
    P.set(field);
    const k = classify(M);
    rich($("ph-note"), `\\(\\tau = ${fmt(k.tau)},\\ \\Delta = ${fmt(k.det)},\\ \\tau^2 - 4\\Delta = ${fmt(k.disc)}\\); \\(${k.lam}\\): the origin is ${k.type}`);
  };
  const sweep = () => {
    const v = P.view(); if (!v) return;
    P.clear();
    const n = 10;
    for (let i = 0; i < n; i++) { const a = 2 * Math.PI * (i + 0.5) / n; P.add(2.4 * Math.cos(a) * (v.x1 - v.x0) / (v.y1 - v.y0) / 1.4, 2.4 * Math.sin(a), i * 0.1); }
  };
  inputs.forEach(i => i.addEventListener("input", update));
  canvas.closest("figure").querySelectorAll("[data-m]").forEach(b => b.addEventListener("click", e => {
    e.target.closest("button").dataset.m.split(",").forEach((q, i) => (inputs[i].value = q)); update(); sweep();
  }));
  $("ph-sweep").addEventListener("click", sweep);
  $("ph-clear").addEventListener("click", () => P.clear());
  const flow = $("ph-flow");
  flow.setAttribute("aria-pressed", P.flowing);
  flow.addEventListener("click", () => { P.flow(!P.flowing); flow.setAttribute("aria-pressed", P.flowing); });
  update();
  requestAnimationFrame(() => requestAnimationFrame(sweep));
})();
