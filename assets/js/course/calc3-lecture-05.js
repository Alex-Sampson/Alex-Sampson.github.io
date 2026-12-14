// Lecture 5 (MATH 283): the gradient and directional derivatives, and the temperature of a plate
(() => {
  const { $, tex, mtext } = window.Lesson;
  const S = window.Space;
  const { V, range } = S;
  const n2 = v => v.toFixed(2).replace("-", "−");

  // ---- Figure 1: the bowl z = x² + 2y² above its contour map, with the slice in direction u ----
  const K = 0.22, BASE = -2.4;               // heights are drawn at 0.22 scale
  const f = (x, y) => x * x + 2 * y * y;
  const lift = (x, y) => [x, y, K * f(x, y)];
  S.stage("demo-grad", {
    inputs: ["gr-x", "gr-y", "gr-th"], note: "gr-note", extent: 4.6, center: [0, 0, 0.5], el: 27, az: 40,
    pill: b => { if (b.dataset.th) $("gr-th").value = b.dataset.th; }
  }, (g, [px, py, th]) => {
    $("gr-th-out").textContent = `${th}°`;
    g.axes({ length: 3.3, zLength: 3.4, zMin: BASE, ticks: false });
    g.surface(lift, [-2.5, 2.5], [-2.5, 2.5], { color: p => S.heat(p[2] / 3.6), alpha: 0.5, nu: 28, nv: 28, mesh: [10, 10] });
    g.poly([[-2.5, -2.5, BASE], [2.5, -2.5, BASE], [2.5, 2.5, BASE], [-2.5, 2.5, BASE]], { color: "ink", alpha: 0.04, edge: "ink-faint" });
    const ellipse = k => range(90, 0, 2 * Math.PI).map(t => [Math.sqrt(k) * Math.cos(t), Math.sqrt(k / 2) * Math.sin(t)]);
    [0.5, 1.5, 3, 4.5, 6].forEach(k => g.curve(ellipse(k).map(([x, y]) => [x, y, BASE]), { color: S.heat(k / 7), width: 1.3 }));
    // level curve through P, on the floor
    const k0 = f(px, py);
    g.curve(ellipse(k0).map(p => (Math.max(Math.abs(p[0]), Math.abs(p[1])) <= 2.5 ? [p[0], p[1], BASE] : null)), { color: "ink", width: 2 });
    const u = [Math.cos(th * Math.PI / 180), Math.sin(th * Math.PI / 180)];
    const grad = [2 * px, 4 * py], D = V.dot([grad[0], grad[1], 0], [u[0], u[1], 0]), size = Math.hypot(...grad);
    // the vertical slice through P in direction u
    const along = range(80, -5, 5).map(t => [px + t * u[0], py + t * u[1]]).filter(([x, y]) => Math.abs(x) <= 2.5 && Math.abs(y) <= 2.5);
    if (along.length > 1) {
      const top = along.map(([x, y]) => lift(x, y)), a = along[0], b = along[along.length - 1];
      g.poly([[a[0], a[1], BASE], ...top, [b[0], b[1], BASE]], { color: "accent", alpha: 0.1 });
      g.curve(top, { color: "accent", width: 2.8, lift: 0.05 });
      g.curve(along.map(([x, y]) => [x, y, BASE]), { color: "accent", width: 1, dash: [3, 3] });
    }
    const P = lift(px, py), P0 = [px, py, BASE];
    g.line(P0, P, { color: "ink-soft", width: 1.2, dash: [3, 3] });
    // tangent line to the slice: its slope is D_u f
    const tan = V.unit([u[0], u[1], K * D]);
    g.line(V.sub(P, V.scale(1.1, tan)), V.add(P, V.scale(1.1, tan)), { color: "ink", width: 3.4, lift: 0.1 });
    if (size > 1e-9) {
      const shown = Math.min(1.6, 0.35 * size);
      g.arrow(P0, [px + shown * grad[0] / size, py + shown * grad[1] / size, BASE], { color: "rise", width: 3.4, label: "\\nabla f" });
    }
    g.arrow(P0, [px + u[0], py + u[1], BASE], { color: "accent", width: 3, label: "\\vec u" });
    g.dot(P0, { color: "flat", r: 4.5 });
    g.dot(P, { color: "accent", r: 6.5 });
    g.label(P, "P", { dy: -10 });
    g.note(`${tex(`\\nabla f(P) = \\langle ${n2(grad[0])},\\,${n2(grad[1])}\\rangle`)} · ${tex(`\\|\\nabla f\\| = ${n2(size)}`)} · ${tex(`D_{\\vec u} f = \\nabla f \\cdot \\vec u = ${n2(D)}`)} = slope of the black tangent line`);
  });

  // ---- Figure 2: temperature T = 2x² + y² − y + 3 over the unit disk, and around its rim ----
  const T = (x, y) => 2 * x * x + y * y - y + 3;
  const Tb = t => T(Math.cos(t), Math.sin(t));
  const z = v => (v - 2.6) * 0.55;
  const colour = v => S.heat((v - 2.75) / 2.5);
  const crit = [Math.PI / 2, 7 * Math.PI / 6, 3 * Math.PI / 2, 11 * Math.PI / 6];
  S.stage("demo-bdry", { inputs: ["bd-th"], note: "bd-note", extent: 2, center: [0, 0, 0.6], el: 28, az: 28, shiftY: 0.1 }, (g, [th]) => {
    g.axes({ length: 1.5, zLength: 1.9, ticks: false });
    const disk = height => (r, t) => [r * Math.cos(t), r * Math.sin(t), height(r * Math.cos(t), r * Math.sin(t))];
    g.surface(disk(() => 0), [0.001, 1], [0, 2 * Math.PI], { color: p => colour(T(p[0], p[1])), alpha: 0.9, nu: 10, nv: 56, mesh: [0, 0] });
    g.surface(disk((x, y) => z(T(x, y))), [0.001, 1], [0, 2 * Math.PI], { color: p => colour(p[2] / 0.55 + 2.6), alpha: 0.62, nu: 10, nv: 56, mesh: [5, 8] });
    const rim = range(120, 0, 2 * Math.PI);
    g.curve(rim.map(t => [Math.cos(t), Math.sin(t), z(Tb(t))]), { color: "ink", width: 2.8, lift: 0.05 });
    g.curve(rim.map(t => [Math.cos(t), Math.sin(t), 0]), { color: "ink-soft", width: 1.4 });
    crit.forEach(t => g.dot([Math.cos(t), Math.sin(t), z(Tb(t))], { color: "flat", r: 4.5 }));
    g.dot([0, 0.5, z(T(0, 0.5))], { color: "rise", r: 5.5 });
    g.label([0, 0.5, z(T(0, 0.5))], "\\text{coldest } 2.75", { color: "rise", dy: 18 });
    const x = Math.cos(th), y = Math.sin(th), p = [x, y, z(Tb(th))];
    g.line([x, y, 0], p, { color: "accent", width: 2, dash: [4, 3] });
    g.dot([x, y, 0], { color: "accent", r: 4 });
    g.dot(p, { color: "accent", r: 7 });
    g.label(p, `${Tb(th).toFixed(2)}^\\circ\\text{C}`, { color: "accent", dy: -12 });
    // the same temperatures unrolled: T against the angle θ
    g.overlay((c, w, h) => {
      const L = 34, R = w - 12, B = h - 16, top = h * 0.76;
      const X = t => L + (R - L) * t / (2 * Math.PI), Y = v => B - (B - top) * (v - 2.8) / 2.6;
      c.strokeStyle = g.rgba("ink-faint"); c.lineWidth = 1;
      c.beginPath(); c.moveTo(L, top - 4); c.lineTo(L, B); c.lineTo(R, B); c.stroke();
      c.font = "11px 'IBM Plex Mono', monospace"; c.fillStyle = g.rgba("ink-soft");
      c.textAlign = "right"; [3, 4, 5].forEach(v => c.fillText(String(v), L - 6, Y(v) + 4));
      ["0", "\\tfrac{\\pi}{2}", "\\pi", "\\tfrac{3\\pi}{2}", "2\\pi"].forEach((s, i) => mtext(c, s, Math.min(R - 8, X(i * Math.PI / 2)), h - 4, g.rgba("ink-faint"), "center", 12));
      c.lineWidth = 2.4;
      rim.slice(0, -1).forEach((t, i) => {
        c.beginPath(); c.moveTo(X(t), Y(Tb(t))); c.lineTo(X(rim[i + 1]), Y(Tb(rim[i + 1])));
        c.strokeStyle = g.rgba(colour(Tb(t))); c.stroke();
      });
      crit.forEach(t => { c.beginPath(); c.arc(X(t), Y(Tb(t)), 3.5, 0, 7); c.fillStyle = g.rgba("flat"); c.fill(); });
      c.beginPath(); c.arc(X(th), Y(Tb(th)), 6, 0, 7); c.fillStyle = g.rgba("accent"); c.fill();
    });
    g.note(`${tex(`(x, y) = (${n2(x)},\\,${n2(y)})`)} · ${tex(`T = ${Tb(th).toFixed(2)}^\\circ\\text{C}`)} · hottest ${tex("5.25^\\circ\\text{C}")} at ${tex("\\theta = 7\\pi/6")} and ${tex("11\\pi/6")}`);
  });
})();
