// Lecture 6 (MATH 283): a Lagrange multiplier problem seen in space, and a double integral built from slices
(() => {
  const { $, tex } = window.Lesson;
  const S = window.Space;
  const { V, range } = S;
  const n2 = v => v.toFixed(2).replace("-", "−");

  // ---- Figure 1: maximize x + 2y on the unit circle = the highest point of an ellipse ----
  const K = 0.62, BASE = -2;                 // heights are drawn at 0.62 scale
  const up = (x, y) => [x, y, K * (x + 2 * y)];
  S.stage("demo-lagr", {
    inputs: ["lg-th"], note: "lg-note", extent: 2.65, center: [0, 0, -0.45], el: 24, az: 14,
    pill: b => { if (b.dataset.th) $("lg-th").value = b.dataset.th; }
  }, (g, [th]) => {
    g.axes({ length: 2.1, zLength: 1.9, zMin: BASE, ticks: false });
    const R = 1.45;
    g.surface(up, [-R, R], [-R, R], { color: p => S.heat(p[2] / (K * 4.6) + 0.5), alpha: 0.42, nu: 14, nv: 14, mesh: [6, 6] });
    // the constraint cylinder, from the floor up to the plane
    g.surface((t, s) => [Math.cos(t), Math.sin(t), BASE + s * (K * (Math.cos(t) + 2 * Math.sin(t)) - BASE)], [0, 2 * Math.PI], [0, 1],
      { color: "ink", alpha: 0.09, nu: 48, nv: 6, mesh: [0, 0] });
    const circle = range(120, 0, 2 * Math.PI);
    g.curve(circle.map(t => up(Math.cos(t), Math.sin(t))), { color: "ink", width: 2.8, lift: 0.06 });
    g.curve(circle.map(t => [Math.cos(t), Math.sin(t), BASE]), { color: "ink", width: 2.4 });
    // level lines x + 2y = c on the floor
    const s5 = Math.sqrt(5), d = [2 / s5, -1 / s5, 0];
    const line = c => { const b = [c / 5, 2 * c / 5, BASE]; return [V.sub(b, V.scale(1.5, d)), V.add(b, V.scale(1.5, d))]; };
    [-s5, -1, 0, 1, s5].forEach(c => g.line(...line(c), { color: S.heat(c / 4.6 + 0.5), width: 1.2 }));
    const x = Math.cos(th), y = Math.sin(th), val = x + 2 * y;
    g.line(...line(val), { color: "accent", width: 2.6, dash: [6, 4] });
    const P0 = [x, y, BASE], P = up(x, y);
    g.line(P0, P, { color: "accent", width: 1.8, dash: [4, 3] });
    g.arrow(P0, [x + 0.34, y + 0.68, BASE], { color: "rise", width: 3, label: "\\nabla f" });
    g.arrow(P0, [x * 1.55, y * 1.55, BASE], { color: "ink", width: 3, label: "\\nabla g" });
    g.dot(P0, { color: "flat", r: 4.5 });
    g.dot(P, { color: "accent", r: 7 });
    g.label(P, `x + 2y = ${n2(val)}`, { color: "accent", dy: -12 });
    const top = [1 / s5, 2 / s5];
    g.dot(up(...top), { color: "rise", r: 4 }); g.dot(up(-top[0], -top[1]), { color: "rise", r: 4 });
    const parallel = Math.abs(x * 2 - y) < 0.02;
    g.note(`at ${tex(`(${n2(x)},\\,${n2(y)})`)}: ${tex(`x + 2y = ${n2(val)}`)} · ${tex("\\nabla f")} and ${tex("\\nabla g")} ` + (parallel ? "are parallel: this is an extreme value" : "are not parallel, so you can still go higher or lower"));
  });

  // ---- Figure 2: the solid under z = x²y over D, swept out by vertical slices ----
  const X = 2.6, Z = 1.4;                             // x is drawn stretched, since 0 ≤ x ≤ 1
  const lo = x => 3 * x * x, hi = x => 4 - x * x;
  const at = (x, y, z) => [X * x, y, Z * z];
  const inner = x => x * x * (hi(x) ** 2 - lo(x) ** 2) / 2;
  const swept = x => 8 * x ** 3 / 3 - 4 * x ** 5 / 5 - 4 * x ** 7 / 7;
  S.stage("demo-slice", { play: { sweep: "sl-x", seconds: 7, hold: 1.6 }, inputs: ["sl-x"], note: "sl-note", extent: 2.8, center: [1.3, 2, 1.2], el: 27, az: 40 }, (g, [x0]) => {
    g.axes({ length: 4.6, zLength: 4.6, negative: false, ticks: false });
    [1, 2, 3, 4].forEach(v => g.label([0, v, 0], String(v), { small: true, color: "ink-faint", dx: -3, dy: 14 }));
    g.label(at(1, 0, 0), "1", { small: true, color: "ink-faint", dx: -4, dy: 14 });
    const us = range(60, 0, 1);
    // the region D on the floor
    g.surface((x, v) => at(x, lo(x) + v * (hi(x) - lo(x)), 0), [0, 1], [0, 1], { color: "ink", alpha: 0.1, nu: 20, nv: 4, mesh: [0, 0] });
    g.curve(us.map(x => at(x, lo(x), 0)), { color: "ink", width: 2 });
    g.curve(us.map(x => at(x, hi(x), 0)), { color: "ink", width: 2 });
    g.label(at(0.75, lo(0.75), 0), "y = 3x^2", { dx: 6, dy: 16 });
    g.label(at(0.3, hi(0.3), 0), "y = 4 - x^2", { dx: 8, dy: 4 });
    const top = (x, v) => { const y = lo(x) + v * (hi(x) - lo(x)); return at(x, y, x * x * y); };
    // swept part of the solid: top and two side walls
    if (x0 > 0.01) {
      g.surface(top, [0, x0], [0, 1], { color: p => S.heat(p[2] / (3 * Z)), alpha: 0.6, nu: Math.ceil(24 * x0) + 2, nv: 14, mesh: [4, 6] });
      for (const edge of [lo, hi]) g.surface((x, s) => at(x, edge(x), s * x * x * edge(x)), [0, x0], [0, 1], { color: "rise", alpha: 0.32, nu: 20, nv: 3, mesh: [0, 0] });
    }
    // the part still to come, as an outline
    g.curve(us.map(x => top(x, 0)), { color: "ink-faint", width: 1.2, dash: [4, 3] });
    g.curve(us.map(x => top(x, 1)), { color: "ink-faint", width: 1.2, dash: [4, 3] });
    g.curve(range(20, 0, 1).map(v => top(1, v)), { color: "ink-faint", width: 1.2, dash: [4, 3] });
    // the slice at x0: a trapezoid, since x²y is linear in y
    const a = lo(x0), b = hi(x0);
    const face = [at(x0, a, 0), at(x0, b, 0), at(x0, b, x0 * x0 * b), at(x0, a, x0 * x0 * a)];
    g.poly(face, { color: "accent", alpha: 0.85, lift: 0.02 });
    g.curve([...face, face[0]], { color: "ink", width: 2, lift: 0.08 });
    g.note(`slice area ${tex(`\\int x^2 y\\,dy = ${inner(x0).toFixed(3)}`)} · volume swept so far ${tex(`= ${swept(x0).toFixed(3)}`)} of ${tex("\\tfrac{136}{105} \\approx 1.295")}`);
  });
})();
