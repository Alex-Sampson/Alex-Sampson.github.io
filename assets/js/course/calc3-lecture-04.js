// Lecture 4 (MATH 283): a saddle and its level curves, and a surface with no limit at the origin
(() => {
  const { tex } = window.Lesson;
  const S = window.Space;
  const { V, fmt, range } = S;

  // ---- Figure 1: z = x² − y², the plane z = k, and the level curve on the surface and below it ----
  const R = 2.2, K = 0.5, FLOOR = -3.2;     // heights are drawn at half scale
  // points of x² − y² = k inside the square, one list per branch
  const level = k => {
    if (Math.abs(k) < 1e-9) return [range(2, -R, R).map(x => [x, x]), range(2, -R, R).map(x => [x, -x])];
    const a = Math.sqrt(Math.abs(k)), T = Math.asinh(Math.sqrt(Math.max(0, R * R - Math.abs(k))) / a);
    if (a >= R) return [];
    return [1, -1].map(sg => range(60, -T, T).map(t => {
      const big = sg * a * Math.cosh(t), small = a * Math.sinh(t);
      return k > 0 ? [big, small] : [small, big];
    }));
  };
  S.stage("demo-level", { inputs: ["lv-k"], note: "lv-note", extent: 4.1, center: [0, 0, -0.5], el: 24, az: 36 }, (g, [k]) => {
    g.axes({ length: 3, zLength: 3, zMin: FLOOR, zUnit: 2 });
    g.surface((x, y) => [x, y, K * (x * x - y * y)], [-R, R], [-R, R],
      { color: p => S.heat((p[2] / K + 4.8) / 9.6), alpha: 0.82, nu: 34, nv: 34, mesh: [8, 8] });
    // contour map on the floor
    g.poly([[-R, -R, FLOOR], [R, -R, FLOOR], [R, R, FLOOR], [-R, R, FLOOR]], { color: "ink", alpha: 0.04, edge: "ink-faint" });
    for (let j = -4; j <= 4; j++) level(j).forEach(br =>
      g.curve(br.map(([x, y]) => [x, y, FLOOR]), { color: S.heat((j + 4.8) / 9.6), width: 1.3 }));
    const z = K * k;
    if (Math.abs(z) <= 2.45) {
      g.poly([[-R, -R, z], [R, -R, z], [R, R, z], [-R, R, z]], { color: "ink", alpha: 0.1, edge: "ink-soft", width: 0.9 });
      level(k).forEach(br => {
        g.curve(br.map(([x, y]) => [x, y, z]), { color: "ink", width: 3.6, lift: 0.06 });
        g.curve(br.map(([x, y]) => [x, y, FLOOR]), { color: "ink", width: 3.2 });
      });
      g.label([R, -R, z], `z = ${k.toFixed(1)}`, { dx: -4, align: "right" });
    }
    const shape = Math.abs(k) < 1e-9 ? "two crossing lines \\(y = \\pm x\\)" : k > 0 ? "hyperbolas opening along the \\(x\\)-axis" : "hyperbolas opening along the \\(y\\)-axis";
    g.note(`${tex(`x^2 - y^2 = ${k.toFixed(1)}`)}: ${shape}`);
  });

  // ---- Figure 2: z = xy/(x² + y²) takes the value m/(1 + m²) all along the line y = mx ----
  const Rd = 2.4, H = 2.4, BASE = -2.6;      // heights are drawn 2.4 times taller
  S.stage("demo-path", { inputs: ["pa-m"], note: "pa-note", extent: 3.2, center: [0, 0, -0.5], el: 26, az: 38 }, (g, [m]) => {
    g.axes({ length: 3, zLength: 2.2, zMin: BASE, ticks: false });
    g.surface((r, t) => [r * Math.cos(t), r * Math.sin(t), H * Math.cos(t) * Math.sin(t)], [0.02, Rd], [0, 2 * Math.PI],
      { color: p => S.heat(p[2] / H + 0.5), alpha: 0.8, nu: 12, nv: 72, mesh: [4, 24] });
    const rim = z => range(90, 0, 2 * Math.PI).map(t => [Rd * Math.cos(t), Rd * Math.sin(t), z]);
    g.curve(rim(BASE), { color: "ink-faint", width: 1.2 });
    const mx = m === 1 ? "x" : m === -1 ? "−x" : `${fmt(m)}x`;
    const a = Math.atan(m), dir = [Math.cos(a), Math.sin(a)], f = m / (1 + m * m);
    const ends = z => [[-Rd * dir[0], -Rd * dir[1], z], [Rd * dir[0], Rd * dir[1], z]];
    g.line(...ends(BASE), { color: "accent", width: 3 });
    g.label(ends(BASE)[1], `y = ${mx}`, { color: "accent", dy: 16 });
    g.line(...ends(H * f), { color: "ink", width: 3.8, lift: 0.08 });
    // the heights that lines can approach: every value from −1/2 to 1/2
    g.line([0, 0, -H / 2], [0, 0, H / 2], { color: "rise", width: 5, lift: 0.1 });
    g.label([0, 0, H / 2], "\\tfrac12", { dx: -8, align: "right" });
    g.label([0, 0, -H / 2], "-\\tfrac12", { dx: -8, dy: 10, align: "right" });
    g.dot([0, 0, H * f], { color: "accent", r: 7 });
    for (const sg of [1, -1]) {
      const p = [sg * 1.5 * dir[0], sg * 1.5 * dir[1], H * f];
      g.arrow(p, [p[0] * 0.55, p[1] * 0.55, p[2]], { color: "accent", width: 3 });
      g.line(p, [p[0], p[1], BASE], { color: "ink-faint", width: 1, dash: [3, 3] });
    }
    g.note(`along ${tex(`y = ${mx}`)}: ${tex(`f = \\frac{${fmt(m)}}{1 + ${fmt(m * m)}} = ${f.toFixed(3)}`)} all the way in, so that is the limit along this line`);
  });
})();
