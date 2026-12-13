// Lecture 7 (MATH 283): triple-integral regions, and cylindrical and spherical coordinates
(() => {
  const { tex } = window.Lesson;
  const S = window.Space;
  const { V, fmt, range } = S;
  const n2 = v => v.toFixed(2).replace("-", "−");
  const TAU = 2 * Math.PI, O = [0, 0, 0];
  const cylp = (r, t, z) => [r * Math.cos(t), r * Math.sin(t), z];
  const sphp = (rho, t, ph) => [rho * Math.sin(ph) * Math.cos(t), rho * Math.sin(ph) * Math.sin(t), rho * Math.cos(ph)];

  // A curved "box" p(a, b, c), a, b, c in [0, 1]: the volume element
  function element(g, p) {
    const faces = [(s, t) => p(0, s, t), (s, t) => p(1, s, t), (s, t) => p(s, 0, t), (s, t) => p(s, 1, t), (s, t) => p(s, t, 0), (s, t) => p(s, t, 1)];
    faces.forEach(f => g.surface(f, [0, 1], [0, 1], { color: "accent", alpha: 0.6, nu: 5, nv: 5, mesh: [1, 1], meshAlpha: 0.9, lift: 0.01 }));
  }

  // ---- Figure 1: the solid between two paraboloids, and one vertical line through it ----
  const X = 1.6, R = Math.SQRT2;            // x and y are drawn stretched
  S.stage("demo-region", { inputs: ["rg-r", "rg-t"], note: "rg-note", extent: 3.5, center: [0, 0, 1.35], el: 17 }, (g, [r, t]) => {
    g.floor(-1.2, 3, { alpha: 0.2 });
    g.axes({ length: 3.1, zLength: 5, zMin: -1.2, ticks: false });
    g.surface((s, a) => cylp(X * s, a, s * s), [0.001, R], [0, TAU], { color: "rise", alpha: 0.46, nu: 12, nv: 48, mesh: [4, 12] });
    g.surface((s, a) => cylp(X * s, a, 4 - s * s), [0.001, R], [0, TAU], { color: "accent", alpha: 0.3, nu: 12, nv: 48, mesh: [4, 12] });
    const circle = z => range(90, 0, TAU).map(a => cylp(X * R, a, z));
    g.curve(circle(2), { color: "ink", width: 2.4, lift: 0.05 });
    g.surface((s, a) => cylp(X * s, a, -1.2), [0.001, R], [0, TAU], { color: "ink", alpha: 0.1, nu: 3, nv: 48, mesh: [0, 0] });
    g.curve(circle(-1.2), { color: "ink", width: 1.8 });
    g.label(cylp(X * R, 1.4, -1.2), "\\text{shadow } D,\\ \\text{radius } \\sqrt2", { dy: 18, align: "center", color: "ink-soft" });
    const bot = cylp(X * r, t, r * r), top = cylp(X * r, t, 4 - r * r), foot = cylp(X * r, t, -1.2);
    g.line(foot, bot, { color: "ink-faint", width: 1, dash: [3, 3] });
    g.line(bot, top, { color: "ink", width: 4.5, lift: 0.3 });
    g.dot(foot, { color: "flat", r: 4 });
    g.dot(bot, { color: "rise", r: 6 }); g.dot(top, { color: "accent", r: 6 });
    g.label(top, `\\text{top } ${n2(4 - r * r)}`, { color: "accent", dy: -10 });
    g.label(bot, `\\text{bottom } ${n2(r * r)}`, { color: "rise", dy: 18 });
    g.note(`at ${tex(`(x, y) = (${n2(r * Math.cos(t))},\\,${n2(r * Math.sin(t))})`)}, ${tex("z")} runs from ${tex(`x^2 + y^2 = ${n2(r * r)}`)} to ${tex(`4 - x^2 - y^2 = ${n2(4 - r * r)}`)}`);
  });

  // ---- Figure 2: one solid, six orders of integration ----
  const root = v => Math.sqrt(Math.max(0, v));
  const solids = {
    tet: {
      scale: [3, 3, 3], center: [0.8, 0.9, 1.1], extent: 2.5,
      outer: () => [0, 1],
      middle: (o, m, a) => [0, 1 - a],
      inner: (v, p) => [0, Math.max(0, 1 - p.x - p.y - p.z)],   // the unused variable is 0 in p
      limits: (i, m, o) => [`${o}: 0 → 1`, `${m}: 0 → 1 − ${o}`, `${i}: 0 → 1 − ${o} − ${m}`],
      split: {},
      ticks: { x: [1], y: [1], z: [1] }
    },
    par: {
      scale: [1.6, 1.4, 1.8], center: [0, 1.3, 0.8], extent: 2.7,
      outer: o => ({ x: [-1, 1], y: [0, 2], z: [0, 1] })[o],
      middle: (o, m, a) => ({
        xy: [0, 2], xz: [0, 1 - a * a], yx: [-1, 1], yz: [0, Math.min(1, 2 - a)], zx: [-root(1 - a), root(1 - a)], zy: [0, 2 - a]
      })[o + m],
      inner: (v, p) => v === "x" ? [-root(1 - p.z), root(1 - p.z)] : v === "y" ? [0, 2 - p.z] : [0, Math.max(0, Math.min(1 - p.x * p.x, 2 - p.y))],
      limits: (i, m, o) => ({
        zyx: ["x: −1 → 1", "y: 0 → 2", "z: 0 → min(1 − x², 2 − y)"],
        yzx: ["x: −1 → 1", "z: 0 → 1 − x²", "y: 0 → 2 − z"],
        zxy: ["y: 0 → 2", "x: −1 → 1", "z: 0 → min(1 − x², 2 − y)"],
        xzy: ["y: 0 → 2", "z: 0 → min(1, 2 − y)", "x: −√(1 − z) → √(1 − z)"],
        yxz: ["z: 0 → 1", "x: −√(1 − z) → √(1 − z)", "y: 0 → 2 − z"],
        xyz: ["z: 0 → 1", "y: 0 → 2 − z", "x: −√(1 − z) → √(1 − z)"]
      })[i + m + o],
      split: {
        zyx: "the min means two integrals, split along \\(y = 1 + x^2\\)",
        zxy: "the min means two integrals once \\(y > 1\\)",
        xzy: "the middle limit changes at \\(y = 1\\), so this order needs two integrals"
      },
      ticks: { x: [1], y: [1, 2], z: [1] }
    }
  };
  // a limit such as "z: 0 → min(1 − x², 2 − y)" as TeX
  const limit = s => tex(s.replace(/−/g, "-").replace(/→/g, "\\to").replace(/√\(1 - z\)/g, "\\sqrt{1 - z}").replace(/²/g, "^2").replace("min", "\\min").replace(":", ":\\,"));
  let solid = solids.tet, order = "zyx";          // inner, middle, outer
  S.stage("demo-order", {
    inputs: ["or-s", "or-m"], note: "or-note", el: 22, az: 34, extent: () => solid.extent, center: () => solid.center,
    play: { sweep: "or-s", seconds: 7, hold: 1.6 },
    pill: b => { if (b.dataset.solid) solid = solids[b.dataset.solid]; if (b.dataset.order) order = b.dataset.order; }
  }, (g, [s, mid]) => {
    const [i, m, o] = order, K = solid.scale;
    const P = p => [K[0] * p.x, K[1] * p.y, K[2] * p.z];
    const point = (a, b, c) => P({ x: 0, y: 0, z: 0, [o]: a, [m]: b, [i]: c });
    const inner = (a, b) => solid.inner(i, { x: 0, y: 0, z: 0, [o]: a, [m]: b });
    g.axes({ length: solid === solids.tet ? 4.2 : 3.6, zLength: solid === solids.tet ? 4.2 : 2.9, ticks: false, negative: false });
    Object.entries(solid.ticks).forEach(([axis, list]) => list.forEach(v => g.label(P({ x: 0, y: 0, z: 0, [axis]: v }), String(v), { small: true, color: "ink-soft", dx: 6, dy: -4 })));
    // the solid, faintly
    if (solid === solids.tet) {
      const c = (x, y, z) => P({ x, y, z });
      const faces = [[c(0, 0, 0), c(1, 0, 0), c(0, 1, 0)], [c(0, 0, 0), c(1, 0, 0), c(0, 0, 1)], [c(0, 0, 0), c(0, 1, 0), c(0, 0, 1)], [c(1, 0, 0), c(0, 1, 0), c(0, 0, 1)]];
      faces.forEach(f => g.poly(f, { color: "ink", alpha: 0.05 }));
      [[c(0, 0, 0), c(1, 0, 0)], [c(0, 0, 0), c(0, 1, 0)], [c(0, 0, 0), c(0, 0, 1)], [c(1, 0, 0), c(0, 1, 0)], [c(1, 0, 0), c(0, 0, 1)], [c(0, 1, 0), c(0, 0, 1)]]
        .forEach(e => g.line(...e, { color: "ink-soft", width: 1.2 }));
    } else {
      const top = x => 1 - x * x, ghost = { color: "ink", alpha: 0.07, nu: 20, nv: 6, mesh: [0, 0] };
      g.surface((x, t) => P({ x, y: t * (2 - top(x)), z: top(x) }), [-1, 1], [0, 1], ghost);
      g.surface((x, t) => P({ x, y: 2 - t * top(x), z: t * top(x) }), [-1, 1], [0, 1], ghost);
      const xs = range(40, -1, 1);
      for (const curve of [x => ({ x, y: 0, z: top(x) }), x => ({ x, y: 2 - top(x), z: top(x) }), x => ({ x, y: 0, z: 0 }), x => ({ x, y: 2, z: 0 })])
        g.curve(xs.map(x => P(curve(x))), { color: "ink-soft", width: 1.2 });
      g.line(P({ x: -1, y: 0, z: 0 }), P({ x: -1, y: 2, z: 0 }), { color: "ink-soft", width: 1.2 });
      g.line(P({ x: 1, y: 0, z: 0 }), P({ x: 1, y: 2, z: 0 }), { color: "ink-soft", width: 1.2 });
    }
    // the slice where the outer variable equals a
    const [o0, o1] = solid.outer(o);
    const slice = a => {
      const [b0, b1] = solid.middle(o, m, a), bs = range(30, b0, b1);
      return [...bs.map(b => point(a, b, inner(a, b)[0])), ...bs.reverse().map(b => point(a, b, inner(a, b)[1]))];
    };
    const now = o0 + s * (o1 - o0);
    for (let k = 1; k <= 14; k++) {
      const a = o0 + (o1 - o0) * k / 15;
      if (a >= now - (o1 - o0) / 40) break;
      const pts = slice(a);
      g.poly(pts, { color: "rise", alpha: 0.2 });
      g.curve([...pts, pts[0]], { color: "rise", width: 1, alpha: 0.7 });
    }
    const pts = slice(now);
    g.poly(pts, { color: "accent", alpha: 0.6, lift: 0.02 });
    g.curve([...pts, pts[0]], { color: "accent", width: 2.4, lift: 0.08 });
    const [b0, b1] = solid.middle(o, m, now), b = b0 + mid * (b1 - b0), [c0, c1] = inner(now, b);
    g.line(point(now, b, c0), point(now, b, c1), { color: "ink", width: 4.5, lift: 0.3 });
    g.dot(point(now, b, c0), { color: "ink", r: 4 }); g.dot(point(now, b, c1), { color: "ink", r: 4 });
    const [outer, middle, innermost] = solid.limits(i, m, o);
    g.note(`${tex(`d${i}\\,d${m}\\,d${o}`)} · outer ${limit(outer)} · middle ${limit(middle)} · inner ${limit(innermost)}` + (solid.split[order] ? ` · ${solid.split[order]}` : ""));
  });

  // ---- Figure 3: cylindrical coordinates, as three surfaces meeting at a point ----
  S.stage("demo-cyl", { inputs: ["cy-r", "cy-th", "cy-z"], note: "cy-note", extent: 2.8, center: [0, 0, 1], el: 24 }, (g, [r, th, z]) => {
    g.floor(0, 2, { alpha: 0.25 });
    g.axes({ length: 2.7, zLength: 3.5 });
    g.surface((a, h) => cylp(r, a, h), [0, TAU], [0, 3], { color: "rise", alpha: 0.16, nu: 48, nv: 6, mesh: [12, 2] });
    g.surface((s, h) => cylp(s, th, h), [0, 2.2], [0, 3], { color: "flat", alpha: 0.2, nu: 8, nv: 8, mesh: [2, 2] });
    g.curve(range(90, 0, TAU).map(a => cylp(r, a, z)), { color: "rise", width: 2 });
    const p = cylp(r, th, z), f = cylp(r, th, 0);
    g.line(O, f, { color: "ink", width: 2.4 }); g.line(f, p, { color: "ink", width: 1.6, dash: [4, 3] });
    g.line([0, 0, z], p, { color: "accent", width: 2.8, lift: 0.1 });
    g.label(cylp(r / 2, th, z), `r = ${n2(r)}`, { color: "accent", dy: -8 });
    g.label(V.lerp(f, p, 0.5), `z = ${n2(z)}`, { dy: 4 });
    g.angle(O, [1, 0, 0], cylp(1, Math.min(th, Math.PI - 0.03), 0), { label: "\\theta", r: 0.6, color: "ink" });
    element(g, (a, b, c) => cylp(r + 0.3 * a, th + 0.32 * b, z + 0.35 * c));
    g.dot(p, { color: "accent", r: 6 });
    g.note(`${tex(`x = r\\cos\\theta = ${n2(p[0])}`)} · ${tex(`y = r\\sin\\theta = ${n2(p[1])}`)} · ${tex(`z = ${n2(z)}`)} · the small box has sides ${tex("dr,\\ r\\,d\\theta,\\ dz")}, so ${tex("dV = r\\,dz\\,dr\\,d\\theta")}`);
  });

  // ---- Figure 4: spherical coordinates: a sphere, a cone and a half-plane ----
  S.stage("demo-sph", { inputs: ["sp-rho", "sp-th", "sp-ph"], note: "sp-note", extent: 2.5, el: 20 }, (g, [rho, th, ph]) => {
    g.floor(0, 2, { alpha: 0.18 });
    g.axes({ length: 2.5 });
    g.surface((a, f) => sphp(rho, a, f), [0, TAU], [0.001, Math.PI], { color: "rise", alpha: 0.14, nu: 40, nv: 20, mesh: [12, 6] });
    g.surface((a, s) => sphp(s, a, ph), [0, TAU], [0.001, 2.1], { color: "flat", alpha: 0.18, nu: 40, nv: 4, mesh: [8, 1] });
    g.curve(range(60, 0, Math.PI).map(f => sphp(rho, th, f)), { color: "rise", width: 2 });
    g.curve(range(90, 0, TAU).map(a => sphp(rho, a, ph)), { color: "ink-soft", width: 1.6 });
    const p = sphp(rho, th, ph), f = [p[0], p[1], 0];
    g.line(O, f, { color: "ink-faint", width: 1.6 }); g.line(f, p, { color: "ink-faint", width: 1.2, dash: [3, 3] });
    g.arrow(O, p, { color: "accent", width: 3, label: "\\rho" });
    g.angle(O, [0, 0, 1], p, { label: "\\varphi", r: 0.7, color: "accent" });
    g.angle(O, [1, 0, 0], cylp(1, Math.min(th, Math.PI - 0.03), 0), { label: "\\theta", r: 0.5, color: "ink" });
    element(g, (a, b, c) => sphp(rho + 0.28 * a, th + 0.34 * b, Math.min(Math.PI, ph + 0.28 * c)));
    g.dot(p, { color: "accent", r: 6 });
    g.note(`${tex(`x = ${n2(p[0])}`)} · ${tex(`y = ${n2(p[1])}`)} · ${tex(`z = ${n2(p[2])}`)} · the small box has sides ${tex("d\\rho,\\ \\rho\\,d\\varphi,\\ \\rho\\sin\\varphi\\,d\\theta")}, so ${tex("dV = \\rho^2\\sin\\varphi\\,d\\rho\\,d\\theta\\,d\\varphi")}`);
  });

  // ---- Figure 5: the region of the spherical example, filled by sweeping θ ----
  const S2 = Math.SQRT2, K = 1.8;
  S.stage("demo-sphreg", { play: { sweep: "sr-t", seconds: 6, hold: 1.6 }, inputs: ["sr-t"], note: "sr-note", extent: 2.6, center: [0.6, 0.6, 1.2], el: 22, az: 36 }, (g, [t]) => {
    const p = (rho, a, f) => sphp(K * rho, a, f);
    g.floor(0, 3, { alpha: 0.18 });
    g.axes({ length: 3.3, ticks: false, negative: false });
    const quarter = Math.PI / 2, cone = Math.PI / 4;
    if (t > 0.01) {
      const n = Math.ceil(24 * t / quarter) + 2;
      g.surface((a, f) => p(S2, a, f), [0, t], [0.001, cone], { color: "accent", alpha: 0.6, nu: n, nv: 12, mesh: [4, 4] });
      g.surface((a, s) => p(s, a, cone), [0, t], [0.001, S2], { color: "rise", alpha: 0.6, nu: n, nv: 6, mesh: [4, 2] });
      for (const a of [0, t]) g.surface((s, f) => p(s, a, f), [0.001, S2], [0.001, cone], { color: "flat", alpha: 0.45, nu: 6, nv: 8, mesh: [1, 1], meshAlpha: 0.5 });
    }
    // the whole region, in outline
    g.curve(range(40, 0, quarter).map(a => p(S2, a, cone)), { color: "ink", width: 1.6 });
    for (const a of [0, quarter]) {
      g.curve(range(30, 0, cone).map(f => p(S2, a, f)), { color: "ink", width: 1.6 });
      g.line(O, p(S2, a, cone), { color: "ink", width: 1.6 });
    }
    g.line(O, p(S2, 0, 0), { color: "ink", width: 1.6 });
    g.label(p(S2, t, cone / 3), "\\text{sphere } \\rho = \\sqrt2", { color: "accent", dy: -10 });
    g.label(p(1, t, cone), "\\text{cone } \\varphi = \\pi/4", { color: "rise", dy: 18 });
    g.note(`${tex("\\theta")} swept from ${tex("0")} to ${tex(n2(t))} of ${tex("\\pi/2 \\approx 1.57")} · region: ${tex("0 \\le \\rho \\le \\sqrt2,\\ 0 \\le \\varphi \\le \\pi/4,\\ 0 \\le \\theta \\le \\pi/2")}`);
  });
})();
