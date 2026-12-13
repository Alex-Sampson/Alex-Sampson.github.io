// Lecture 7 (MATH 283): triple-integral regions, and cylindrical and spherical coordinates
(() => {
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
    g.label(cylp(X * R, 1.4, -1.2), "shadow D, radius √2", { dy: 18, align: "center", color: "ink-soft" });
    const bot = cylp(X * r, t, r * r), top = cylp(X * r, t, 4 - r * r), foot = cylp(X * r, t, -1.2);
    g.line(foot, bot, { color: "ink-faint", width: 1, dash: [3, 3] });
    g.line(bot, top, { color: "ink", width: 4.5, lift: 0.3 });
    g.dot(foot, { color: "flat", r: 4 });
    g.dot(bot, { color: "rise", r: 6 }); g.dot(top, { color: "accent", r: 6 });
    g.label(top, `top ${n2(4 - r * r)}`, { color: "accent", dy: -10 });
    g.label(bot, `bottom ${n2(r * r)}`, { color: "rise", dy: 18 });
    g.note(`at (x, y) = (${n2(r * Math.cos(t))}, ${n2(r * Math.sin(t))}), z runs from x² + y² = ${n2(r * r)} to 4 − x² − y² = ${n2(4 - r * r)}`);
  });

  // ---- Figure 2: the tetrahedron x + y + z ≤ 1, sliced at x ----
  const L = 3;
  S.stage("demo-tet", { inputs: ["tt-x"], note: "tt-note", extent: 2.6, center: [0.7, 0.9, 1], el: 22, az: 34 }, (g, [x]) => {
    const p = (a, b, c) => [L * a, L * b, L * c];
    g.axes({ length: 4, ticks: false, negative: false });
    ["x", "y", "z"].forEach((_, k) => g.label([0, 1, 2].map(i => (i === k ? L : 0)), "1", { small: true, color: "ink-soft", dx: 7, dy: -3 }));
    g.poly([p(0, 0, 0), p(1, 0, 0), p(0, 1, 0)], { color: "ink", alpha: 0.12 });
    g.poly([p(0, 0, 0), p(1, 0, 0), p(0, 0, 1)], { color: "rise", alpha: 0.12 });
    g.poly([p(0, 0, 0), p(0, 1, 0), p(0, 0, 1)], { color: "rise", alpha: 0.18 });
    g.surface((a, s) => p(a, s * (1 - a), (1 - a) * (1 - s)), [0, 1], [0, 1], { color: "accent", alpha: 0.22, nu: 12, nv: 12, mesh: [4, 4] });
    g.curve([p(1, 0, 0), p(0, 1, 0), p(0, 0, 1), p(1, 0, 0)], { color: "ink", width: 1.8 });
    const face = [p(x, 0, 0), p(x, 1 - x, 0), p(x, 0, 1 - x)];
    g.poly(face, { color: "accent", alpha: 0.8, lift: 0.02 });
    g.curve([...face, face[0]], { color: "ink", width: 2.4, lift: 0.08 });
    const y = (1 - x) * 0.45;
    g.line(p(x, y, 0), p(x, y, 1 - x - y), { color: "rise", width: 4, lift: 0.3 });
    g.label(p(x, y, 1 - x - y), "z from 0 to 1 − x − y", { color: "rise", dy: -10 });
    g.label(p(x, 1 - x, 0), "y up to 1 − x", { dy: 18 });
    g.note(`slice at x = ${n2(x)}: a triangle with legs ${n2(1 - x)}, area ${n2((1 - x) ** 2 / 2)}`);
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
    g.angle(O, [1, 0, 0], cylp(1, Math.min(th, Math.PI - 0.03), 0), { label: "θ", r: 0.6, color: "ink" });
    element(g, (a, b, c) => cylp(r + 0.3 * a, th + 0.32 * b, z + 0.35 * c));
    g.dot(p, { color: "accent", r: 6 });
    g.note(`x = r cos θ = ${n2(p[0])} · y = r sin θ = ${n2(p[1])} · z = ${n2(z)} · the small box has sides dr, r dθ, dz, so dV = r dz dr dθ`);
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
    g.arrow(O, p, { color: "accent", width: 3, label: "ρ" });
    g.angle(O, [0, 0, 1], p, { label: "φ", r: 0.7, color: "accent" });
    g.angle(O, [1, 0, 0], cylp(1, Math.min(th, Math.PI - 0.03), 0), { label: "θ", r: 0.5, color: "ink" });
    element(g, (a, b, c) => sphp(rho + 0.28 * a, th + 0.34 * b, Math.min(Math.PI, ph + 0.28 * c)));
    g.dot(p, { color: "accent", r: 6 });
    g.note(`x = ${n2(p[0])} · y = ${n2(p[1])} · z = ${n2(p[2])} · the small box has sides dρ, ρ dφ, ρ sin φ dθ, so dV = ρ² sin φ dρ dθ dφ`);
  });

  // ---- Figure 5: the region of the spherical example, filled by sweeping θ ----
  const S2 = Math.SQRT2, K = 1.8;
  S.stage("demo-sphreg", { inputs: ["sr-t"], note: "sr-note", extent: 2.6, center: [0.6, 0.6, 1.2], el: 22, az: 36 }, (g, [t]) => {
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
    g.label(p(S2, t, cone / 3), "sphere ρ = √2", { color: "accent", dy: -10 });
    g.label(p(1, t, cone), "cone φ = π/4", { color: "rise", dy: 18 });
    g.note(`θ swept from 0 to ${n2(t)} of π/2 ≈ 1.57 · region: 0 ≤ ρ ≤ √2, 0 ≤ φ ≤ π/4, 0 ≤ θ ≤ π/2`);
  });
})();
