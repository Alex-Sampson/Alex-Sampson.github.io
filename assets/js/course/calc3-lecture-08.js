// Lecture 8 (MATH 283): parametrized surfaces, flux, and Stokes' theorem
(() => {
  const S = window.Space;
  const { V, range } = S;
  const n2 = v => v.toFixed(2).replace("-", "−");
  const TAU = 2 * Math.PI, O = [0, 0, 0];
  const ring = (r, z, n = 100) => range(n, 0, TAU).map(t => [r * Math.cos(t), r * Math.sin(t), z]);

  // ---- Figure 1: the torus, its two families of circles, tangent vectors and normal ----
  const extent = ([, , a, b]) => (a + b) * 1.05;
  S.stage("demo-torus", { inputs: ["to-th", "to-ph", "to-a", "to-b"], note: "to-note", extent, el: 34 }, (g, [th, ph, a, b]) => {
    const r = (t, p) => [(a + b * Math.cos(t)) * Math.cos(p), (a + b * Math.cos(t)) * Math.sin(p), b * Math.sin(t)];
    g.floor(-b - 0.6, a + b, { alpha: 0.2 });
    g.axes({ length: (a + b) * 1.3, zLength: b + 1.6, ticks: false });
    g.surface(r, [0, TAU], [0, TAU], { color: "rise", alpha: 0.72, nu: 28, nv: 60, mesh: [8, 20] });
    g.curve(range(100, 0, TAU).map(p => r(th, p)), { color: "accent", width: 3, lift: 0.04 });
    g.curve(range(60, 0, TAU).map(t => r(t, ph)), { color: "ink", width: 3, lift: 0.04 });
    const p = r(th, ph);
    const rt = [-b * Math.sin(th) * Math.cos(ph), -b * Math.sin(th) * Math.sin(ph), b * Math.cos(th)];
    const rp = [-(a + b * Math.cos(th)) * Math.sin(ph), (a + b * Math.cos(th)) * Math.cos(ph), 0];
    const u = V.unit(rt), v = V.unit(rp), n = V.unit(V.cross(rp, rt));
    const q = (s, t) => V.add(p, V.add(V.scale(s, u), V.scale(t, v)));
    g.poly([q(-0.7, -0.7), q(0.7, -0.7), q(0.7, 0.7), q(-0.7, 0.7)], { color: "flat", alpha: 0.5, edge: "ink", lift: 0.1 });
    g.arrow(p, V.add(p, V.scale(1.1, u)), { color: "ink", width: 3, lift: 0.3, label: "r_θ" });
    g.arrow(p, V.add(p, V.scale(1.1, v)), { color: "accent", width: 3, lift: 0.3, label: "r_φ" });
    g.arrow(p, V.add(p, V.scale(1.4, n)), { color: "rise", width: 3.4, lift: 0.35, label: "n" });
    g.dot(p, { color: "accent", r: 5.5 });
    g.note(`‖r_θ‖ = b = ${n2(b)} · ‖r_φ‖ = a + b cos θ = ${n2(a + b * Math.cos(th))} · they are perpendicular, so dS = b(a + b cos θ) dθ dφ`);
  });

  // ---- Figure 2: the cone, its downward normal, and the field F = <−x, −y, z³> ----
  S.stage("demo-cone", { inputs: ["cn-z"], note: "cn-note", extent: 3.6, center: [0, 0, 1.7], el: 16 }, (g, [h]) => {
    g.floor(0, 3, { alpha: 0.22 });
    g.axes({ length: 4, zLength: 4.6, negative: false });
    g.surface((z, t) => [z * Math.cos(t), z * Math.sin(t), z], [1, 3], [0, TAU], { color: "accent", alpha: 0.34, nu: 12, nv: 48, mesh: [4, 12] });
    g.curve(ring(1, 1), { color: "ink", width: 2 }); g.curve(ring(3, 3), { color: "ink", width: 2 });
    g.curve(ring(h, h), { color: "ink", width: 3, lift: 0.05 });
    for (let k = 0; k < 6; k++) {
      const t = TAU * k / 6 + 0.35, c = Math.cos(t), s = Math.sin(t), p = [h * c, h * s, h];
      const n = [c / Math.SQRT2, s / Math.SQRT2, -1 / Math.SQRT2];
      const F = [-p[0], -p[1], h ** 3];
      g.dot(p, { color: "ink", r: 3.5 });
      g.arrow(p, V.add(p, V.scale(0.9, n)), { color: "ink", width: 2.4, lift: 0.2 });
      g.arrow(p, V.add(p, V.scale(1.1, V.unit(F))), { color: "rise", width: 2.4, lift: 0.2 });
    }
    g.note(`on the ring z = ${n2(h)}: F · n = −(z + z³)/√2 = ${n2(-(h + h ** 3) / Math.SQRT2)} < 0, so F crosses against the chosen normal (arrows show direction only)`);
  });

  // ---- Figure 3: the helicoid r(s, t) = <s cos t, s sin t, t> ----
  S.stage("demo-helic", { inputs: ["hl-t"], note: "hl-note", extent: 2.7, center: [0, 0, 1.7], el: 18, az: 30 }, (g, [T]) => {
    const K = 0.55, W = 1.7;                 // height drawn at 0.55 scale, radius stretched
    const p = (s, t) => [W * s * Math.cos(t), W * s * Math.sin(t), K * t];
    g.floor(0, 2, { alpha: 0.22 });
    g.axes({ length: 2.6, zLength: 4.6, ticks: false });
    if (T > 0.02) g.surface(p, [0, 1], [0, T], { color: q => S.heat(q[2] / (K * TAU)), alpha: 0.82, nu: 10, nv: Math.ceil(48 * T / TAU) + 2, mesh: [2, Math.max(1, Math.round(12 * T / TAU))] });
    g.curve(range(120, 0, TAU).map(t => p(1, t)), { color: "ink-faint", width: 1.4, dash: [4, 3] });
    if (T > 0.02) g.curve(range(90, 0, T).map(t => p(1, t)), { color: "ink", width: 2.6, lift: 0.04 });
    g.line(p(0, T), p(1, T), { color: "ink", width: 3.2, lift: 0.05 });
    const s = 0.65, q = p(s, T), n = V.unit([Math.sin(T), -Math.cos(T), s]);
    g.arrow(q, V.add(q, V.scale(1, n)), { color: "accent", width: 3, lift: 0.2, label: "n" });
    g.dot(q, { color: "accent", r: 5 });
    g.label(p(1, T), `t = ${n2(T)}`, { dy: -8 });
    g.note(`r_s × r_t = ⟨sin t, −cos t, s⟩ points upward · here F · (r_s × r_t) = st − 2s² sin t = ${n2(s * T - 2 * s * s * Math.sin(T))} at s = ${s}`);
  });

  // ---- Figure 4: Stokes' theorem on the paraboloid z = 9 − x² − y² ----
  S.stage("demo-para", { inputs: ["pb-t"], note: "pb-note", extent: 4.6, center: [0, 0, 1.4], el: 26 }, (g, [t]) => {
    const K = 0.45;                          // height drawn at 0.45 scale
    g.floor(0, 4, { alpha: 0.2 });
    g.axes({ length: 4.6, zLength: 5.6, zUnit: 1 / K, ticks: false });
    g.surface((r, a) => [r * Math.cos(a), r * Math.sin(a), K * (9 - r * r)], [0.001, 3], [0, TAU], { color: "accent", alpha: 0.28, nu: 14, nv: 48, mesh: [4, 12] });
    // the curl <−3, −1, 2> is the same everywhere
    for (const [r, a] of [[0, 0], [1.7, 0.6], [1.7, 2.7], [1.7, 4.8]]) {
      const p = [r * Math.cos(a), r * Math.sin(a), K * (9 - r * r)];
      g.arrow(p, V.add(p, V.scale(0.38, [-3, -1, 2])), { color: "flat", width: 2.2, lift: 0.25, label: r === 0 ? "curl F" : "" });
    }
    g.curve(ring(3, 0), { color: "ink", width: 2.8, lift: 0.04 });
    for (let k = 0; k < 4; k++) {
      const a = TAU * k / 4 + 0.5;
      g.arrow([3 * Math.cos(a), 3 * Math.sin(a), 0], [3 * Math.cos(a + 0.16), 3 * Math.sin(a + 0.16), 0], { color: "ink", width: 2, head: 13, lift: 0.1 });
    }
    const c = Math.cos(t), s = Math.sin(t), p = [3 * c, 3 * s, 0];
    const F = [-3 * s, 3 * c, 9 * c - 6 * s], d = [-3 * s, 3 * c, 0];
    g.arrow(p, V.add(p, V.scale(0.5, d)), { color: "accent", width: 3.4, lift: 0.2, label: "r′" });
    g.arrow(p, V.add(p, V.scale(0.32, F)), { color: "rise", width: 3.4, lift: 0.2, label: "F" });
    g.dot(p, { color: "accent", r: 6 });
    g.note(`F · r′ = ${n2(V.dot(F, d))} at every t: the vertical part of F does no work, so the line integral is 9 · 2π = 18π`);
  });
})();
