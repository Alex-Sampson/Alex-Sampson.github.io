// Lecture 8 (MATH 283): parametrized surfaces, flux, and Stokes' theorem
(() => {
  const S = window.Space;
  const { V, range, flow } = S;
  const n2 = v => v.toFixed(2).replace("-", "−");
  const TAU = 2 * Math.PI, O = [0, 0, 0];
  const ring = (r, z, n = 100) => range(n, 0, TAU).map(t => [r * Math.cos(t), r * Math.sin(t), z]);

  // A stream of particles through the point p, crossing it at phase 1/2; colour changes on crossing
  const stream = (g, F, p, T, offset, to = p => p) => {
    for (let k = 0; k < 4; k++) {
      const phase = (g.clock * 0.28 + offset + k / 4) % 1, s = (phase - 0.5) * T;
      const fade = Math.min(1, Math.min(phase, 1 - phase) * 6);
      g.particle(to(flow(F, p, s)), { color: s < 0 ? "ink-soft" : "rise", alpha: fade, r: 3.8 });
      g.curve([to(flow(F, p, s - 0.09 * T)), to(flow(F, p, s - 0.045 * T)), to(flow(F, p, s))], { color: s < 0 ? "ink-soft" : "rise", alpha: 0.5 * fade, width: 2.2, lift: 0.04 });
    }
  };

  // ---- Flux, the idea: how much crosses a flat patch per second ----
  S.stage("demo-flux", { inputs: ["fx-a", "fx-v"], note: "fx-note", extent: 2.7, el: 20, az: 62, play: {} }, (g, [deg, v]) => {
    const a = deg * Math.PI / 180, n = [0, Math.cos(a), Math.sin(a)];   // the flow is along +y
    const u = [1, 0, 0], w = [0, -Math.sin(a), Math.cos(a)];
    const at = (s, t) => V.add(V.scale(s, u), V.scale(t, w));
    const corners = [at(-1, -1), at(1, -1), at(1, 1), at(-1, 1)];
    g.floor(-1.7, 2.6, { alpha: 0.18 });
    // what crossed during the last second: a slanted prism of length |F| downstream of the patch
    const back = corners.map(p => V.add(p, [0, v, 0]));
    g.poly(back, { color: "rise", alpha: 0.18, edge: "rise", width: 1 });
    for (let i = 0; i < 4; i++) {
      g.poly([corners[i], corners[(i + 1) % 4], back[(i + 1) % 4], back[i]], { color: "rise", alpha: 0.12 });
      g.line(corners[i], back[i], { color: "rise", width: 1.2 });
    }
    g.poly(corners, { color: "accent", alpha: 0.4, edge: "accent", width: 2 });
    for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) {
      for (let k = 0; k < 4; k++) {
        const y = ((g.clock * v + k * 1.2 + (i + 1) * 0.4 + (j + 1) * 0.13) % 4.8) - 2.4;
        const x = i * 0.62, z = j * 0.62;
        // does its path meet the patch, and is it already past it?
        const hits = Math.abs(z) <= Math.abs(Math.cos(a)) + 1e-9 && Math.abs(n[1]) > 1e-6;
        const through = hits && y > -z * n[2] / n[1];
        g.particle([x, y, z], { color: through ? "rise" : "ink-soft", r: 3.4, alpha: Math.min(1, (2.4 - Math.abs(y)) * 2) });
      }
    }
    g.arrow([-1.9, -2.4, 0.2], [-1.9, -2.4 + v, 0.2], { color: "ink", width: 3, label: "F" });
    g.arrow([0, 0, 0], V.scale(1.5, n), { color: "accent", width: 3.4, lift: 0.3, label: "n" });
    const flux = v * Math.cos(a) * 4;
    g.note(`area 4, |F| = ${n2(v)}, angle ${fmtDeg(deg)} between F and n · flux = |F| cos θ · area = ${n2(flux)} = signed volume of the shaded prism, per second` + (Math.abs(flux) < 0.05 ? " · the flow slides along the patch: nothing crosses" : ""));
  });
  function fmtDeg(d) { return `${Math.round(d)}°`; }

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
  S.stage("demo-cone", { play: {}, inputs: ["cn-z"], note: "cn-note", extent: 3.6, center: [0, 0, 1.7], el: 16 }, (g, [h]) => {
    g.floor(0, 3, { alpha: 0.22 });
    g.axes({ length: 4, zLength: 4.6, negative: false });
    g.surface((z, t) => [z * Math.cos(t), z * Math.sin(t), z], [1, 3], [0, TAU], { color: "accent", alpha: 0.34, nu: 12, nv: 48, mesh: [4, 12] });
    g.curve(ring(1, 1), { color: "ink", width: 2 }); g.curve(ring(3, 3), { color: "ink", width: 2 });
    g.curve(ring(h, h), { color: "ink", width: 3, lift: 0.05 });
    for (let k = 0; k < 6; k++) {
      const t = TAU * k / 6 + 0.35, c = Math.cos(t), s = Math.sin(t), p = [h * c, h * s, h];
      const n = [c / Math.SQRT2, s / Math.SQRT2, -1 / Math.SQRT2];
      const F = [-p[0], -p[1], h ** 3];
      stream(g, q => V.unit([-q[0], -q[1], q[2] ** 3]), p, 2.2, k * 0.17);
      g.dot(p, { color: "ink", r: 3.5 });
      g.arrow(p, V.add(p, V.scale(0.9, n)), { color: "ink", width: 2.4, lift: 0.2 });
      g.arrow(p, V.add(p, V.scale(1.1, V.unit(F))), { color: "rise", width: 2.4, lift: 0.2 });
    }
    g.note(`on the ring z = ${n2(h)}: F · n = −(z + z³)/√2 = ${n2(-(h + h ** 3) / Math.SQRT2)} < 0, so F crosses against the chosen normal (arrows show direction only)`);
  });

  // ---- Figure 3: the helicoid r(s, t) = <s cos t, s sin t, t> ----
  S.stage("demo-helic", { play: { sweep: "hl-t", seconds: 9, hold: 2.5 }, inputs: ["hl-t"], note: "hl-note", extent: 2.7, center: [0, 0, 1.7], el: 18, az: 30 }, (g, [T]) => {
    const K = 0.55, W = 1.7;                 // height drawn at 0.55 scale, radius stretched
    const p = (s, t) => [W * s * Math.cos(t), W * s * Math.sin(t), K * t];
    g.floor(0, 2, { alpha: 0.22 });
    g.axes({ length: 2.6, zLength: 4.6, ticks: false });
    if (T > 0.02) g.surface(p, [0, 1], [0, T], { color: q => S.heat(q[2] / (K * TAU)), alpha: 0.82, nu: 10, nv: Math.ceil(48 * T / TAU) + 2, mesh: [2, Math.max(1, Math.round(12 * T / TAU))] });
    g.curve(range(120, 0, TAU).map(t => p(1, t)), { color: "ink-faint", width: 1.4, dash: [4, 3] });
    if (T > 0.02) g.curve(range(90, 0, T).map(t => p(1, t)), { color: "ink", width: 2.6, lift: 0.04 });
    g.line(p(0, T), p(1, T), { color: "ink", width: 3.2, lift: 0.05 });
    const field = ([x, y, z]) => [x, y, z - 2 * y];
    for (const [s0, t0] of [[0.45, 0.8], [0.8, 1.9], [0.55, 3.1], [0.85, 4.3], [0.5, 5.4]]) {
      if (t0 > T) continue;
      stream(g, q => V.unit(field(q)), [s0 * Math.cos(t0), s0 * Math.sin(t0), t0], 1.6, t0 * 0.3, ([x, y, z]) => [W * x, W * y, K * z]);
    }
    const s = 0.65, q = p(s, T), n = V.unit([Math.sin(T), -Math.cos(T), s]);
    g.arrow(q, V.add(q, V.scale(1, n)), { color: "accent", width: 3, lift: 0.2, label: "n" });
    g.dot(q, { color: "accent", r: 5 });
    g.label(p(1, T), `t = ${n2(T)}`, { dy: -8 });
    g.note(`r_s × r_t = ⟨sin t, −cos t, s⟩ points upward · here F · (r_s × r_t) = st − 2s² sin t = ${n2(s * T - 2 * s * s * Math.sin(T))} at s = ${s}`);
  });

  // ---- Figure 4: Stokes' theorem on the paraboloid z = 9 − x² − y² ----
  S.stage("demo-para", { play: { sweep: "pb-t", seconds: 10, hold: 0 }, inputs: ["pb-t"], note: "pb-note", extent: 4.6, center: [0, 0, 1.4], el: 26 }, (g, [t]) => {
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

  // ---- Curl: a paddle wheel held in the flow ----
  const fields = {
    spin: { F: ([x, y]) => [-y, x, 0], curl: () => [0, 0, 2], name: "F = ⟨−y, x, 0⟩" },
    shear: { F: ([, y]) => [y, 0, 0], curl: () => [0, 0, -1], name: "F = ⟨y, 0, 0⟩" },
    vortex: { F: ([x, y]) => { const d = Math.max(0.35, x * x + y * y); return [-y / d, x / d, 0]; }, curl: ([x, y]) => [0, 0, x * x + y * y < 0.35 ? 2 / 0.35 : 0], name: "F = ⟨−y, x, 0⟩/(x² + y²)" },
    radial: { F: ([x, y]) => [x, y, 0], curl: () => [0, 0, 0], name: "F = ⟨x, y, 0⟩" },
    six: { F: ([x, y, z]) => [2 * z - y, x + z, 3 * x - 2 * y], curl: () => [-3, -1, 2], name: "F = ⟨2z − y, x + z, 3x − 2y⟩" }
  };
  let field = fields.shear;
  S.stage("demo-curl", { inputs: ["cu-x", "cu-y", "cu-t", "cu-a"], note: "cu-note", extent: 2.7, el: 48, az: 62, play: {},
    pill: b => { if (b.dataset.field) field = fields[b.dataset.field]; } }, (g, [px, py, tilt, turn]) => {
    const { F, curl } = field, P = [px, py, 0], rad = Math.PI / 180;
    const n = [Math.sin(tilt * rad) * Math.cos(turn * rad), Math.sin(tilt * rad) * Math.sin(turn * rad), Math.cos(tilt * rad)];
    g.floor(0, 2.4, { alpha: 0.16 });
    g.axes({ length: 2.6, ticks: false });
    const speed = field === fields.six ? 0.3 : 1;
    const v = q => V.scale(speed, F(q));
    for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) {
      const p = [i * 0.9, j * 0.9, 0], f = v(p), len = V.len(f);
      if (len < 0.05) continue;
      g.arrow(p, V.add(p, V.scale(Math.min(0.55, 0.3 * len) / len, f)), { color: "ink-faint", width: 1.6, head: 7, lift: 0 });
      const phase = (g.clock * 0.3 + (i * 7 + j * 3 + 25) * 0.137) % 1;
      const fade = Math.min(1, Math.min(phase, 1 - phase) * 6);
      g.particle(flow(v, p, (phase - 0.5) * 1.4), { color: "ink-soft", alpha: fade, r: 3.6 });
    }
    // the wheel: axis n, turning at half the component of curl F along n
    const c = curl(P), along = V.dot(c, n), angle = along * g.clock / 2;
    const e1 = V.unit(V.cross(Math.abs(n[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0], n)), e2 = V.cross(n, e1);
    const at = (r, a, h = 0) => V.add(P, V.add(V.scale(h, n), V.add(V.scale(r * Math.cos(a), e1), V.scale(r * Math.sin(a), e2))));
    g.curve(range(60, 0, TAU).map(a => at(0.55, a)), { color: "ink", width: 2, lift: 0.08 });
    for (let k = 0; k < 6; k++) {
      const a = angle + TAU * k / 6;
      g.line(P, at(0.55, a), { color: k === 0 ? "accent" : "ink", width: k === 0 ? 3.4 : 1.6, lift: 0.09 });
      g.poly([at(0.42, a, -0.16), at(0.68, a, -0.16), at(0.68, a, 0.16), at(0.42, a, 0.16)], { color: k === 0 ? "accent" : "flat", alpha: 0.85, edge: "ink", lift: 0.09 });
    }
    g.arrow(P, V.add(P, V.scale(0.95, n)), { color: "ink", width: 2.6, lift: 0.3, label: "n" });
    const size = V.len(c);
    if (size > 0.01) g.arrow(P, V.add(P, V.scale(Math.min(1.7, 0.5 * size) / size, c)), { color: "rise", width: 3.6, lift: 0.35, label: "curl F" });
    g.note(`${field.name} · curl F at the wheel = ⟨${c.map(n2).join(", ")}⟩ · (curl F) · n = ${n2(along)}: ` +
      (Math.abs(along) < 0.02 ? "the wheel does not turn" : `it turns ${along > 0 ? "counterclockwise" : "clockwise"} seen from the tip of n`));
  });
})();
