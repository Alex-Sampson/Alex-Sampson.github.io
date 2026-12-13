// Lecture 8 (MATH 283): parametrized surfaces, flux, and Stokes' theorem
(() => {
  const { tex } = window.Lesson;
  const S = window.Space;
  const { V, range, flow } = S;
  const n2 = v => v.toFixed(2).replace("-", "−");
  const TAU = 2 * Math.PI, O = [0, 0, 0];
  const ring = (r, z, n = 100) => range(n, 0, TAU).map(t => [r * Math.cos(t), r * Math.sin(t), z]);

  const rand = (lo, hi) => lo + Math.random() * (hi - lo);
  // Blue where the flow is slow, scarlet where it is fast
  const bySpeed = top => (p, v) => S.mix("rise", "accent", Math.min(1, V.len(v) / top));

  // ---- Flux, the idea: how much crosses a flat patch per second ----
  let tilt = 35, speed = 1.2;
  const crossed = ([x, y, z]) => {
    const a = tilt * Math.PI / 180, c = Math.cos(a);
    return Math.abs(x) <= 1 && Math.abs(c) > 1e-6 && Math.abs(z) <= Math.abs(c) && y > -z * Math.sin(a) / c;
  };
  const wind = S.particles({
    F: () => [0, speed, 0], n: 110, width: 1.1,
    seed: () => [rand(-1.5, 1.5), rand(-2.6, 2.2), rand(-1.4, 1.4)],
    inside: p => p[1] < 2.7,
    color: p => (crossed(p) ? "accent" : "rise")
  });
  S.stage("demo-flux", { inputs: ["fx-a", "fx-v"], note: "fx-note", extent: 2.6, el: 20, az: 24, play: { auto: true } }, (g, [deg, v]) => {
    tilt = deg; speed = v;
    const a = deg * Math.PI / 180, n = [0, Math.cos(a), Math.sin(a)];   // the flow is along +y
    const u = [1, 0, 0], w = [0, -Math.sin(a), Math.cos(a)];
    const at = (s, t) => V.add(V.scale(s, u), V.scale(t, w));
    const corners = [at(-1, -1), at(1, -1), at(1, 1), at(-1, 1)];
    g.floor(-1.7, 2.6, { alpha: 0.18 });
    // what crossed during the last second: a slanted prism of length |F| downstream of the patch
    const next = corners.map(p => V.add(p, [0, v, 0]));
    g.poly(next, { color: "accent", alpha: 0.14, edge: "accent", width: 1 });
    for (let i = 0; i < 4; i++) {
      g.poly([corners[i], corners[(i + 1) % 4], next[(i + 1) % 4], next[i]], { color: "accent", alpha: 0.09 });
      g.line(corners[i], next[i], { color: "accent", width: 1.2, dash: [4, 3] });
    }
    g.poly(corners, { color: "ink", alpha: 0.3, edge: "ink", width: 2.4 });
    wind.draw(g);
    g.arrow([1.6, -2.3, 1.2], [1.6, -2.3 + v, 1.2], { color: "rise", width: 3.4, label: "\\vec F" });
    g.arrow([0, 0, 0], V.scale(1.5, n), { color: "ink", width: 3.4, lift: 0.35, label: "\\vec n" });
    const flux = v * Math.cos(a) * 4;
    g.note(`area ${tex("4")}, ${tex(`\\|\\vec F\\| = ${n2(v)}`)}, angle ${tex(`${parseFloat(fmtDeg(deg))}^\\circ`)} between ${tex("\\vec F")} and ${tex("\\vec n")} · flux ${tex(`= \\|\\vec F\\|\\cos\\theta \\cdot \\text{area} = ${n2(flux)}`)} = signed volume of the shaded prism, per second` + (Math.abs(flux) < 0.05 ? " · the flow slides along the patch: nothing crosses" : ""));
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
    g.arrow(p, V.add(p, V.scale(1.1, u)), { color: "ink", width: 3, lift: 0.3, label: "\\vec r_\\theta" });
    g.arrow(p, V.add(p, V.scale(1.1, v)), { color: "accent", width: 3, lift: 0.3, label: "\\vec r_\\varphi" });
    g.arrow(p, V.add(p, V.scale(1.4, n)), { color: "rise", width: 3.4, lift: 0.35, label: "\\vec n" });
    g.dot(p, { color: "accent", r: 5.5 });
    g.note(`${tex(`\\|\\vec r_\\theta\\| = b = ${n2(b)}`)} · ${tex(`\\|\\vec r_\\varphi\\| = a + b\\cos\\theta = ${n2(a + b * Math.cos(th))}`)} · they are perpendicular, so ${tex("dS = b\\,(a + b\\cos\\theta)\\,d\\theta\\,d\\varphi")}`);
  });

  // ---- Figure 2: the cone, its downward normal, and the field F = <−x, −y, z³> ----
  const coneF = ([x, y, z]) => V.scale(1.2, V.unit([-x, -y, z * z * z]));
  const coneFlow = S.particles({
    F: coneF, n: 190, width: 1.3,
    seed: () => { const r = rand(0.3, 3.6), a = rand(0, TAU); return [r * Math.cos(a), r * Math.sin(a), rand(0.2, 3.4)]; },
    inside: p => p[2] < 4.2 && Math.hypot(p[0], p[1]) > 0.08,
    color: ([x, y, z]) => (Math.hypot(x, y) > z ? "rise" : "accent")
  });
  S.stage("demo-cone", { play: { auto: true }, inputs: ["cn-z"], note: "cn-note", extent: 3.6, center: [0, 0, 1.7], el: 16 }, (g, [h]) => {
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
    coneFlow.draw(g);
    g.note(`on the ring ${tex(`z = ${n2(h)}`)}: ${tex(`\\vec F \\cdot \\vec n = -\\tfrac{z + z^3}{\\sqrt2} = ${n2(-(h + h ** 3) / Math.SQRT2)} < 0`)}, so ${tex("\\vec F")} crosses against the chosen normal (arrows and streaks show direction only)`);
  });

  // ---- Figure 3: the helicoid r(s, t) = <s cos t, s sin t, t> ----
  const helicF = ([x, y, z]) => [x, y, z - 2 * y];
  const K0 = 0.55, W0 = 1.7;
  const helicFlow = S.particles({
    F: q => { const [x, y, z] = [q[0] / W0, q[1] / W0, q[2] / K0], f = helicF([x, y, z]); const s = 0.55 / (V.len(f) || 1); return [W0 * s * f[0], W0 * s * f[1], K0 * s * f[2] * 2]; },
    n: 90,
    seed: () => { const r = rand(0.2, 1), a = rand(0, TAU); return [W0 * r * Math.cos(a), W0 * r * Math.sin(a), K0 * (a + rand(-1.3, 0.9))]; },
    inside: p => Math.hypot(p[0], p[1]) < 2.6 && p[2] > -0.8 && p[2] < 4.6,
    color: () => "rise"
  });
  S.stage("demo-helic", { play: { sweep: "hl-t", seconds: 9, hold: 2.5, auto: true }, inputs: ["hl-t"], note: "hl-note", extent: 2.7, center: [0, 0, 1.7], el: 18, az: 30 }, (g, [T]) => {
    const K = 0.55, W = 1.7;                 // height drawn at 0.55 scale, radius stretched
    const p = (s, t) => [W * s * Math.cos(t), W * s * Math.sin(t), K * t];
    g.floor(0, 2, { alpha: 0.22 });
    g.axes({ length: 2.6, zLength: 4.6, ticks: false });
    if (T > 0.02) g.surface(p, [0, 1], [0, T], { color: q => S.heat(q[2] / (K * TAU)), alpha: 0.82, nu: 10, nv: Math.ceil(48 * T / TAU) + 2, mesh: [2, Math.max(1, Math.round(12 * T / TAU))] });
    g.curve(range(120, 0, TAU).map(t => p(1, t)), { color: "ink-faint", width: 1.4, dash: [4, 3] });
    if (T > 0.02) g.curve(range(90, 0, T).map(t => p(1, t)), { color: "ink", width: 2.6, lift: 0.04 });
    g.line(p(0, T), p(1, T), { color: "ink", width: 3.2, lift: 0.05 });
    helicFlow.draw(g);
    const s = 0.65, q = p(s, T), n = V.unit([Math.sin(T), -Math.cos(T), s]);
    g.arrow(q, V.add(q, V.scale(1, n)), { color: "accent", width: 3, lift: 0.2, label: "\\vec n" });
    g.dot(q, { color: "accent", r: 5 });
    g.label(p(1, T), `t = ${n2(T)}`, { dy: -8 });
    g.note(`${tex("\\vec r_s \\times \\vec r_t = \\langle \\sin t,\\,-\\cos t,\\,s\\rangle")} points upward · here ${tex(`\\vec F \\cdot (\\vec r_s \\times \\vec r_t) = st - 2s^2\\sin t = ${n2(s * T - 2 * s * s * Math.sin(T))}`)} at ${tex(`s = ${s}`)}`);
  });

  // ---- Figure 4: Stokes' theorem on the paraboloid z = 9 − x² − y² ----
  // the whole field, F = <2z - y, x + z, 3x - 2y>, around the paraboloid (slowed for display);
  // heights are drawn at PK scale, so vertical components are scaled the same way
  const PK = 0.45;
  const paraFlow = S.particles({
    F: ([x, y, Z]) => { const z = Z / PK; return V.scale(0.13, [2 * z - y, x + z, PK * (3 * x - 2 * y)]); }, n: 260,
    seed: () => [rand(-3.8, 3.8), rand(-3.8, 3.8), rand(-0.6, 4.4)],
    inside: ([x, y, z]) => Math.abs(x) < 4.2 && Math.abs(y) < 4.2 && z > -0.9 && z < 4.9,
    color: (p, v) => S.mix("rise", "accent", Math.min(1, V.len(v) / 2.4))
  });
  S.stage("demo-para", { play: { sweep: "pb-t", seconds: 10, hold: 0, auto: true }, inputs: ["pb-t"], note: "pb-note", extent: 4.6, center: [0, 0, 1.4], el: 26 }, (g, [t]) => {
    const K = PK;                            // height drawn at reduced scale
    g.floor(0, 4, { alpha: 0.2 });
    g.axes({ length: 4.6, zLength: 5.6, zUnit: 1 / K, ticks: false });
    g.surface((r, a) => [r * Math.cos(a), r * Math.sin(a), K * (9 - r * r)], [0.001, 3], [0, TAU], { color: "accent", alpha: 0.28, nu: 14, nv: 48, mesh: [4, 12] });
    paraFlow.draw(g);
    // the curl <−3, −1, 2> is the same everywhere
    for (const [r, a] of [[0, 0], [1.7, 0.6], [1.7, 2.7], [1.7, 4.8]]) {
      const p = [r * Math.cos(a), r * Math.sin(a), K * (9 - r * r)];
      g.arrow(p, V.add(p, V.scale(0.38, [-3, -1, 2 * K])), { color: "flat", width: 2.2, lift: 0.25, label: r === 0 ? "\\operatorname{curl}\\vec F" : "" });
    }
    g.curve(ring(3, 0), { color: "ink", width: 2.8, lift: 0.04 });
    for (let k = 0; k < 4; k++) {
      const a = TAU * k / 4 + 0.5;
      g.arrow([3 * Math.cos(a), 3 * Math.sin(a), 0], [3 * Math.cos(a + 0.16), 3 * Math.sin(a + 0.16), 0], { color: "ink", width: 2, head: 13, lift: 0.1 });
    }
    const c = Math.cos(t), s = Math.sin(t), p = [3 * c, 3 * s, 0];
    const F = [-3 * s, 3 * c, 9 * c - 6 * s], d = [-3 * s, 3 * c, 0];
    g.arrow(p, V.add(p, V.scale(0.5, d)), { color: "accent", width: 3.4, lift: 0.2, label: "\\vec r'" });
    g.arrow(p, V.add(p, V.scale(0.32, [F[0], F[1], K * F[2]])), { color: "rise", width: 3.4, lift: 0.2, label: "\\vec F" });
    g.dot(p, { color: "accent", r: 6 });
    g.note(`${tex(`\\vec F \\cdot \\vec r' = ${n2(V.dot(F, d))}`)} at every ${tex("t")}: the vertical part of ${tex("\\vec F")} does no work, so the line integral is ${tex("9 \\cdot 2\\pi = 18\\pi")}`);
  });

  // ---- Curl: a paddle wheel held in the flow ----
  const fields = {
    spin: { F: ([x, y]) => [-y, x, 0], curl: () => [0, 0, 2], k: 0.45, name: "\\vec F = \\langle -y,\\, x,\\, 0\\rangle" },
    shear: { F: ([, y]) => [y, 0, 0], curl: () => [0, 0, -1], k: 0.6, name: "\\vec F = \\langle y,\\, 0,\\, 0\\rangle" },
    vortex: { F: ([x, y]) => { const d = Math.max(0.35, x * x + y * y); return [-y / d, x / d, 0]; }, curl: ([x, y]) => [0, 0, x * x + y * y < 0.35 ? 2 / 0.35 : 0], k: 0.7, name: "\\vec F = \\dfrac{\\langle -y,\\, x,\\, 0\\rangle}{x^2 + y^2}" },
    radial: { F: ([x, y]) => [x, y, 0], curl: () => [0, 0, 0], k: 0.4, name: "\\vec F = \\langle x,\\, y,\\, 0\\rangle" },
    six: { F: ([x, y, z]) => [2 * z - y, x + z, 3 * x - 2 * y], curl: () => [-3, -1, 2], k: 0.16, name: "\\vec F = \\langle 2z - y,\\, x + z,\\, 3x - 2y\\rangle" }
  };
  let field = fields.shear, dropped = [];
  const velocity = q => V.scale(field.k, field.F(q));
  const within = p => Math.abs(p[0]) < 2.6 && Math.abs(p[1]) < 2.6 && Math.abs(p[2]) < 1.8;
  const curlFlow = S.particles({
    F: velocity, n: 320, inside: within, color: bySpeed(1.1),
    seed: () => [rand(-2.5, 2.5), rand(-2.5, 2.5), rand(-0.8, 0.8)]
  });
  S.stage("demo-curl", { inputs: ["cu-x", "cu-y", "cu-t", "cu-a"], note: "cu-note", extent: 2.5, el: 34, az: 24, play: { auto: true },
    pill: b => { if (b.dataset.field) { field = fields[b.dataset.field]; dropped = []; curlFlow.reset(); } },
    click: p => { if (within(p)) dropped.push(S.streamline(velocity, p, within)); },
    reset: () => (dropped = []) }, (g, [px, py, tilt, turn]) => {
    const { curl } = field, P = [px, py, 0], rad = Math.PI / 180;
    const n = [Math.sin(tilt * rad) * Math.cos(turn * rad), Math.sin(tilt * rad) * Math.sin(turn * rad), Math.cos(tilt * rad)];
    g.axes({ length: 2.8, ticks: false });
    // faint direction marks, coloured by speed
    for (let i = -7; i <= 7; i++) for (let j = -7; j <= 7; j++) {
      const p = [i * 0.34, j * 0.34, 0], f = velocity(p), len = V.len(f);
      if (len < 0.02) continue;
      const half = V.scale(0.09 / len, f);
      g.curve([V.sub(p, half), V.add(p, half)], { color: S.mix("rise", "accent", Math.min(1, len / 1.1)), alpha: 0.3, width: 1.5, lift: -0.03 });
    }
    curlFlow.draw(g);
    // the wheel: axis n, turning at half the component of curl F along n
    const c = curl(P), along = V.dot(c, n), angle = along * g.clock / 2;
    const e1 = V.unit(V.cross(Math.abs(n[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0], n)), e2 = V.cross(n, e1);
    const at = (r, a, h = 0) => V.add(P, V.add(V.scale(h, n), V.add(V.scale(r * Math.cos(a), e1), V.scale(r * Math.sin(a), e2))));
    // a solid wheel: axle and hub along n, six blades that stand in the flow
    const solid = (f, color, o = {}) => g.surface(f, [0, 1], [0, 1], { color, alpha: 0.96, nu: 4, nv: 4, mesh: [1, 1], meshAlpha: 0.55, ...o });
    g.line(at(0, 0, -0.75), at(0, 0, 0.75), { color: "ink", width: 4.5, lift: 0.01 });
    g.surface((a, h) => at(0.13, a, h), [0, TAU], [-0.36, 0.36], { color: "ink", alpha: 1, nu: 18, nv: 3, mesh: [0, 1] });
    g.surface((r, a) => at(r, a, 0.36), [0.001, 0.13], [0, TAU], { color: "flat", alpha: 1, nu: 1, nv: 18, mesh: [0, 0] });
    for (let k = 0; k < 6; k++) {
      const a = angle + TAU * k / 6, colour = k === 0 ? "accent" : "flat";
      solid((u, v) => at(0.13 + 0.55 * u, a, -0.3 + 0.6 * v), colour);
      g.curve([at(0.68, a, -0.3), at(0.68, a, 0.3)], { color: "ink", width: 2.4, lift: 0.02 });
    }
    g.curve(range(60, 0, TAU).map(a => at(0.68, a, 0)), { color: "ink", alpha: 0.45, width: 1.2 });
    g.label(at(0, 0, 0.85), "\\vec n", { align: "center", dx: -10, dy: 0 });
    const size = V.len(c);
    // curl F leaves from the end of the axle it points toward, so it never runs back through the wheel
    const core = field === fields.vortex && px * px + py * py < 0.35;
    if (size > 0.01 && !core) { const top = at(0, 0, along < -0.01 ? -0.75 : 0.75); g.arrow(top, V.add(top, V.scale(Math.min(1, 0.4 * size) / size, c)), { color: [58, 120, 90], width: 4.6, lift: 0.4, label: "\\operatorname{curl}\\vec F" }); }
    S.grow(dropped, g.clock);
    g.streams(dropped);
    g.note(`${tex(field.name)} · ` + (core
      ? `the wheel is at the core, where this field blows up and has no curl; the figure caps the speed there, so the turning shown is not the true field's`
      : `${tex(`\\operatorname{curl}\\vec F = \\langle ${c.map(n2).join(",\\,")}\\rangle`)} at the wheel · ${tex(`(\\operatorname{curl}\\vec F)\\cdot\\vec n = ${n2(along)}`)}: ` +
        (field === fields.vortex ? `the flow circles the origin, but a small wheel does not spin: the curl is zero everywhere except at the origin` : Math.abs(along) < 0.02 ? "the wheel does not turn" : `it turns ${along > 0 ? "counterclockwise" : "clockwise"} seen from the tip of ${tex("\\vec n")}`)) +
      " · click the plane to drop a streamline");
  });
})();
