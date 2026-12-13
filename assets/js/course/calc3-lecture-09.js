// Lecture 9 (MATH 283): Stokes' theorem on a hemisphere, and two divergence-theorem solids
(() => {
  const { tex } = window.Lesson;
  const S = window.Space;
  const { V, fmt, range } = S;
  const n2 = v => v.toFixed(2).replace("-", "−");
  const TAU = 2 * Math.PI, O = [0, 0, 0];

  // ---- Figure 1: the lower hemisphere, its downward normal, and the clockwise boundary ----
  // the whole field, F = <2y - z, x + y^2 - z, 4y - 3x>, in the space around the hemisphere (slowed for display)
  const hemiFlow = S.particles({
    F: ([x, y, z]) => V.scale(0.17, [2 * y - z, x + y * y - z, 4 * y - 3 * x]), n: 240,
    seed: () => [Math.random() * 5.6 - 2.8, Math.random() * 5.6 - 2.8, Math.random() * 4 - 2.8],
    inside: ([x, y, z]) => Math.abs(x) < 3 && Math.abs(y) < 3 && z > -3 && z < 1.4,
    color: (p, v) => S.mix("rise", "accent", Math.min(1, V.len(v) / 2.6))
  });
  S.stage("demo-hemi", { play: { sweep: "hm-th", seconds: 10, hold: 0, auto: true }, inputs: ["hm-th"], note: "hm-note", extent: 3.1, center: [0, 0, -0.5], el: 27 }, (g, [th]) => {
    g.axes({ length: 3.3, zLength: 2.2, zMin: -3.2, ticks: false });
    const p = (a, f) => [2 * Math.sin(f) * Math.cos(a), 2 * Math.sin(f) * Math.sin(a), 2 * Math.cos(f)];
    g.surface(p, [0, TAU], [Math.PI / 2, Math.PI - 0.001], { color: "rise", alpha: 0.5, nu: 48, nv: 14, mesh: [12, 4] });
    for (const [a, f] of [[0.3, 2.2], [1.7, 2.2], [3.1, 2.2], [4.5, 2.2], [0, Math.PI]]) {
      const q = p(a, f);
      g.arrow(q, V.scale(1.45, q), { color: "ink", width: 2.2, lift: 0.1, label: f === Math.PI ? "\\vec n" : "" });
    }
    hemiFlow.draw(g);
    const r = a => [2 * Math.cos(a), -2 * Math.sin(a), 0];
    g.curve(range(140, 0, TAU).map(r), { color: "accent", width: 3.2, lift: 0.05 });
    for (let k = 0; k < 4; k++) g.arrow(r(TAU * k / 4 + 0.8), r(TAU * k / 4 + 1.05), { color: "accent", width: 2, head: 13, lift: 0.1 });
    const q = r(th), d = [-2 * Math.sin(th), -2 * Math.cos(th), 0];
    const F = [2 * q[1], q[0] + q[1] * q[1], 4 * q[1] - 3 * q[0]];
    g.arrow(q, V.add(q, V.scale(0.65, d)), { color: "accent", width: 3.4, lift: 0.2, label: "\\vec r'" });
    g.arrow(q, V.add(q, V.scale(1.8 / Math.max(5, V.len(F)), F)), { color: "ink-soft", width: 3, lift: 0.2, label: "\\vec F" });
    g.dot(q, { color: "flat", r: 6 });
    g.note(`${tex(`\\vec r(\\theta) = \\langle ${n2(q[0])},\\,${n2(q[1])},\\,0\\rangle`)}, clockwise seen from above · ${tex(`\\vec F \\cdot \\vec r' = ${n2(V.dot(F, d))}`)} · its integral over ${tex("0")} to ${tex("2\\pi")} is ${tex("4\\pi")}`);
  });

  // ---- Figure 2: the solid under z = 1 − x², between y = 0 and y + z = 2, taken apart ----
  S.stage("demo-solid", { inputs: ["so-e"], note: "so-note", extent: 2.5, center: [0, 1.4, 0.6], el: 24, az: 30 }, (g, [e]) => {
    const K = 1.4;                           // x and z are drawn stretched
    const P = (x, y, z, m = O) => [K * x + m[0], y + m[1], K * z + m[2]];
    g.floor(0, 3, { alpha: 0.18 });
    g.axes({ length: 3.6, zLength: 3, ticks: false, negative: false });
    const top = x => 1 - x * x;
    const faces = [
      { name: "curved top", tag: "\\text{curved top}", color: "accent", n: [0, 0, 1], at: [0, 0.6, 1], f: (x, s, m) => P(x, s * (2 - top(x)), top(x), m) },
      { name: "bottom z = 0", tag: "\\text{bottom } z = 0", color: "rise", n: [0, 0, -1], at: [0, 1.2, 0], f: (x, s, m) => P(x, 2 * s, 0, m) },
      { name: "wall y = 0", tag: "\\text{wall } y = 0", color: "flat", n: [0, -1, 0], at: [0, 0, 0.5], f: (x, s, m) => P(x, 0, s * top(x), m) },
      { name: "slanted y + z = 2", tag: "\\text{slanted } y + z = 2", color: "rise", n: [0, 1, 0], at: [0, 1.5, 0.5], f: (x, s, m) => P(x, 2 - s * top(x), s * top(x), m) }
    ];
    faces.forEach(face => {
      const m = V.scale(e * 1.1, face.n);
      g.surface((x, s) => face.f(x, s, m), [-1, 1], [0, 1], { color: face.color, alpha: 0.55, nu: 20, nv: 8, mesh: [4, 4] });
      const c = V.add(P(...face.at), m);
      const dir = face.name.startsWith("slanted") ? [0, Math.SQRT1_2, Math.SQRT1_2] : face.n;
      g.arrow(c, V.add(c, V.scale(0.75, dir)), { color: "ink", width: 2.4, lift: 0.3 });
      if (e > 0.35) g.label(V.add(c, V.scale(0.95, dir)), face.tag, { align: "center", color: "ink-soft" });
    });
    g.note(`four faces, four surface integrals — or one triple integral of ${tex("\\operatorname{div}\\vec F = 3y")} over the inside: ${tex("\\tfrac{184}{35}")}`);
  });

  // ---- Figure 3: the cylinder cut by the plane z = 2 − 3x, which dips below the xy-plane ----
  S.stage("demo-tilt", { inputs: ["tl-t"], note: "tl-note", extent: 3.3, center: [0, 0, 1.6], el: 14, az: 62 }, (g, [t]) => {
    const R = 1.8, K = 0.75;                 // radius stretched, height drawn at 0.75 scale
    const p = (a, z) => [R * Math.cos(a), R * Math.sin(a), K * z];
    const height = a => 2 - 3 * Math.cos(a);
    g.floor(0, 3, { alpha: 0.18 });
    g.axes({ length: 3, zLength: 4.8, ticks: false });
    g.surface((a, s) => p(a, s * height(a)), [0, TAU], [0, 1], { color: q => (q[2] >= 0 ? "accent" : "rise"), alpha: 0.42, nu: 64, nv: 6, mesh: [16, 0] });
    g.surface((r, a) => [R * r * Math.cos(a), R * r * Math.sin(a), K * (2 - 3 * r * Math.cos(a))], [0.001, 1], [0, TAU], { color: "flat", alpha: 0.35, nu: 8, nv: 40, mesh: [2, 8] });
    g.curve(range(100, 0, TAU).map(a => p(a, height(a))), { color: "ink", width: 2.6, lift: 0.05 });
    g.curve(range(100, 0, TAU).map(a => p(a, 0)), { color: "ink", width: 1.6 });
    const cut = Math.acos(2 / 3);
    g.line(p(cut, 0), p(-cut, 0), { color: "ink", width: 2.6, lift: 0.1 });
    g.label(p(cut, 0), "x = 2/3", { dy: 18 });
    g.line(p(t, 0), p(t, height(t)), { color: "ink", width: 4, lift: 0.3 });
    g.dot(p(t, height(t)), { color: height(t) >= 0 ? "accent" : "rise", r: 6 });
    g.note(`on the wall at angle ${tex(n2(t))}: ${tex(`x = ${n2(Math.cos(t))}`)} and the plane is at ${tex(`z = 2 - 3x = ${n2(height(t))}`)}` + (height(t) < 0 ? ", below the \\(xy\\)-plane" : ""));
  });

  // ---- Divergence: carry a small ball along with the flow and watch its volume ----
  const rand = (lo, hi) => lo + Math.random() * (hi - lo);
  const fields = {
    source: { F: p => p, div: () => 3, k: 0.4, name: "\\vec F = \\langle x,\\, y,\\, z\\rangle" },
    sink: { F: p => V.scale(-1, p), div: () => -3, k: 0.4, name: "\\vec F = \\langle -x,\\, -y,\\, -z\\rangle" },
    spin: { F: ([x, y]) => [-y, x, 0], div: () => 0, k: 0.45, name: "\\vec F = \\langle -y,\\, x,\\, 0\\rangle" },
    shear: { F: ([, y]) => [y, 0, 0], div: () => 0, k: 0.6, name: "\\vec F = \\langle y,\\, 0,\\, 0\\rangle" },
    two: { F: ([x, y, z]) => [z, y, x], div: () => 1, k: 0.45, name: "\\vec F = \\langle z,\\, y,\\, x\\rangle" },
    vary: { F: ([x]) => [x * x / 2, 0, 0], div: ([x]) => x, k: 0.6, name: "\\vec F = \\langle x^2/2,\\, 0,\\, 0\\rangle" }
  };
  let field = fields.source, dropped = [];
  const velocity = q => V.scale(field.k, field.F(q));
  const within = p => Math.abs(p[0]) < 2.5 && Math.abs(p[1]) < 2.5 && Math.abs(p[2]) < 1.6;
  const divFlow = S.particles({
    F: velocity, n: 220, inside: within,
    seed: () => [rand(-2.4, 2.4), rand(-2.4, 2.4), Math.random() < 0.7 ? 0 : rand(-1, 1)],
    color: (p, v) => S.mix("rise", "accent", Math.min(1, V.len(v) / 1.1))
  });
  S.stage("demo-div", { inputs: ["dv-x", "dv-r"], note: "dv-note", extent: 2.5, el: 58, az: 18, play: { auto: true },
    pill: b => { if (b.dataset.field) { field = fields[b.dataset.field]; dropped = []; divFlow.reset(); } },
    click: p => { if (within(p)) dropped.push(S.streamline(velocity, p, within)); },
    reset: () => (dropped = []) }, (g, [cx, r]) => {
    const { F, div } = field, centre = [cx, 0, 0];
    g.axes({ length: 2.7, ticks: false });
    divFlow.draw(g);
    const ball = (a, f) => [cx + r * Math.sin(f) * Math.cos(a), r * Math.sin(f) * Math.sin(a), r * Math.cos(f)];
    const time = (g.clock * 0.22 % 1) * 0.7;          // the ball is carried for 0.7 time units, then released again
    const d = div(centre);
    g.surface((a, f) => S.flow(F, ball(a, f), time, 6), [0, TAU], [0.001, Math.PI - 0.001],
      { color: Math.abs(d) < 0.02 ? "flat" : d > 0 ? "accent" : "rise", alpha: 0.5, nu: 30, nv: 16, mesh: [10, 5], meshAlpha: 0.35 });
    g.curve(range(70, 0, TAU).map(a => ball(a, Math.PI / 2)), { color: "ink", width: 2, dash: [5, 4], lift: 0.35 });
    // F · n on the starting sphere: out where positive, in where negative
    for (const [a, f] of [[0, 1.57], [1.57, 1.57], [3.14, 1.57], [4.71, 1.57], [0.8, 0.75], [3.9, 0.75], [2.35, 2.4], [5.5, 2.4], [0, 0.001]]) {
      const p = ball(a, f), n = V.unit(V.sub(p, centre)), through = V.dot(F(p), n);
      if (Math.abs(through) < 0.02) continue;
      const len = Math.min(0.85, 0.38 * Math.abs(through));
      const [from, to] = through > 0 ? [p, V.add(p, V.scale(len, n))] : [V.add(p, V.scale(len, n)), p];
      g.arrow(from, to, { color: "ink", width: 2.6, lift: 0.36 });
    }
    S.grow(dropped, g.clock);
    g.streams(dropped);
    const vol = 4 / 3 * Math.PI * r ** 3;
    g.note(`${tex(field.name)} · ${tex(`\\operatorname{div}\\vec F = ${n2(d)}`)} at the centre · flux out of the ball ${tex(`= \\operatorname{div}\\vec F \\times \\text{volume} = ${n2(d * vol)}`)} · ` +
      (Math.abs(d) < 0.02 ? "the shape may change but the volume does not" : d > 0 ? "the ball swells" : "the ball shrinks") + " · click the plane to drop a streamline");
  });
})();
