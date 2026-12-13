// Lecture 1 (MATH 283): a point and its distances to the coordinate planes, spheres, vector addition
(() => {
  const { tex } = window.Lesson;
  const S = window.Space;
  const { V, fmt, vec } = S;
  const GREEN = [58, 120, 90];

  // ---- Figure 1: the box from the origin to the point, with the three distances in colour ----
  S.stage("demo-point", { inputs: ["pt-x", "pt-y", "pt-z"], note: "pt-note", extent: 3.9, el: 26 }, (g, [x, y, z]) => {
    g.floor(0, 4);
    g.axes({ length: 4.4 });
    const p = [x, y, z], f = [x, y, 0];
    const corner = (i, j, k) => [i ? x : 0, j ? y : 0, k ? z : 0];
    // faces of the coordinate box
    const faces = [[[0,0,0],[1,0,0],[1,1,0],[0,1,0], "ink"], [[0,0,0],[0,1,0],[0,1,1],[0,0,1], "accent"], [[0,0,0],[1,0,0],[1,0,1],[0,0,1], "rise"]];
    faces.forEach(([a, b, c, d, color]) => g.poly([a, b, c, d].map(q => corner(...q)), { color, alpha: 0.13 }));
    for (const i of [0, 1]) for (const j of [0, 1]) {
      g.line(corner(0, i, j), corner(1, i, j), { color: "ink-faint", width: 1, dash: [3, 3] });
      g.line(corner(i, 0, j), corner(i, 1, j), { color: "ink-faint", width: 1, dash: [3, 3] });
      g.line(corner(i, j, 0), corner(i, j, 1), { color: "ink-faint", width: 1, dash: [3, 3] });
    }
    // the three perpendiculars, one to each coordinate plane
    const seg = (a, color, text) => {
      if (V.len(V.sub(a, p)) < 1e-9) return;
      g.line(a, p, { color, width: 3.4, lift: 0.04 });
      g.dot(a, { color, r: 3.5 });
      g.label(V.lerp(a, p, 0.5), text, { color });
    };
    seg(f, "ink", `|z| = ${fmt(Math.abs(z))}`);
    seg([0, y, z], "accent", `|x| = ${fmt(Math.abs(x))}`);
    seg([x, 0, z], GREEN, `|y| = ${fmt(Math.abs(y))}`);
    g.arrow([0, 0, 0], p, { color: "ink-soft", width: 1.6 });
    g.dot(p, { color: "accent", r: 7 });
    g.label(p, `(${fmt(x)},\\,${fmt(y)},\\,${fmt(z)})`, { dx: 12, dy: z < 0 ? 20 : -12 });
    g.note(`distance to \\(xy\\)-plane ${tex(fmt(Math.abs(z)))} · \\(yz\\)-plane ${tex(fmt(Math.abs(x)))} · \\(xz\\)-plane ${tex(fmt(Math.abs(y)))} · to origin ${tex(fmt(Math.hypot(x, y, z)))}`);
  });

  // ---- Figure 2: a sphere, the coordinate plane it is closest to, and the radius that just touches ----
  S.stage("demo-sphere", { inputs: ["sp-a", "sp-b", "sp-c", "sp-r"], note: "sp-note", extent: 5.6, center: [0, 0.6, 1.4], el: 20 }, (g, [a, b, c, r]) => {
    const O = [a, b, c];
    const d = [Math.abs(a), Math.abs(b), Math.abs(c)], near = d.indexOf(Math.min(...d));
    g.floor(0, 6, { alpha: 0.22 });
    g.axes({ length: 6 });
    // the nearest coordinate plane, as a tinted square around the sphere's foot on it
    const foot = O.map((v, k) => (k === near ? 0 : v));
    const [i, j] = [0, 1, 2].filter(k => k !== near);
    const quad = [[-1, -1], [1, -1], [1, 1], [-1, 1]].map(([s, t]) => {
      const q = [...foot]; q[i] += s * (r + 0.8); q[j] += t * (r + 0.8); return q;
    });
    g.poly(quad, { color: "rise", alpha: 0.22, edge: "rise" });
    // shadow of the sphere on the floor
    g.curve(S.range(90, 0, 2 * Math.PI).map(t => [a + r * Math.cos(t), b + r * Math.sin(t), 0]), { color: "ink-soft", dash: [4, 4], width: 1.2 });
    g.line(O, [a, b, 0], { color: "ink-faint", width: 1, dash: [3, 3] });
    g.surface((u, v) => [a + r * Math.sin(v) * Math.cos(u), b + r * Math.sin(v) * Math.sin(u), c + r * Math.cos(v)],
      [0, 2 * Math.PI], [0, Math.PI], { color: "accent", alpha: 0.34, nu: 36, nv: 20, mesh: [12, 6], meshAlpha: 0.3 });
    g.dot(O, { color: "ink", r: 4.5 });
    g.label(O, `(${fmt(a)},\\,${fmt(b)},\\,${fmt(c)})`, { dx: 8, dy: -10 });
    // radius aimed at the nearest plane
    const tip = [...O]; tip[near] -= Math.sign(O[near] || 1) * r;
    g.line(O, tip, { color: "ink", width: 2.6, lift: 0.3 });
    g.label(V.lerp(O, tip, 0.5), `r = ${fmt(r)}`, { dy: 16 });
    const gap = d[near] - r;
    if (Math.abs(gap) < 1e-9) g.dot(tip, { color: "rise", r: 6 });
    else if (gap > 0) g.line(tip, foot, { color: "rise", width: 2.4, dash: [5, 4], lift: 0.3 });
    const plane = ["yz", "xz", "xy"][near];
    g.note(`\\((x - (${fmt(a)}))^2 + (y - (${fmt(b)}))^2 + (z - (${fmt(c)}))^2 = ${fmt(r * r)}\\) · nearest is the \\(${plane}\\)-plane, ${tex(fmt(d[near]))} away: ` +
      (gap > 1e-9 ? "it fits with room to spare" : gap < -1e-9 ? "the sphere crosses it" : "it just touches"));
  });

  // ---- Figure 3: b carried to the tip of a, and the parallelogram a + b closes ----
  S.stage("demo-sum", { inputs: ["vs-a1", "vs-a2", "vs-a3", "vs-b1", "vs-b2", "vs-b3"], note: "vs-note", extent: 5, center: [0, 1.6, 1.8], el: 18 }, (g, v) => {
    const a = v.slice(0, 3), b = v.slice(3), s = V.add(a, b), O = [0, 0, 0];
    g.floor(0, 6, { alpha: 0.22 });
    g.axes({ length: 6, zLength: 7 });
    g.poly([O, a, s], { color: "accent", alpha: 0.13 });
    g.poly([O, s, b], { color: "rise", alpha: 0.13 });
    // the other two sides of the parallelogram
    g.arrow(O, b, { color: "rise", width: 1.6, dash: [5, 4], head: 9 });
    g.arrow(b, s, { color: "accent", width: 1.6, dash: [5, 4], head: 9 });
    // shadow on the floor
    const flat = q => [q[0], q[1], 0];
    g.curve([O, flat(a), flat(s)], { color: "ink-faint", width: 1.4, dash: [2, 4] });
    g.line(s, flat(s), { color: "ink-faint", width: 1, dash: [3, 3] });
    g.line(a, flat(a), { color: "ink-faint", width: 1, dash: [3, 3] });
    g.arrow(O, a, { color: "accent", width: 3.2, label: "\\vec a" });
    g.arrow(a, s, { color: "rise", width: 3.2, label: "\\vec b" });
    g.arrow(O, s, { color: "ink", width: 3.6, label: "\\vec a + \\vec b" });
    g.note(`${tex(`\\vec a = ${vec(a)}`)} · ${tex(`\\vec b = ${vec(b)}`)} · ${tex(`\\vec a + \\vec b = ${vec(s)}`)} · ${tex(`\\|\\vec a + \\vec b\\| = ${V.len(s).toFixed(2)} \\le \\|\\vec a\\| + \\|\\vec b\\| = ${(V.len(a) + V.len(b)).toFixed(2)}`)}`);
  });
})();
