// Lecture 2 (MATH 283): the angle between vectors, the cross product, and a line in space
(() => {
  const { tex } = window.Lesson;
  const S = window.Space;
  const { V, fmt, vec } = S;
  const O = [0, 0, 0];
  const deg = (a, b) => Math.acos(Math.max(-1, Math.min(1, V.dot(a, b) / (V.len(a) * V.len(b))))) * 180 / Math.PI;

  // ---- Figure 1: the angle between v = <2, 1, -1> and u = <1, x, 0>, with u projected onto v ----
  S.stage("demo-dot", { inputs: ["dot-x"], note: "dot-note", extent: 3.4, center: [0, 0.4, 0], el: 26, az: 68 }, (g, [x]) => {
    const v = [2, 1, -1], u = [1, x, 0];
    g.floor(0, 3, { alpha: 0.25 });
    g.axes({ length: 3.1 });
    const proj = V.scale(V.dot(u, v) / V.dot(v, v), v);
    g.line(V.scale(-1.2, v), V.scale(1.4, v), { color: "ink-faint", width: 1, dash: [3, 4] });
    g.line(O, proj, { color: "rise", width: 6 });
    g.line(u, proj, { color: "ink-soft", width: 1.4, dash: [4, 3] });
    if (V.len(proj) > 0.25 && V.len(V.sub(u, proj)) > 0.25) g.rightAngle(proj, V.scale(-1, proj), V.sub(u, proj));
    g.arrow(O, v, { color: "ink", width: 3.2, label: "\\vec v" });
    g.arrow(O, u, { color: "accent", width: 3.2, label: "\\vec u" });
    const th = deg(u, v);
    g.angle(O, v, u, { label: `\\theta = ${th.toFixed(1)}^\\circ`, r: 0.8 });
    g.line(u, [1, 0, 0], { color: "accent", width: 1, dash: [2, 4] });
    g.note(`${tex(`\\vec u \\cdot \\vec v = ${fmt(V.dot(u, v))}`)} · ${tex(`\\|\\vec u\\|\\,\\|\\vec v\\| = ${(V.len(u) * V.len(v)).toFixed(3)}`)} · ${tex(`\\theta = ${th.toFixed(1)}^\\circ`)} · projection of ${tex("\\vec u")} on ${tex("\\vec v")} (blue) has length ${tex(V.len(proj).toFixed(2))}`);
  });

  // ---- Figure 2: a × b stands perpendicular to the parallelogram whose area is its length ----
  const ids = ["cr-a1", "cr-a2", "cr-a3", "cr-b1", "cr-b2", "cr-b3"];
  const extent = v => Math.max(3, V.len(v.slice(0, 3)), V.len(v.slice(3))) * 1.05;
  S.stage("demo-cross", { inputs: ids, note: "cr-note", extent, el: 22, az: 26 }, (g, v) => {
    const a = v.slice(0, 3), b = v.slice(3), n = V.cross(a, b), size = V.len(n), E = g.E;
    g.floor(0, E, { alpha: 0.2 });
    g.axes({ length: E });
    const s = V.add(a, b);
    g.surface((p, q) => V.add(V.scale(p, a), V.scale(q, b)), [0, 1], [0, 1], { color: "accent", alpha: 0.42, nu: 10, nv: 10, mesh: [4, 4], meshColor: "accent", meshAlpha: 0.35 });
    g.curve([a, s, b], { color: "ink-soft", width: 1.4, dash: [4, 3] });
    g.arrow(O, a, { color: "accent", width: 3.2, label: "\\vec a" });
    g.arrow(O, b, { color: "rise", width: 3.2, label: "\\vec b" });
    if (size > 1e-9) {
      const show = V.scale(Math.min(size, E * 0.95), V.unit(n));
      g.arrow(O, show, { color: "ink", width: 3.6, label: "\\vec a \\times \\vec b" });
      g.arrow(O, V.scale(-0.55, show), { color: "ink-faint", width: 1.6, dash: [5, 4], label: "\\vec b \\times \\vec a" });
      g.rightAngle(O, show, a); g.rightAngle(O, show, b);
      g.angle(O, a, b, { label: "\\theta", r: Math.min(V.len(a), V.len(b)) * 0.32 });
    }
    const th = V.len(a) && V.len(b) ? deg(a, b) : NaN;
    g.note(`${tex(`\\vec a \\times \\vec b = ${vec(n)}`)} · area ${tex(`= \\|\\vec a \\times \\vec b\\| = ${size.toFixed(2)}`)}` + (isNaN(th) ? "" : ` · ${tex(`\\theta = ${th.toFixed(1)}^\\circ`)}`) +
      (size > E * 0.95 ? " · arrow shortened to fit" : ""));
  });

  // ---- Figure 3: a point travelling along r(t) = P0 + t d ----
  const line = ["ln-x", "ln-y", "ln-z", "ln-a", "ln-b", "ln-c", "ln-t"];
  S.stage("demo-line", { inputs: line, note: "ln-note", extent: 5.2, center: [0, 0, 0.3], el: 22 }, (g, v) => {
    const [x0, y0, z0, a, b, c, t] = v, P0 = [x0, y0, z0], d = [a, b, c];
    g.floor(-3, 5, { alpha: 0.24 });
    g.axes({ length: 5.4, zMin: -3 });
    if (V.len(d) === 0) { g.note("the direction vector must not be zero"); return; }
    const at = s => V.add(P0, V.scale(s, d)), floor = p => [p[0], p[1], -3];
    const pts = S.range(48, -3, 3).map(at).map(p => (Math.max(...p.map(Math.abs)) <= 6.5 ? p : null));
    g.curve(pts, { color: "ink", width: 2.8 });
    g.curve(pts.map(p => p && floor(p)), { color: "ink-faint", width: 2, dash: [5, 4] });
    const p = at(t);
    g.line(p, floor(p), { color: "accent", width: 1.2, dash: [3, 3] });
    g.dot(floor(p), { color: "flat", r: 3.5 });
    g.arrow(P0, at(1), { color: "rise", width: 3.6, label: "\\vec d" });
    g.dot(P0, { color: "flat", r: 5 });
    g.label(P0, "P_0", { dx: -10, dy: -10, align: "right" });
    g.dot(p, { color: "accent", r: 7 });
    g.label(p, `t = ${fmt(t)}`, { dy: 18 });
    const term = (s, k) => `${s < 0 ? "−" : "+"} ${Math.abs(s) === 1 ? "" : fmt(Math.abs(s))}${k}`;
    g.note(`${tex("\\vec r(t) = P_0 + t\\,\\vec d")} · ${tex(`x = ${fmt(x0)} ${term(a, "t")}`)} · ${tex(`y = ${fmt(y0)} ${term(b, "t")}`)} · ${tex(`z = ${fmt(z0)} ${term(c, "t")}`)}`);
  });
})();
