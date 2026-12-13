// Lecture 3 (MATH 283): lines, planes, vector-valued functions, and arc length
(() => {
  const { tex } = window.Lesson;
  const S = window.Space;
  const { V, fmt, vec } = S;
  const O = [0, 0, 0];

  // ---- Figure 1: the line through two points, solid between them ----
  S.stage("demo-seg", { inputs: ["sg-x0", "sg-y0", "sg-z0", "sg-x1", "sg-y1", "sg-z1", "sg-t"], note: "sg-note", extent: 6.6, center: [0, 0, 2.5], el: 20 }, (g, v) => {
    const r0 = v.slice(0, 3), r1 = v.slice(3, 6), t = v[6], d = V.sub(r1, r0);
    const at = s => V.add(r0, V.scale(s, d)), floor = p => [p[0], p[1], 0];
    g.floor(0, 5, { alpha: 0.24 });
    g.axes({ length: 5.4, zLength: 8 });
    g.curve(S.range(30, -1, 2).map(at), { color: "ink-faint", width: 1.6, dash: [6, 4] });
    g.curve([r0, r1], { color: "ink", width: 3.6 });
    g.curve([floor(r0), floor(r1)], { color: "ink-faint", width: 3, dash: [3, 3] });
    [r0, r1].forEach((p, i) => {
      g.line(p, floor(p), { color: "ink-faint", width: 1, dash: [3, 3] });
      g.dot(p, { color: "flat", r: 5 });
      g.label(p, `\\vec r_${i ? 1 : 0}`, { dy: -10 });
    });
    g.arrow(O, r0, { color: "ink-soft", width: 1.4, label: "\\vec r_0" });
    g.arrow(r0, at(0.4), { color: "rise", width: 3.6, label: "\\vec v" });
    const p = at(t);
    g.arrow(O, p, { color: "accent", width: 2, label: "\\vec r(t)" });
    g.dot(p, { color: "accent", r: 7 });
    g.note(`${tex(`\\vec r(t) = ${vec(r0)} + t\\,${vec(d)}`)} · ${tex(`\\vec r(${fmt(t)}) = ${vec(p)}`)}`);
  });

  // ---- Figure 2: a plane, its normal, and the trace it leaves on the floor ----
  S.stage("demo-plane", { inputs: ["pl-a", "pl-b", "pl-c", "pl-x0", "pl-y0", "pl-z0"], note: "pl-note", extent: 4.6, el: 22 }, (g, v) => {
    const n = v.slice(0, 3), p0 = v.slice(3);
    g.floor(0, 4, { alpha: 0.22 });
    g.axes({ length: 4.4 });
    if (V.len(n) < 1e-9) { g.note("the normal vector must not be zero"); return; }
    const nh = V.unit(n);
    const u = V.unit(V.cross(nh, Math.abs(nh[2]) < 0.9 ? [0, 0, 1] : [0, 1, 0])), w = V.cross(nh, u);
    const at = (s, t) => V.add(p0, V.add(V.scale(s, u), V.scale(t, w)));
    g.surface(at, [-3.2, 3.2], [-3.2, 3.2], { color: "accent", alpha: 0.38, nu: 16, nv: 16, mesh: [8, 8], meshColor: "accent", meshAlpha: 0.45 });
    g.curve([at(-3.2, -3.2), at(3.2, -3.2), at(3.2, 3.2), at(-3.2, 3.2), at(-3.2, -3.2)], { color: "accent", width: 1.6 });
    // where the patch meets the floor z = 0
    if (Math.abs(w[2]) > 1e-6) {
      const pts = S.range(40, -3.2, 3.2).map(s => { const t = -(p0[2] + s * u[2]) / w[2]; return Math.abs(t) <= 3.2 ? at(s, t) : null; });
      g.curve(pts, { color: "ink", width: 2, dash: [2, 4] });
    }
    g.arrow(p0, V.add(p0, V.scale(2.2, nh)), { color: "ink", width: 3.4, label: "\\vec n" });
    const r = at(1.8, 1.1);
    g.arrow(p0, r, { color: "rise", width: 2.6, label: "\\vec r - \\vec r_0" });
    g.rightAngle(p0, nh, V.sub(r, p0), 0.45);
    g.dot(p0, { color: "flat", r: 5.5 });
    g.label(p0, "\\vec r_0", { dx: -9, dy: 16, align: "right" });
    g.dot(r, { color: "rise", r: 4.5 });
    const coef = q => (q === 1 ? "" : q === -1 ? "−" : fmt(q));
    const d = V.dot(n, p0), sign = q => (q < 0 ? "−" : "+");
    g.note(`${tex("\\vec n \\cdot (\\vec r - \\vec r_0) = 0")} · ${tex(`${coef(n[0])}x ${sign(n[1])} ${coef(Math.abs(n[1]))}y ${sign(n[2])} ${coef(Math.abs(n[2]))}z = ${fmt(d)}`)} · dotted line: trace in the \\(xy\\)-plane`);
  });

  // ---- Figure 3: r(t) = <t², 3t, t³ − t>, its shadows, and the tangent line ----
  const r = t => [t * t, 3 * t, t ** 3 - t], rp = t => [2 * t, 3, 3 * t * t - 1];
  S.stage("demo-curve", { play: { sweep: "cv-t", seconds: 9 }, inputs: ["cv-t"], note: "cv-note", extent: 10.5, center: [2, 0, 2.5], el: 18, az: 28 }, (g, [t]) => {
    g.floor(-7, 8, { alpha: 0.22 });
    g.axes({ length: 8, zLength: 12, zMin: -7 });
    const pts = S.range(120, -2, 2.5).map(r);
    g.curve(pts.map(p => [p[0], p[1], -7]), { color: "ink-faint", width: 1.8, dash: [5, 4] });
    g.curve(pts.map(p => [0, p[1], p[2]]), { color: "rise", width: 1.4, dash: [3, 4], alpha: 0.7 });
    g.curve(pts, { color: "ink", width: 3 });
    const p = r(t), d = rp(t), u = V.scale(4.5 / V.len(d), d);
    g.line(V.sub(p, u), V.add(p, u), { color: "accent", width: 2.4 });
    g.line(p, [p[0], p[1], -7], { color: "ink-faint", width: 1, dash: [3, 3] });
    g.arrow(p, V.add(p, V.scale(0.4, d)), { color: "accent", width: 4, label: "\\vec r'(t)" });
    g.arrow(O, p, { color: "ink-soft", width: 1.4, label: "\\vec r(t)" });
    g.dot(p, { color: "flat", r: 6.5 });
    g.note(`${tex(`\\vec r(${fmt(t)}) = ${vec(p)}`)} · ${tex(`\\vec r'(${fmt(t)}) = ${vec(d)}`)} · speed ${tex(V.len(d).toFixed(2))}`);
  });

  // ---- Figure 4: arc length along r(t) = <e^{2t} cos 2t, 2, e^{2t} sin 2t> ----
  const spiral = t => [Math.exp(2 * t) * Math.cos(2 * t), 2, Math.exp(2 * t) * Math.sin(2 * t)];
  const length = t => Math.SQRT2 * (Math.exp(2 * t) - 1);
  S.stage("demo-arc", { inputs: ["ar-t"], note: "ar-note", extent: 5.6, center: [-0.5, 1, 3], el: 16, az: 70 }, (g, [t]) => {
    g.floor(0, 4, { alpha: 0.22 });
    g.axes({ length: 4.6, zLength: 8 });
    g.poly([[-4, 2, 0], [3, 2, 0], [3, 2, 7.5], [-4, 2, 7.5]], { color: "flat", alpha: 0.12, edge: "ink-faint" });
    g.label([-4, 2, 7.5], "\\text{plane } y = 2", { color: "ink-faint", dx: 0, dy: -4, align: "center" });
    g.curve(S.range(90, 0, 1).map(spiral), { color: "ink-faint", width: 1.6, dash: [5, 4] });
    // the part already travelled, coloured from blue to scarlet by how far it has gone
    const n = 60;
    for (let i = 0; i < n; i++) g.curve([spiral(t * i / n), spiral(t * (i + 1) / n)], { color: S.heat(i / n * t), width: 5.5, lift: 0.04 });
    g.curve(S.range(60, 0, 1).map(spiral).map(p => [p[0], 0, p[2]]), { color: "ink-faint", width: 1, alpha: 0.5 });
    g.dot(spiral(0), { color: "flat", r: 5 });
    g.label(spiral(0), "t = 0", { dy: 18 });
    g.dot(spiral(t), { color: "accent", r: 7 });
    g.label(spiral(t), `s = ${length(t).toFixed(2)}`, { dy: -12 });
    g.note(`arc length ${tex(`s(t) = \\sqrt2\\,(e^{2t} - 1) = ${length(t).toFixed(3)}`)} · speed ${tex(`\\|\\vec r'(t)\\| = ${(2 * Math.SQRT2 * Math.exp(2 * t)).toFixed(2)}`)}`);
  });
})();
