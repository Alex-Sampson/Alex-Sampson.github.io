// Calculus II, Lecture 11: a parametric curve traced, its velocity and tangent, and the distance travelled, in stages
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, mtext } = window.Lesson;
  const canvas = $("demo-param-canvas"), sIn = $("param-t");
  const PI = Math.PI;
  // each curve: position P(t), velocity V(t), parameter range, plot box (equal scales are set below), and its TeX
  const pre = {
    par: { P: t => [t * t + t, t * t - t], V: t => [2 * t + 1, 2 * t - 1], a: -5, b: 5, box: [-4, 34, -4, 34], name: "t",
           x: "t^2 + t", y: "t^2 - t", dx: "2t + 1", dy: "2t - 1", lim: "_{-5}" },
    half: { P: t => [Math.sin(t / 2), Math.cos(t / 2)], V: t => [Math.cos(t / 2) / 2, -Math.sin(t / 2) / 2], a: -PI, b: PI, box: [-1.6, 1.6, -0.6, 1.6], name: "\\theta",
            x: "\\sin\\tfrac\\theta2", y: "\\cos\\tfrac\\theta2", dx: "\\tfrac12\\cos\\tfrac\\theta2", dy: "-\\tfrac12\\sin\\tfrac\\theta2", lim: "_{-\\pi}" },
    loop: { P: t => [t ** 3 - 3 * t, t * t - 3], V: t => [3 * t * t - 3, 2 * t], a: -2.2, b: 2.2, box: [-4.5, 4.5, -3.8, 2.4], name: "t",
            x: "t^3 - 3t", y: "t^2 - 3", dx: "3t^2 - 3", dy: "2t", lim: "_{-2.2}" },
    spiral: { P: t => [t * Math.sin(t), t * Math.cos(t)], V: t => [Math.sin(t) + t * Math.cos(t), Math.cos(t) - t * Math.sin(t)], a: -2 * PI, b: 2 * PI, box: [-10, 7, -6.5, 7], name: "t",
              x: "t\\sin t", y: "t\\cos t", dx: "\\sin t + t\\cos t", dy: "\\cos t - t\\sin t", lim: "_{-2\\pi}" },
    log: { P: t => [Math.exp(3 * t), t + 2], V: t => [3 * Math.exp(3 * t), 1], a: -2.5, b: 0.7, box: [-0.5, 8.5, -1, 3], name: "t",
           x: "e^{3t}", y: "t + 2", dx: "3e^{3t}", dy: "1", lim: "_{-2.5}" },
  };
  let cur = pre.par;
  const tOf = (p, s) => p.a + (p.b - p.a) * s;
  const speed = (p, t) => Math.hypot(...p.V(t));
  const lengthTo = (p, t, n = 400) => { // Simpson's rule on the speed
    if (t === p.a) return 0;
    const h = (t - p.a) / n; let s = speed(p, p.a) + speed(p, t);
    for (let i = 1; i < n; i++) s += speed(p, p.a + i * h) * (i % 2 ? 4 : 2);
    return s * h / 3;
  };
  const arrow = (c, x0, y0, x1, y1, col) => {
    c.strokeStyle = col; c.fillStyle = col; c.lineWidth = 2.4; line(c, x0, y0, x1, y1);
    const a = Math.atan2(y1 - y0, x1 - x0), k = 9;
    c.beginPath(); c.moveTo(x1, y1);
    c.lineTo(x1 - k * Math.cos(a - 0.4), y1 - k * Math.sin(a - 0.4));
    c.lineTo(x1 - k * Math.cos(a + 0.4), y1 - k * Math.sin(a + 0.4)); c.closePath(); c.fill();
  };
  // stage 1 traces the curve; stage 2 stops at a point; stage 3 runs again and measures the distance
  const S = steps($("demo-param"), {
    names: ["Trace", "Velocity", "Distance"], dur: [5, 1.4, 6], formula: true, redraw: () => redraw(),
    drive: { input: sIn, value: (st, t) => (st === 1 ? 0.6 : ease(t)).toFixed(3) }
  });
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), p = cur, s = +sIn.value, t = tOf(p, s), { st, t: q } = S;
    c.clearRect(0, 0, w, h);
    // equal scales on both axes, so circles look round
    const W = w - 60, H = h - 34, [x0, x1, y0, y1] = p.box, k = Math.min(W / (x1 - x0), H / (y1 - y0));
    const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2, hx = W / k / 2, hy = H / k / 2;
    const span = Math.max(x1 - x0, y1 - y0), stp = span > 20 ? 5 : span > 8 ? 2 : span > 3 ? 1 : 0.5;
    const v = axes(c, [46, 10, W, H], [cx - hx, cx + hx, cy - hy, cy + hy], "x", [stp, stp]);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    const N = 600, all = Array.from({ length: N }, (_, i) => p.P(tOf(p, i / (N - 1))));
    const done = all.slice(0, Math.max(2, Math.round(s * (N - 1)) + 1));
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.6; path(c, v, all);
    c.strokeStyle = st === 2 ? C.accent : C.ink; c.lineWidth = st === 2 ? 3.2 : 2.4; path(c, v, done);
    // the direction of travel, as small arrowheads along the traced part
    if (st === 0) for (let i = 60; i < done.length - 5; i += 90) {
      const [ax, ay] = done[i], [bx, by] = done[i + 4];
      if (Math.hypot(v.X(bx) - v.X(ax), v.Y(by) - v.Y(ay)) > 1) arrow(c, v.X(ax), v.Y(ay), v.X(bx), v.Y(by), C.ink);
    }
    const [X, Y] = p.P(t), [vx, vy] = p.V(t), sp = Math.hypot(vx, vy);
    if (st === 1 && sp > 1e-9) {
      const ux = vx / sp, uy = vy / sp, L = span * 2, a = ease(q);
      c.strokeStyle = C.accent; c.lineWidth = 1.4; c.setLineDash([6, 5]);
      line(c, v.X(X - L * ux * a), v.Y(Y - L * uy * a), v.X(X + L * ux * a), v.Y(Y + L * uy * a)); c.setLineDash([]);
      // velocity arrow, scaled to a readable length, and its two components
      const len = Math.min(span * 0.18, Math.max(span * 0.06, sp * span * 0.02)) * a, ex = X + len * ux, ey = Y + len * uy;
      c.strokeStyle = C.rise; c.lineWidth = 1.2; c.setLineDash([3, 3]);
      line(c, v.X(X), v.Y(Y), v.X(ex), v.Y(Y)); line(c, v.X(ex), v.Y(Y), v.X(ex), v.Y(ey)); c.setLineDash([]);
      arrow(c, v.X(X), v.Y(Y), v.X(ex), v.Y(ey), C.rise);
      c.font = "italic 14px 'Source Serif 4', serif"; c.fillStyle = C.rise; c.textAlign = "center";
      mtext(c, "x'", (v.X(X) + v.X(ex)) / 2, v.Y(Y) + (ey >= Y ? 16 : -8), C.rise, "center", 15);
      mtext(c, "y'", v.X(ex) + (ex >= X ? 12 : -12), (v.Y(Y) + v.Y(ey)) / 2 + 4, C.rise, "center", 15);
    }
    dot(c, v.X(X), v.Y(Y), 5.5, C.ink);
    c.restore();
    $("param-t-out").textContent = t.toFixed(2);
    const eps = 0.005 * Math.max(sp, 1e-9);
    const slope = Math.abs(vx) < eps ? (sp < 1e-6 ? "\\text{undefined (the point stops)}" : "\\text{undefined: vertical tangent}") : Math.abs(vy) < eps ? "0 \\text{: horizontal tangent}" : (vy / vx).toFixed(3);
    const T = p.name, D = lengthTo(p, t);
    rich($("param-note"), [
      `As \\(${T}\\) runs from \\(${p.a.toFixed(2)}\\) to \\(${p.b.toFixed(2)}\\), the point \\((x, y) = (${p.x}, ${p.y})\\) moves along the curve; the arrowheads show its direction. Now \\(${T} = ${t.toFixed(2)}\\): the point is \\((${X.toFixed(2)}, ${Y.toFixed(2)})\\).`,
      `At \\(${T} = ${t.toFixed(2)}\\) the velocity is \\((x', y') = (${vx.toFixed(2)}, ${vy.toFixed(2)})\\), along the tangent line. Its slope is rise over run: \\(\\frac{dy}{dx} = \\frac{y'}{x'} = ${slope}\\).`,
      `The point moves at speed \\(\\sqrt{x'^2 + y'^2}\\); adding speed \\(\\times\\) time gives the distance travelled so far, \\(${D.toFixed(3)}\\) at \\(${T} = ${t.toFixed(2)}\\).`
    ][st]);
    S.labels(["the point \\((x(t), y(t))\\)", "\\(\\frac{dy}{dx} = \\frac{y'}{x'}\\)", "\\(\\int\\sqrt{x'^2 + y'^2}\\,dt\\)"]);
    S.formula([
      `${hot(`\\underbrace{x = ${p.x}}_{\\text{across}}`)},\\quad ${hot(`\\underbrace{y = ${p.y}}_{\\text{up}}`)}\\qquad (${X.toFixed(2)}, ${Y.toFixed(2)})`,
      `\\frac{dy}{dx} = \\frac{${hot(`\\overbrace{${p.dy}}^{y'}`)}}{${hot(`\\underbrace{${p.dx}}_{x'}`)}} = ${slope}`,
      `L = \\int${p.lim}^{${t.toFixed(2)}} ${hot(`\\underbrace{\\sqrt{\\big(${p.dx}\\big)^2 + \\big(${p.dy}\\big)^2}}_{\\text{speed}}`)}\\,d${T} = ${hot(D.toFixed(3))}`
    ][st]);
  });
  $("param-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-c]"); if (!b) return;
    cur = pre[b.dataset.c];
    $("param-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    S.settle();
  });
  $("param-pre").querySelector("button").setAttribute("aria-pressed", "true");
  S.st = 1; S.sync();
})();

// Practice Question 3: a rolling wheel draws the cycloid; its speed is the distance to where it touches the ground
(() => {
  const { $, C, fit, line, dot, view, rich, steps, hot, ease, mtext } = window.Lesson;
  const canvas = $("demo-cyc-canvas"), tIn = $("cyc-t"), PI = Math.PI;
  const P = t => [t - Math.sin(t), 1 - Math.cos(t)];
  const S = steps($("demo-cyc"), { names: ["Roll", "Speed", "Straighten"], dur: [5, 5, 4], formula: true, redraw: () => redraw(),
    drive: { input: tIn, value: (st, t) => (st === 0 ? 2 * PI * ease(t) : st === 1 ? 2 * PI * (0.04 + 0.62 * ease(t)) : 2 * PI) } });

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), { st, t } = S, a = +tIn.value;
    c.clearRect(0, 0, w, h);
    const x0 = -1.15, x1 = 2 * PI + 1.15, y0 = -1.75, y1 = 2.45;
    const u = Math.min((w - 8) / (x1 - x0), (h - 8) / (y1 - y0)), ox = (w - u * (x1 - x0)) / 2, oy = (h - u * (y1 - y0)) / 2;
    const X = x => ox + (x - x0) * u, Y = y => oy + (y1 - y) * u;
    const seg = (p, q, col, width, dash) => { c.strokeStyle = col; c.lineWidth = width; c.setLineDash(dash || []); line(c, X(p[0]), Y(p[1]), X(q[0]), Y(q[1])); c.setLineDash([]); };
    const poly = (pts, col, width, alpha) => {
      c.strokeStyle = col; c.lineWidth = width; c.globalAlpha = alpha ?? 1; c.beginPath();
      pts.forEach(([x, y], i) => (i ? c.lineTo(X(x), Y(y)) : c.moveTo(X(x), Y(y)))); c.stroke(); c.globalAlpha = 1;
    };
    const arch = upTo => Array.from({ length: 121 }, (_, i) => P(upTo * i / 120));

    seg([x0, 0], [x1, 0], C["ink-faint"], 1.4);
    [[0, "0"], [PI, "\\pi"], [2 * PI, "2\\pi"]].forEach(([v, s]) => { seg([v, 0], [v, -0.08], C["ink-faint"], 1.4); if (st < 2) mtext(c, s, X(v), Y(-0.08) + 17, C["ink-soft"], "center", 13); });
    poly(arch(2 * PI), C.rise, 1.4, 0.22);                 // where the point will go
    poly(arch(a), C.rise, 2.8);

    const p = P(a), centre = [a, 1];
    if (st < 2) {
      c.strokeStyle = C.ink; c.lineWidth = 1.8; c.beginPath(); c.arc(X(a), Y(1), u, 0, 2 * PI); c.stroke();
      for (let k = 0; k < 4; k++) {                        // spokes, turning with the wheel
        const q = a + k * PI / 2;
        seg(centre, [a - Math.sin(q), 1 - Math.cos(q)], C["ink-faint"], 1, k ? [] : []);
      }
      dot(c, X(a), Y(1), C.ink, 3);
    }
    if (st === 1) {
      const vx = 1 - Math.cos(a), vy = Math.sin(a), end = [p[0] + vx, p[1] + vy], speed = Math.hypot(vx, vy);
      seg([a, 0], p, C.accent, 2, [6, 4]);                 // from the ground contact to the point
      dot(c, X(a), Y(0), C.accent, 4);
      if (speed > 0.05) {
        seg(p, end, C.accent, 2.6);
        const ang = Math.atan2(Y(end[1]) - Y(p[1]), X(end[0]) - X(p[0]));
        c.fillStyle = C.accent; c.beginPath(); c.moveTo(X(end[0]), Y(end[1]));
        for (const s of [-0.4, 0.4]) c.lineTo(X(end[0]) - 10 * Math.cos(ang + s), Y(end[1]) - 10 * Math.sin(ang + s));
        c.closePath(); c.fill();
        mtext(c, "\\text{velocity}", X(end[0]) + 4, Y(end[1]) - 8, C.accent, "left", 13);
      }
    }
    if (st === 2) {                                        // every bit of the arch slides down and lies flat
      const e = ease(t), level = -0.6;
      const flat = Array.from({ length: 121 }, (_, i) => {
        const q = 2 * PI * i / 120, from = P(q), to = [PI - 4 + 4 * (1 - Math.cos(q / 2)), level];
        return [from[0] + (to[0] - from[0]) * e, from[1] + (to[1] - from[1]) * e];
      });
      poly(flat, C.accent, 3.2);
      if (e > 0.98) {
        for (let k = 0; k <= 4; k++) seg([PI - 4 + 2 * k, level + 0.09], [PI - 4 + 2 * k, level - 0.09], C.accent, 1.6);
        mtext(c, "\\text{the arch: } 8", X(PI), Y(level) - 8, C.accent, "center", 14);
        seg([0, -1.4], [2 * PI, -1.4], C["ink-soft"], 3.2);
        mtext(c, "\\text{the ground it rolled over: } 2\\pi", X(PI), Y(-1.4) - 8, C["ink-soft"], "center", 14);
      }
    } else dot(c, X(p[0]), Y(p[1]), C.accent, 6);

    const speed = 2 * Math.sin(a / 2);
    $("cyc-t-out").textContent = a.toFixed(2);
    rich($("cyc-note"), [
      "The point starts on the ground. As the wheel rolls a distance \\(t\\), it turns through the angle \\(t\\), and the point traces the arch.",
      `The wheel is pivoting about the spot where it touches the ground, so the point moves at right angles to the dashed line, with speed equal to its length, \\(2\\sin\\tfrac t2 = ${speed.toFixed(2)}\\).`,
      "Laid out flat, one arch is \\(8\\) long: four diameters of the wheel, and longer than the \\(2\\pi \\approx 6.28\\) the wheel travels."
    ][st]);
    S.labels(["\\((x(t),\\,y(t))\\)", "\\(2\\sin\\tfrac t2\\)", "\\(L = 8\\)"]);
    S.formula([
      `x = t - \\sin t, \\qquad y = 1 - \\cos t`,
      `\\sqrt{x'(t)^2 + y'(t)^2} = ${hot("2\\sin\\tfrac t2")}`,
      `L = \\int_0^{2\\pi} 2\\sin\\tfrac t2\\,dt = ${hot("8")}`
    ][st]);
  });
  S.st = 0; S.sync();
})();

// The opening example: an electron in a uniform magnetic field, in units where its mass and charge size are 1
(() => {
  const { stage } = window.Space;
  const PI = Math.PI;
  stage("demo-helix", {
    inputs: ["helix-t", "helix-B", "helix-vp", "helix-vz"], az: 32, el: 20, extent: 4.1, center: [0, 0, 2.6],
    note: "helix-note", play: { sweep: "helix-t", seconds: 9, hold: 1.5 }
  }, (g, [T, B, vp, vz]) => {
    const r = vp / B, P = t => [r * Math.cos(B * t), r * Math.sin(B * t), vz * t], END = 12;
    const path = (to, z) => Array.from({ length: 241 }, (_, i) => { const p = P(to * i / 240); return z === undefined ? p : [p[0], p[1], z]; });
    g.floor(0, 3, { alpha: 0.22 });
    g.axes({ length: 3, zLength: 6.4, negative: false, ticks: false });
    for (const [x, y] of [[-2.7, -2.7], [-2.7, 2.7], [2.7, -2.7]]) g.arrow([x, y, 0.3], [x, y, 2.3], { color: "ink-faint", width: 1.4 });
    g.label([2.7, -2.7, 2.3], "\\vec B", { color: "ink-soft", dx: 0, dy: -10, align: "center" });

    g.curve(Array.from({ length: 97 }, (_, i) => [r * Math.cos(2 * PI * i / 96), r * Math.sin(2 * PI * i / 96), 0]), { color: "accent", width: 1.8 });
    g.curve(path(END), { color: "ink-faint", width: 1, alpha: 0.55 });
    g.curve(path(T), { color: "rise", width: 2.8 });

    const p = P(T), shadow = [p[0], p[1], 0];
    g.line(shadow, p, { color: "ink-faint", width: 1, dash: [4, 4] });
    g.dot(shadow, { color: "accent", r: 4 });
    // the velocity, split into the part that goes round and the part that goes up
    g.arrow(p, [p[0] - vp * Math.sin(B * T) * 0.8, p[1] + vp * Math.cos(B * T) * 0.8, p[2]], { color: "accent", label: "v_\\perp" });
    if (vz > 0.02) g.arrow(p, [p[0], p[1], p[2] + vz * 2.4], { color: "rise", label: "v_\\parallel" });
    g.dot(p, { color: "ink", r: 5 });

    g.note(`Round: radius \\(r = v_\\perp / B = ${r.toFixed(2)}\\), angular speed \\(\\omega = B = ${B.toFixed(1)}\\). Up: \\(z = v_\\parallel t = ${p[2].toFixed(2)}\\). The speed \\(\\sqrt{v_\\perp^2 + v_\\parallel^2} = ${Math.hypot(vp, vz).toFixed(2)}\\) never changes: a magnetic force turns the particle but does no work.`);
  });
})();
