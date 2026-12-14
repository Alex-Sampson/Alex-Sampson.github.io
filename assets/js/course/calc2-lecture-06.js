// Calculus II, Lecture 6: a surface of revolution built from frustum bands, in 3D and in four stages
(() => {
  const { $, steps, hot, ease, clamp } = window.Lesson;
  const { V, stage } = window.Space;
  const PI = Math.PI;
  const up = [0, 0, 1], right = [0, 1, 0], toward = [1, 0, 0];

  // Each surface is y = f(x) for a <= x <= b, turned about the y-axis ("v") or the x-axis ("h").
  // R(v), D(v): TeX for the radius and for the slant factor sqrt(1 + f'(x)^2) at the point v.
  const pre = {
    cup: {
      f: x => x * x, a: 1, b: 2, axis: "v", word: "the \\(y\\)-axis",
      desc: "\\(y = x^2\\) for \\(1 \\le x \\le 2\\), turned about the \\(y\\)-axis",
      plane: { x: [0, 2.7], y: [0, 4.7], xt: [1, 2], yt: [1, 2, 3, 4] },
      R: v => v, D: v => `\\sqrt{1 + 4${v}^2}`, rTex: "r = x", lim: "_1^2",
      tex: "\\tfrac\\pi6\\big(17\\sqrt{17} - 5\\sqrt5\\big)"
    },
    cubic: {
      f: x => x ** 3, a: 0, b: 2, axis: "h", stretch: 2, word: "the \\(x\\)-axis",
      desc: "\\(y = x^3\\) for \\(0 \\le x \\le 2\\), turned about the \\(x\\)-axis",
      plane: { x: [0, 2.6], y: [0, 9.2], xt: [1, 2], yt: [2, 4, 6, 8] },
      R: v => `${v}^3`, D: v => `\\sqrt{1 + 9${v}^4}`, rTex: "r = x^3", lim: "_0^2",
      tex: "\\tfrac{\\pi}{27}\\big(145\\sqrt{145} - 1\\big)"
    },
    sphere: {
      f: x => Math.sqrt(Math.max(0, 1 - x * x)), a: -1, b: 1, axis: "h", word: "the \\(x\\)-axis",
      desc: "\\(y = \\sqrt{1 - x^2}\\) for \\(-1 \\le x \\le 1\\), turned about the \\(x\\)-axis: a sphere of radius 1",
      plane: { x: [-1.5, 1.6], y: [0, 1.5], xt: [-1, 1], yt: [1] },
      R: v => `\\sqrt{1 - ${v}^2}`, D: v => `\\tfrac{1}{\\sqrt{1 - ${v}^2}}`, rTex: "r = \\sqrt{1 - x^2}", lim: "_{-1}^1",
      tex: "4\\pi",
      after: " On the sphere the radius and the slant cancel: every band of width \\(\\Delta x\\) has area \\(2\\pi\\,\\Delta x\\), Archimedes' result."
    }
  };
  // (u, r): distance along the axis, distance from it
  const ur = (p, x) => (p.axis === "v" ? [p.f(x), x] : [x, p.f(x)]);
  const frustums = (p, n) => {
    let S = 0, Cyl = 0;
    const d = (p.b - p.a) / n;
    for (let i = 0; i < n; i++) {
      const [u0, r0] = ur(p, p.a + i * d), [u1, r1] = ur(p, p.a + (i + 1) * d);
      S += PI * (r0 + r1) * Math.hypot(u1 - u0, r1 - r0);
      Cyl += 2 * PI * ((r0 + r1) / 2) * Math.abs(u1 - u0);     // the same bands with the slant left out
    }
    return [S, Cyl];
  };
  for (const p of Object.values(pre)) {
    p.exact = frustums(p, 20000)[0];
    p.A = p.axis === "v" ? up : right;
    p.N = p.axis === "v" ? right : up;
    p.stretch = p.stretch || 1;
    p.curve = Array.from({ length: 81 }, (_, i) => ur(p, p.a + (p.b - p.a) * i / 80));
    const us = p.curve.map(([u]) => u), R = Math.max(...p.curve.map(([, r]) => r));
    const top = p.axis === "v" ? p.plane.y[1] : p.plane.x[1], bot = Math.min(0, p.axis === "v" ? p.plane.y[0] : p.plane.x[0], ...us);
    const L = (Math.max(top, ...us) - bot) * p.stretch;
    p.E = 0.5 * Math.hypot(2 * R, L) * 0.95;
    p.centre = V.scale((Math.max(top, ...us) + bot) / 2 * p.stretch, p.A);
  }
  let cur = pre.cup;
  const at = (p, u, r, f) => V.add(V.scale(u * p.stretch, p.A), V.scale(r, V.add(V.scale(Math.cos(f), p.N), V.scale(Math.sin(f), toward))));
  const P2 = (p, x, y) => (p.axis === "v" ? at(p, y, x, 0) : at(p, x, y, 0));

  // the band swept by a polyline of (u, r) points turning from angle 0 to F
  function sweep(g, p, pts, F, o) {
    const m = Math.max(1, Math.ceil((o.steps || 40) * F / (2 * PI)));
    for (let j = 0; j < m; j++) {
      const f0 = F * j / m, f1 = F * (j + 1) / m;
      for (let i = 0; i + 1 < pts.length; i++) {
        const [u0, r0] = pts[i], [u1, r1] = pts[i + 1];
        const a = at(p, u0, r0, f0), b = at(p, u1, r1, f0), c = at(p, u1, r1, f1), d = at(p, u0, r0, f1);
        g.poly(r1 < 1e-9 ? [d, a, b, c] : [a, b, c, d], { color: o.color, alpha: o.alpha });
      }
    }
  }
  const ring = (g, p, [u, r], F, o) => g.curve(Array.from({ length: 49 }, (_, i) => at(p, u, r, F * i / 48)), o);

  // the short piece of the curve, its two legs, and its distance from the axis
  function measure(g, p, x0, x1, legs) {
    const y0 = p.f(x0), y1 = p.f(x1), ink = { color: "accent", width: 2.6, lift: 0.07 };
    g.line(P2(p, x0, y0), P2(p, x1, y1), ink);
    const [um, rm] = ur(p, (x0 + x1) / 2), mid = at(p, um, rm, 0);
    if (legs) {
      const soft = { color: "accent", width: 1.2, dash: [4, 4], lift: 0.05, alpha: 0.8 };
      g.line(P2(p, x0, y0), P2(p, x1, y0), soft);
      g.line(P2(p, x1, y0), P2(p, x1, y1), soft);
      g.label(P2(p, (x0 + x1) / 2, y0), "\\Delta x", { color: "accent", dx: 0, dy: 16, align: "center" });
      g.label(P2(p, x1, (y0 + y1) / 2), "\\Delta y", { color: "accent", dx: 8, dy: 0 });
    }
    g.label(mid, "\\Delta s", { color: "accent", dx: -10, dy: -10, align: "right" });
    g.line(at(p, um, 0, 0), mid, { color: "accent", width: 1.8, lift: 0.06 });
    g.label(at(p, um, rm * 0.5, 0), "r", { color: "accent", dx: 0, dy: -10, align: "center" });
  }

  let S;
  const invalidate = stage("demo-band", {
    inputs: ["band-n"], az: 28, el: 20, note: "band-note",
    extent: () => cur.E, center: () => cur.centre,
    pill: b => { cur = pre[b.dataset.p]; S && S.settle(); }
  }, (g, [n0]) => {
    if (!S) return;
    const p = cur, { st, t } = S;
    const n = st === 3 && n0 < 40 ? Math.round(n0 + (40 - n0) * ease(clamp(t / 0.6))) : n0;
    const d = (p.b - p.a) / n, nodes = Array.from({ length: n + 1 }, (_, i) => ur(p, p.a + i * d));

    // the axes of the curve's plane, and the axis of rotation
    const soft = { color: "ink-soft", width: 1.3, head: 9, lift: 0 };
    g.arrow(P2(p, p.plane.x[0], 0), P2(p, p.plane.x[1], 0), soft);
    g.arrow(P2(p, 0, p.plane.y[0]), P2(p, 0, p.plane.y[1]), soft);
    g.label(P2(p, p.plane.x[1], 0), "x", { color: "ink-soft", dx: 6, dy: 14 });
    g.label(P2(p, 0, p.plane.y[1]), "y", { color: "ink-soft", dx: 8, dy: 2 });
    for (const x of p.plane.xt) g.label(P2(p, x, 0), String(x), { small: true, color: "ink-faint", dx: 0, dy: 15, align: "center" });
    for (const y of p.plane.yt) g.label(P2(p, 0, y), String(y), { small: true, color: "ink-faint", dx: -7, dy: 4, align: "right" });
    const axisPts = p.axis === "v" ? [P2(p, 0, p.plane.y[0] - 0.3), P2(p, 0, p.plane.y[1] + 0.3)] : [P2(p, p.plane.x[0] - 0.2, 0), P2(p, p.plane.x[1] + 0.2, 0)];
    g.line(...axisPts, { color: "accent", width: 1.8, dash: [7, 5], lift: 0.05 });

    // the curve itself, in its plane
    const show = st === 0 ? ease(clamp(t / 0.5)) : 1;
    g.curve(p.curve.map(([u, r]) => at(p, u, r, 0)), { color: "ink", width: 2.4, alpha: show, lift: 0.04 });

    const k = Math.floor(n0 / 2), dk = (p.b - p.a) / n0, x0 = p.a + k * dk, x1 = x0 + dk;
    const one = [ur(p, x0), ur(p, x1)];
    // 1 · Slant: one short piece of the curve, with its run, rise and radius
    if (st === 0 && t > 0.45) measure(g, p, x0, x1, true);
    // 2 · Turn: the piece sweeps out one band; its ends trace circles
    if (st === 1) {
      const F = Math.max(2 * PI * ease(t), 1e-4);
      sweep(g, p, one, F, { color: "accent", alpha: 0.42, steps: 40 });
      one.forEach(q => ring(g, p, q, F, { color: "accent", width: 1.5, alpha: 0.9 }));
      measure(g, p, x0, x1, false);
    }
    // 3 · Add up: all n bands, one after another, on a pale outline of the surface
    let shown = 0, total = 0;
    if (st === 2) {
      sweep(g, p, p.curve, 2 * PI, { color: "ink-faint", alpha: 0.07, steps: 32 });
      const count = n * t;
      for (let i = 0; i < n; i++) {
        const a = clamp(count - i);
        if (a <= 0) break;
        const band = [nodes[i], nodes[i + 1]];
        sweep(g, p, band, 2 * PI, { color: i === k ? "accent" : "rise", alpha: 0.5 * a + 0.05, steps: 36 });
        ring(g, p, band[1], 2 * PI, { color: "rise", width: 1, alpha: 0.6 * a });
        if (a >= 1) { shown++; total += PI * (band[0][1] + band[1][1]) * Math.hypot(band[1][0] - band[0][0], band[1][1] - band[0][1]); }
      }
    }
    // 4 · Limit: thinner bands, then the smooth surface
    const [Sn, Cn] = frustums(p, n);
    if (st === 3) {
      const fade = clamp((t - 0.6) / 0.4);
      if (fade < 1) for (let i = 0; i < n; i++) sweep(g, p, [nodes[i], nodes[i + 1]], 2 * PI, { color: "rise", alpha: 0.5 * (1 - fade) + 0.03, steps: 36 });
      if (fade > 0) sweep(g, p, p.curve, 2 * PI, { color: "rise", alpha: 0.6 * fade, steps: 48 });
    }

    const stretched = p.stretch > 1 ? ` (The picture is stretched ${p.stretch} times along the axis, so that the shape is easier to see; the numbers are not.)` : "";
    g.note([
      `The curve ${p.desc}. Over a short step \\(\\Delta x\\) it rises \\(\\Delta y\\), so the piece has length \\(\\Delta s = \\sqrt{\\Delta x^2 + \\Delta y^2} \\approx \\sqrt{1 + f'(x)^2}\\,\\Delta x\\), and it lies at distance \\(${p.rTex}\\) from the axis.`,
      `Turned once about ${p.word}, the piece sweeps out a band (a slice of a cone). Cut and unrolled, it is very nearly a strip of length \\(2\\pi r\\) and width \\(\\Delta s\\), so \\(\\Delta S \\approx 2\\pi r\\,\\Delta s\\).`,
      `${shown} of ${n} bands: \\(\\sum\\Delta S = ${total.toFixed(4)}\\).`,
      `${n} bands: \\(${Sn.toFixed(4)}\\), and as \\(n \\to \\infty\\) the sum becomes the integral, \\(S = ${p.tex} \\approx ${p.exact.toFixed(4)}\\). The slant matters: the same bands taken as cylinders, \\(\\sum 2\\pi r\\,\\Delta u\\) along the axis, give \\(${Cn.toFixed(4)}\\), which settles on the wrong number.${p.after || ""}`
    ][st] + stretched);

    S.labels(["one short piece and its radius", "the piece sweeps out one band", "add up \\(n\\) bands", "let \\(n \\to \\infty\\): the integral"]);
    const band = (v, fresh) => {
      const w = s => (fresh ? hot(s) : s);
      return `${w(`\\underbrace{2\\pi ${p.R(v)}}_{2\\pi r}`)}\\cdot ${w(`\\underbrace{${p.D(v)}\\,\\Delta x}_{\\Delta s}`)}`;
    };
    S.formula([
      `${hot(`\\underbrace{${p.rTex}}_{\\text{radius}}`)}\\qquad ${hot(`\\underbrace{\\Delta s \\approx ${p.D("x")}\\,\\Delta x}_{\\text{slant length}}`)}`,
      `\\Delta S \\approx ${band("x", true)}`,
      `S \\approx ${hot("\\underbrace{\\sum_{i=1}^{n}}_{\\text{add up } n}")} ${band("x_i", false)}`,
      `S = ${hot(`\\underbrace{\\int${p.lim}}_{n \\to \\infty}`)} 2\\pi ${p.R("x")}\\,${p.D("x")}\\,${hot("dx")} ${hot(`= ${p.tex} \\approx ${p.exact.toFixed(3)}`)}`
    ][st]);
  });

  S = steps($("demo-band"), { names: ["Slant", "Turn", "Add up", "Limit"], dur: [2.4, 3.4, 3.6, 4], formula: true, redraw: invalidate });
  $("band-n").addEventListener("input", () => { if (S.st < 2) { S.st = 2; S.t = 1; } S.settle(); });
  S.sync();
})();
