// Calculus II, Lecture 5: a solid of revolution in 3D, cut into disks, washers or shells; polygons approaching a curve
(() => {
  const { $, C, fit, axes, line, path, view, rich, mtext } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const PI = Math.PI;

  // ======== Figure 1: a region turned about an axis, then cut into disks, washers or shells ========
  // A point of the region is described by (u, ρ): u along the axis of rotation and ρ its signed
  // distance from the axis, in the plane of the region. Turning by φ sends (u, ρ) to
  // u·A + ρ(cos φ·N + sin φ·B), where A runs along the axis and N, B span the plane across it.
  // The figure plays in four stages: Radius, Turn, Add up, Limit.
  (() => {
    const { V, stage } = window.Space, Space = window.Space;
    const { reduced } = window.Lesson;
    const nIn = $("rev-n"), ease = t => (t < 0.5 ? 2 * t * t : 1 - 2 * (1 - t) ** 2);
    const clamp = t => Math.max(0, Math.min(1, t));
    const up = [0, 0, 1], right = [0, 1, 0], toward = [1, 0, 0];

    // Each preset: the region in the xy-plane, the axis, the slicing interval, and one slice
    // [a, b] of that interval as a box {u: [u0, u1], q: [q0, q1]} in distance from the axis.
    const pre = {
      disk: {
        axis: "v", c: 0, word: "disk", words: "disks", across: true, d: "\\Delta y", stretch: 3,
        region: [[0, 1], ...sample(y => [Math.exp(y), y], 1, 2, 50), [0, 2]],
        lo: 1, hi: 2, slab: (a, b) => ({ u: [a, b], q: [0, Math.exp((a + b) / 2)] }),
        plane: { x: [0, 8.2], y: [0, 2.6], xt: [2, 4, 6, 8], yt: [1, 2] },
        desc: "bounded by \\(y = \\ln x\\), \\(y = 1\\), \\(y = 2\\) and \\(x = 0\\), turned about the \\(y\\)-axis",
        dV: "\\pi r^2\\,\\Delta y", int: "\\int_1^2 \\pi e^{2y}\\,dy",
        exact: PI / 2 * (Math.exp(4) - Math.exp(2)), exTex: "\\tfrac\\pi2(e^4 - e^2)",
        tags: [["r", "r = e^{y}"]], v: "y", lim: "_1^2",
        start: [["r = e^{y}", "\\text{radius}"]],
        dv: v => [[`\\pi\\big(e^{${v}}\\big)^2`, "\\text{circle } \\pi r^2"]]
      },
      washer: {
        axis: "h", c: 0, word: "washer", words: "washers", across: true, d: "\\Delta x",
        region: [...sample(x => [x, 4 * x], 0, 1, 2), ...sample(x => [x, 8 * x - 4 * x * x], 1, 0, 50)],
        lo: 0, hi: 1, slab: (a, b) => { const m = (a + b) / 2; return { u: [a, b], q: [4 * m, 8 * m - 4 * m * m] }; },
        plane: { x: [0, 1.4], y: [0, 4.7], xt: [0.5, 1], yt: [1, 2, 3, 4] },
        desc: "between \\(y = 8x - 4x^2\\) and \\(y = 4x\\), turned about the \\(x\\)-axis",
        dV: "\\pi\\big(r_{\\text{out}}^2 - r_{\\text{in}}^2\\big)\\Delta x", int: "\\int_0^1 \\pi\\big[(8x - 4x^2)^2 - (4x)^2\\big]dx",
        exact: 16 * PI / 5, exTex: "\\tfrac{16\\pi}{5}",
        tags: [["out", "r_{\\text{out}} = 8x - 4x^2"], ["in", "r_{\\text{in}} = 4x"]], v: "x", lim: "_0^1",
        start: [["r_{\\text{out}} = 8x - 4x^2", "\\text{outer radius}"], ["r_{\\text{in}} = 4x", "\\text{inner radius}"]],
        dv: v => [[`\\pi\\big[(8${v} - 4${v}^2)^2 - (4${v})^2\\big]`, "\\text{ring } \\pi r_{\\text{out}}^2 - \\pi r_{\\text{in}}^2"]]
      },
      shell: {
        axis: "v", c: 0, word: "shell", words: "shells", across: false, d: "\\Delta x",
        region: [[1, 0], [3, 0], ...sample(x => [x, 6 / x], 3, 1, 50)],
        lo: 1, hi: 3, slab: (a, b) => ({ u: [0, 12 / (a + b)], q: [a, b] }),
        plane: { x: [0, 3.6], y: [0, 6.7], xt: [1, 2, 3], yt: [2, 4, 6] },
        desc: "under \\(y = \\tfrac6x\\) for \\(1 \\le x \\le 3\\), turned about the \\(y\\)-axis",
        dV: "2\\pi r h\\,\\Delta x", int: "\\int_1^3 2\\pi x\\cdot\\tfrac6x\\,dx",
        exact: 24 * PI, exTex: "24\\pi",
        tags: [["r", "r = x"], ["h", "h = \\tfrac6x"]], v: "x", lim: "_1^3",
        start: [["r = x", "\\text{radius}"], ["h = \\tfrac6x", "\\text{height}"]],
        dv: v => [[`2\\pi ${v}`, "2\\pi r"], [`\\tfrac{6}{${v}}`, "h"]],
        after: " Every midpoint sum is exact here, because \\(r h = x\\cdot\\tfrac6x = 6\\) is constant."
      },
      shell3: {
        axis: "v", c: 3, word: "shell", words: "shells", across: false, d: "\\Delta x",
        region: [[0, 0], [2, 0], ...sample(x => [x, x * x], 2, 0, 50)],
        lo: 0, hi: 2, slab: (a, b) => { const m = (a + b) / 2; return { u: [0, m * m], q: [3 - b, 3 - a] }; },
        plane: { x: [0, 3.7], y: [0, 4.6], xt: [1, 2, 3], yt: [1, 2, 3, 4] },
        desc: "under \\(y = x^2\\) for \\(0 \\le x \\le 2\\), turned about the line \\(x = 3\\)",
        dV: "2\\pi r h\\,\\Delta x", int: "\\int_0^2 2\\pi(3 - x)x^2\\,dx",
        exact: 8 * PI, exTex: "8\\pi",
        tags: [["r", "r = 3 - x"], ["h", "h = x^2"]], axisTag: "x = 3", v: "x", lim: "_0^2",
        start: [["r = 3 - x", "\\text{radius}"], ["h = x^2", "\\text{height}"]],
        dv: v => [[`2\\pi(3 - ${v})`, "2\\pi r"], [`${v}^2`, "h"]]
      }
    };
    // Turn plane coordinates into axis coordinates, and fix the size of each scene
    for (const p of Object.values(pre)) {
      p.A = p.axis === "v" ? up : right;
      p.N = p.axis === "v" ? right : up;
      p.uv = ([x, y]) => (p.axis === "v" ? [y, x - p.c] : [x, y - p.c]);
      p.pts = p.region.map(p.uv);
      p.side = Math.sign(p.pts.reduce((t, [, r]) => t + r, 0));
      const us = p.pts.map(([u]) => u), R = Math.max(...p.pts.map(([, r]) => Math.abs(r)));
      p.span = [Math.min(...us), Math.max(...us)];
      // Fit the whole solid and the drawn axes, whichever way the reader turns it
      const yTop = p.axis === "v" ? p.plane.y[1] : p.plane.x[1];
      p.stretch = p.stretch || 1;                 // drawn length along the axis per unit
      const L = (Math.max(p.span[1], yTop) - Math.min(p.span[0], 0)) * p.stretch;
      p.E = 0.5 * Math.hypot(2 * R, L) * 0.95;
      p.centre = V.scale((Math.max(p.span[1], yTop) + Math.min(p.span[0], 0)) / 2 * p.stretch, p.A);
    }
    let cur = pre.disk;
    const at = (p, u, r, f) => V.add(V.scale(u * p.stretch, p.A), V.scale(r, V.add(V.scale(Math.cos(f), p.N), V.scale(Math.sin(f), toward))));

    // The surface swept by a polyline of (u, ρ) points as it turns from angle 0 to angle F
    function sweep(g, p, pts, F, o) {
      const m = Math.max(1, Math.ceil((o.steps || 40) * F / (2 * PI)));
      for (let j = 0; j < m; j++) {
        const f0 = F * j / m, f1 = F * (j + 1) / m;
        for (let i = 0; i + 1 < pts.length; i++) {
          const [u0, r0] = pts[i], [u1, r1] = pts[i + 1];
          if (Math.abs(r0) < 1e-9 && Math.abs(r1) < 1e-9) continue;   // an edge on the axis sweeps nothing
          const a = at(p, u0, r0, f0), b = at(p, u1, r1, f0), c = at(p, u1, r1, f1), d = at(p, u0, r0, f1);
          g.poly(Math.abs(r1) < 1e-9 ? [d, a, b, c] : [a, b, c, d], { color: o.color, alpha: o.alpha });
        }
      }
    }
    const outline = (g, p, pts, f, o) => g.curve([...pts, pts[0]].map(([u, r]) => at(p, u, r, f)), o);
    const face = (g, p, pts, f, o) => g.poly(pts.map(([u, r]) => at(p, u, r, f)), o);

    // One slice: the box of the slab as a closed outline in (u, ρ), on the side of the region
    const box = (p, s) => {
      const [u0, u1] = s.u, [q0, q1] = s.q.map(q => q * p.side);
      return [[u0, q0], [u1, q0], [u1, q1], [u0, q1], [u0, q0]];
    };
    const slabVolume = s => PI * (s.q[1] ** 2 - s.q[0] ** 2) * (s.u[1] - s.u[0]);
    function slab(g, p, s, F, color, alpha) {
      const pts = box(p, s);
      sweep(g, p, pts, F, { color, alpha, steps: 30 });
      if (F < 2 * PI - 1e-6) {                       // the cut faces while it is still turning
        face(g, p, pts.slice(0, 4), 0, { color, alpha: Math.min(0.9, alpha + 0.2) });
        face(g, p, pts.slice(0, 4), F, { color, alpha: Math.min(0.9, alpha + 0.2) });
      }
      outline(g, p, pts.slice(0, 4), F, { color, width: 1.3, alpha: 0.9 });
    }
    // Lengths of the representative slice, drawn in the plane of the region
    function measure(g, p, s) {
      const Q = (u, q) => at(p, u, p.side * q, 0), um = (s.u[0] + s.u[1]) / 2, qm = (s.q[0] + s.q[1]) / 2;
      const ink = { color: "accent", width: 2.2, lift: 0.06 };
      for (const [kind, tex] of p.tags) {
        if (kind === "r" && p.across) { g.line(Q(um, 0), Q(um, s.q[1]), ink); g.label(Q(um, s.q[1] * 0.55), tex, { color: "accent", dy: -10 }); }
        if (kind === "out") { g.line(Q(s.u[1], 0), Q(s.u[1], s.q[1]), ink); g.label(Q(s.u[1], s.q[1]), tex, { color: "accent", dx: 10, dy: 2 }); }
        if (kind === "in") { g.line(Q(s.u[0], 0), Q(s.u[0], s.q[0]), ink); g.label(Q(s.u[0], s.q[0] * 0.5), tex, { color: "accent", dx: -10, align: "right" }); }
        if (kind === "r" && !p.across) { g.line(Q(0, 0), Q(0, qm), ink); g.label(Q(0, qm / 2), tex, { color: "accent", dx: 0, dy: -12, align: "center" }); }
        if (kind === "h") { g.line(Q(0, s.q[1]), Q(s.u[1], s.q[1]), ink); g.label(Q(s.u[1] / 2, s.q[1]), tex, { color: "accent", dx: p.side > 0 ? 10 : -10, align: p.side > 0 ? "left" : "right" }); }
      }
      const tip = p.across ? Q(s.u[1], s.q[1]) : Q(s.u[1], qm);
      if (!p.tags.some(([k]) => k === "out")) g.label(tip, p.d, { color: "accent", dx: p.across ? 10 : 0, dy: p.across ? 14 : -10, align: p.across ? "left" : "center" });
    }

    // ---- the four stages: Radius, Turn, Add up, Limit ----
    // The formula above the picture is built in step: radius, then one slice, then the sum, then the integral.
    const DUR = [2.2, 3.4, 3.6, 4];
    let st = 0, t = 0, run = null, hold = 0, prev = 0;
    const items = [...document.querySelectorAll("#demo-rev ol.stages li")];
    const playBtn = $("rev-play"), buildEl = $("rev-build");
    let built = "";
    // The newest pieces are scarlet; every labelled piece carries its name under a brace
    const hex = Space.mix("accent", "accent", 0).map(x => Math.round(x).toString(16).padStart(2, "0")).join("");
    // A formula wider than the figure shrinks to fit (phones), rather than scrolling
    function fitBuild() {
      buildEl.style.fontSize = "";
      const k = buildEl.querySelector(".katex");
      if (!k) return;
      // the widest part may be a label under a brace, so measure everything that was drawn
      let lo = Infinity, hi = -Infinity;
      for (const el of k.querySelectorAll("span")) {
        const r = el.getBoundingClientRect();
        if (r.width) { lo = Math.min(lo, r.left); hi = Math.max(hi, r.right); }
      }
      const room = buildEl.clientWidth - 28, need = hi - lo;
      if (need > room) buildEl.style.fontSize = `${Math.max(55, Math.floor(100 * room / need))}%`;
    }
    addEventListener("resize", fitBuild);
    function build(p) {
      const key = p.word + p.lim + st;
      if (key === built) return;
      built = key;
      const v = p.v, vi = `${v}_i`, d = `\\Delta ${v}`;
      const piece = (tex, cap, fresh) => {
        const body = cap ? `\\underbrace{${tex}}_{${cap}}` : tex;
        return fresh ? `\\textcolor{#${hex}}{${body}}` : body;
      };
      const slice = (w, fresh) => p.dv(w).map(([a, b]) => piece(a, b, fresh)).join("\\cdot ");
      const tex = [
        p.start.map(([a, b]) => piece(a, b, true)).join("\\qquad "),
        `\\Delta V = ${slice(v, true)}\\;\\;${piece(d, "\\text{thickness}", true)}`,
        `V \\approx ${piece("\\sum_{i=1}^{n}", `\\text{add up } n`, true)} ${slice(vi, false)}\\;\\;${piece(d, "\\text{thickness}", false)}`,
        `V = ${piece(`\\int${p.lim}`, "n \\to \\infty", true)} ${slice(v, false)}\\,${piece(`d${v}`, "", true)} ${piece(`= ${p.exTex} \\approx ${p.exact.toFixed(3)}`, "", true)}`
      ][st];
      if (window.katex) katex.render(tex, buildEl, { displayMode: true, throwOnError: false }); else buildEl.textContent = tex;
      fitBuild();
      buildEl.classList.remove("fresh"); void buildEl.offsetWidth; buildEl.classList.add("fresh");
    }

    const invalidate = stage("demo-rev", {
      inputs: ["rev-n"], az: 30, el: 22, note: "rev-note",
      extent: () => cur.E, center: () => cur.centre,
      pill: b => { cur = pre[b.dataset.p]; t = 1; sync(); },
    }, (g, [n0]) => {
      const p = cur;
      // In the last stage the slices get thinner before the smooth solid takes over
      const n = st === 3 && n0 < 36 ? Math.round(n0 + (36 - n0) * ease(clamp(t / 0.6))) : n0;
      const d = (p.hi - p.lo) / n;
      const slices = Array.from({ length: n }, (_, i) => p.slab(p.lo + i * d, p.lo + (i + 1) * d));
      const P2 = (x, y) => { const [u, r] = p.uv([x, y]); return at(p, u, r, 0); };

      // the coordinate axes of the region's plane, and the axis of rotation
      const soft = { color: "ink-soft", width: 1.3, head: 9, lift: 0 };
      g.arrow(P2(p.plane.x[0], 0), P2(p.plane.x[1], 0), soft);
      g.arrow(P2(0, p.plane.y[0]), P2(0, p.plane.y[1]), soft);
      g.label(P2(p.plane.x[1], 0), "x", { color: "ink-soft", dx: 6, dy: 14 });
      g.label(P2(0, p.plane.y[1]), "y", { color: "ink-soft", dx: 8, dy: 2 });
      for (const x of p.plane.xt) { g.particle(P2(x, 0), { r: 1.7, color: "ink-soft" }); g.label(P2(x, 0), String(x), { small: true, color: "ink-faint", dx: 0, dy: 15, align: "center" }); }
      for (const y of p.plane.yt) { g.particle(P2(0, y), { r: 1.7, color: "ink-soft" }); g.label(P2(0, y), String(y), { small: true, color: "ink-faint", dx: -7, dy: 4, align: "right" }); }
      const pad = 0.12 * p.E, ends = [Math.min(p.span[0], 0) - pad, p.span[1] + pad];
      g.line(at(p, ends[0], 0, 0), at(p, ends[1], 0, 0), { color: "accent", width: 1.8, dash: [7, 5], lift: 0.05 });
      if (p.axisTag) g.label(at(p, ends[1], 0, 0), p.axisTag, { color: "accent", dx: 8, dy: 0 });

      // the region, where it lies in the plane
      const show = st === 0 ? ease(clamp(t / 0.5)) : 1;
      face(g, p, p.pts, 0, { color: "ink-soft", alpha: 0.24 * show, lift: 0.01 });
      outline(g, p, p.pts, 0, { color: "ink", width: 2, alpha: show });

      const k = Math.floor(n0 / 2), dk = (p.hi - p.lo) / n0, one = p.slab(p.lo + k * dk, p.lo + (k + 1) * dk);
      const F = st === 1 ? 2 * PI * ease(t) : 2 * PI;
      // 1 · Radius: one thin strip and its distance from the axis
      if (st === 0) {
        const a = clamp((t - 0.4) / 0.4);
        if (a > 0) face(g, p, box(p, one).slice(0, 4), 0, { color: "accent", alpha: 0.5 * a + 0.05, lift: 0.03 });
        if (t >= 0.6) measure(g, p, one);
      }
      // 2 · Turn: the strip sweeps out one slice; its outer corner traces a circle
      if (st === 1) {
        slab(g, p, one, Math.max(F, 1e-4), "accent", 0.36);
        const [uo, qo] = box(p, one)[2];
        g.curve(Array.from({ length: 61 }, (_, i) => at(p, uo, qo, F * i / 60)), { color: "accent", width: 1.6, alpha: 0.9 });
        measure(g, p, one);
      }
      // 3 · Add up: all n slices, one after another, inside a pale outline of the solid
      let shown = 0, total = 0;
      if (st === 2) {
        sweep(g, p, p.pts, 2 * PI, { color: "ink-faint", alpha: 0.08, steps: 32 });
        const count = n * t;
        slices.forEach((s, i) => {
          const a = clamp(count - i);
          if (a <= 0) return;
          slab(g, p, s, 2 * PI, i === k ? "accent" : "rise", 0.5 * a + 0.05);
          if (a >= 1) { shown++; total += slabVolume(s); }
        });
      }
      // 4 · Limit: thinner and thinner slices, then the smooth solid
      if (st === 3) {
        const fade = clamp((t - 0.6) / 0.4);
        if (fade < 1) slices.forEach(s => slab(g, p, s, 2 * PI, "rise", 0.55 * (1 - fade) + 0.02));
        if (fade > 0) sweep(g, p, p.pts, 2 * PI, { color: "rise", alpha: 0.6 * fade, steps: 48 });
        total = slices.reduce((T, s) => T + slabVolume(s), 0);
      }

      const theta = (F / PI).toFixed(2);
      const notes = [
        `The region ${p.desc}. Take one thin strip of thickness \\(${p.d}\\), ${p.across ? "across" : "parallel to"} the axis, and measure how far it is from the axis.`,
        `Turned once around the axis (\\(\\theta = ${theta}\\pi\\)), the strip sweeps out one ${p.word}, of volume \\(\\Delta V = ${p.dV}\\).`,
        `${shown} of ${n} ${p.words}: \\(\\sum\\Delta V = ${total.toFixed(4)}\\).`,
        `${n} ${p.words}: \\(\\sum\\Delta V = ${total.toFixed(4)}\\). As \\(n \\to \\infty\\) the sum becomes the integral, \\(V = ${p.exTex} \\approx ${p.exact.toFixed(4)}\\).${p.after || ""}`
      ];
      g.note(notes[st] + (p.stretch > 1 ? ` (The picture is stretched ${p.stretch} times along the axis, so that the shape is easier to see; the numbers are not.)` : ""));
      const spans = [
        p.across ? "a strip and its radius" : "a strip, its radius and height",
        `the strip sweeps out one ${p.word}`,
        `add up \\(n\\) ${p.words}`,
        "let \\(n \\to \\infty\\): the integral"
      ];
      items.forEach((li, i) => rich(li.querySelector("span"), spans[i]));
      build(p);
    });

    // ---- the controls: Play, One step, Back, Start over, Show all ----
    function sync() {
      items.forEach((li, i) => li.classList.toggle("on", i === st));
      playBtn.textContent = run === "play" ? "❚❚ Pause" : st === 3 && t >= 1 ? "↺ Play again" : "▶ Play";
      $("rev-count").textContent = `Stage ${st + 1} of 4`;
      $("rev-back").disabled = st === 0;
      $("rev-step").disabled = st === 3 && t >= 1;
      $("rev-all").disabled = st === 3 && t >= 1;
      invalidate();
    }
    function tick(now) {
      if (!run) return;
      const dt = Math.min(0.05, (now - prev) / 1000);
      prev = now;
      if (t < 1) t = reduced ? 1 : Math.min(1, t + dt / DUR[st]);
      else if (run === "play" && st < 3) { hold += dt; if (hold > 0.7 || reduced) { st++; t = 0; hold = 0; } }
      else run = null;
      sync();
      if (run) requestAnimationFrame(tick);
    }
    const go = mode => { run = mode; hold = 0; prev = performance.now(); sync(); requestAnimationFrame(tick); };
    playBtn.addEventListener("click", () => {
      if (run === "play") { run = null; sync(); return; }
      if (st === 3 && t >= 1) { st = 0; t = 0; }
      go("play");
    });
    $("rev-step").addEventListener("click", () => {
      run = null;
      if (t < 1) { t = 1; sync(); return; }
      if (st < 3) { st++; t = 0; go("step"); }
    });
    $("rev-back").addEventListener("click", () => { run = null; st = Math.max(0, st - 1); t = 1; sync(); });
    $("rev-reset").addEventListener("click", () => { st = 0; t = 0; go("step"); });
    $("rev-all").addEventListener("click", () => { run = null; st = 3; t = 1; sync(); });
    items.forEach((li, i) => li.querySelector("button").addEventListener("click", () => { st = i; t = 0; go("step"); }));
    nIn.addEventListener("input", () => { if (st < 2) { st = 2; t = 1; run = null; } sync(); });
    document.querySelector("#rev-pre button").setAttribute("aria-pressed", "true");
    t = 1;
    sync();
  })();

  // ======== Figure 2: arc length, in four stages with its integral ========
  (() => {
    const { steps, hot, ease, clamp, line } = window.Lesson;
    const canvas = $("demo-arc-canvas"), nIn = $("arc-n");
    // P(t): the curve; t runs over [a, b] and is x (or y, for the quartic). D(v): TeX for sqrt(1 + slope^2)
    const pre = {
      wave: { P: t => [t, 2 + Math.sin(t)], a: 0.6, b: 7.2, box: [0, 7.8, 0, 3.4], step: [1, 1], v: "x",
              curve: "y = 2 + \\sin x", D: v => `\\sqrt{1 + \\cos^2 ${v}}`, lim: "_{0.6}^{7.2}" },
      lncos: { P: t => [t, Math.log(Math.cos(t))], a: 0, b: PI / 3, box: [-0.05, 1.15, -0.8, 0.1], step: [0.25, 0.25], v: "x",
               curve: "y = \\ln\\cos x", D: v => `\\sqrt{1 + \\tan^2 ${v}}`, lim: "_0^{\\pi/3}", tex: "\\ln(2 + \\sqrt3)" },
      quart: { P: t => [t ** 4 / 8 + 1 / (4 * t * t), t], a: 1, b: 2, box: [0, 2.2, 0.9, 2.1], step: [0.5, 0.25], v: "y",
               curve: "x = \\tfrac{y^4}{8} + \\tfrac{1}{4y^2}", D: v => `\\sqrt{1 + \\big(\\tfrac{{${v}}^3}{2} - \\tfrac{1}{2{${v}}^3}\\big)^2}`, lim: "_1^2", tex: "\\tfrac{33}{16}" },
    };
    const polyLen = (p, n) => {
      let L = 0, [x0, y0] = p.P(p.a);
      for (let i = 1; i <= n; i++) { const [x1, y1] = p.P(p.a + (p.b - p.a) * i / n); L += Math.hypot(x1 - x0, y1 - y0); x0 = x1; y0 = y1; }
      return L;
    };
    for (const k in pre) pre[k].exact = polyLen(pre[k], 20000);
    let cur = pre.wave;
    // the point between t0 and t1 where the curve runs parallel to the chord (mean value theorem)
    const parallel = (p, t0, t1) => {
      const [x0, y0] = p.P(t0), [x1, y1] = p.P(t1), cx = x1 - x0, cy = y1 - y0;
      let best = t0, err = Infinity;
      for (let i = 1; i < 200; i++) {
        const t = t0 + (t1 - t0) * i / 200, h = (t1 - t0) * 1e-4, [a, b] = p.P(t - h), [c, d] = p.P(t + h);
        const e = Math.abs((c - a) * cy - (d - b) * cx) / Math.hypot(c - a, d - b);
        if (e < err) { err = e; best = t; }
      }
      return best;
    };
    const fig = $("demo-arc");
    const S = steps(fig, { names: ["Chord", "Slope", "Add up", "Limit"], dur: [2.4, 2.6, 3.2, 3.4], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), n0 = +nIn.value, p = cur, { st, t } = S;
      const n = st === 3 && n0 < 60 ? Math.round(n0 + (60 - n0) * ease(clamp(t / 0.7))) : n0;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], p.box, "x", p.step);
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(p.P, p.a, p.b, 400));
      const k = Math.floor(n0 / 2), d0 = (p.b - p.a) / n0, t0 = p.a + k * d0, t1 = t0 + d0;
      const [x0, y0] = p.P(t0), [x1, y1] = p.P(t1);
      const dotAt = (x, y, col, r = 3.5) => { c.fillStyle = col; c.beginPath(); c.arc(v.X(x), v.Y(y), r, 0, 2 * PI); c.fill(); };
      c.font = "italic 15px 'Source Serif 4', serif";
      // 1 · Chord: one piece of the curve, replaced by the straight segment across it
      if (st <= 1) {
        const a = st === 0 ? ease(clamp(t / 0.6)) : 1;
        c.globalAlpha = a;
        c.strokeStyle = C.accent; c.lineWidth = 1.2; c.setLineDash([4, 4]);
        line(c, v.X(x0), v.Y(y0), v.X(x1), v.Y(y0)); line(c, v.X(x1), v.Y(y0), v.X(x1), v.Y(y1));
        c.setLineDash([]); c.lineWidth = 2.6; line(c, v.X(x0), v.Y(y0), v.X(x1), v.Y(y1));
        dotAt(x0, y0, C.accent); dotAt(x1, y1, C.accent);
        c.fillStyle = C.accent;
        mtext(c, "\\Delta x", (v.X(x0) + v.X(x1)) / 2, v.Y(y0) + (y1 >= y0 ? 18 : -8), c.fillStyle, "center", 15);
        mtext(c, "\\Delta y", v.X(x1) + 6, (v.Y(y0) + v.Y(y1)) / 2 + 5, c.fillStyle, "left", 15);
        mtext(c, "\\Delta s", (v.X(x0) + v.X(x1)) / 2 - 14, (v.Y(y0) + v.Y(y1)) / 2 - 8, c.fillStyle, "center", 15);
        c.globalAlpha = 1;
      }
      // 2 · Slope: somewhere in between, the tangent is parallel to the chord
      let ts = null;
      if (st === 1) {
        ts = parallel(p, t0, t1);
        const [xs, ys] = p.P(ts), a = ease(t), dx = (x1 - x0) * 0.75 * a, dy = (y1 - y0) * 0.75 * a;
        c.strokeStyle = C.accent; c.lineWidth = 1.6; c.setLineDash([7, 5]);
        line(c, v.X(xs - dx), v.Y(ys - dy), v.X(xs + dx), v.Y(ys + dy)); c.setLineDash([]);
        dotAt(xs, ys, C.accent, 4.5);
        mtext(c, `${p.v}^*`, v.X(xs) + 6, v.Y(ys) + 18, C.accent, "left", 15);
      }
      // 3 · Add up / 4 · Limit: the polygon of n chords
      let shown = 0, L = 0;
      if (st >= 2) {
        const pts = Array.from({ length: n + 1 }, (_, i) => p.P(p.a + (p.b - p.a) * i / n));
        const count = st === 2 ? n * t : n, fade = st === 3 ? clamp((t - 0.7) / 0.3) : 0;
        for (let i = 0; i < n; i++) {
          const a = clamp(count - i);
          if (a <= 0) break;
          const [ax, ay] = pts[i], [bx, by] = pts[i + 1];
          c.globalAlpha = a * (1 - 0.6 * fade);
          c.strokeStyle = st === 2 && i === k ? C.accent : C.rise; c.lineWidth = 2.2;
          line(c, v.X(ax), v.Y(ay), v.X(ax + (bx - ax) * a), v.Y(ay + (by - ay) * a));
          if (n <= 40) dotAt(ax, ay, C.rise, 3);
          if (a >= 1) { shown++; L += Math.hypot(bx - ax, by - ay); }
        }
        c.globalAlpha = 1;
        if (count >= n && n <= 40) dotAt(...pts[n], C.rise, 3);
      }

      $("arc-n-out").textContent = n0;
      const V0 = p.v, dV = `\\Delta ${V0}`, exact = `${p.tex ? p.tex + " \\approx " : ""}${p.exact.toFixed(5)}`;
      const notes = [
        `Replace one piece of \\(${p.curve}\\) by the straight chord across it. By Pythagoras the chord has length \\(\\Delta s = \\sqrt{\\Delta x^2 + \\Delta y^2}\\).`,
        `Factor out \\(${dV}\\): \\(\\Delta s = \\sqrt{1 + (\\Delta ${V0 === "y" ? "x" : "y"}/${dV})^2}\\,${dV}\\). By the mean value theorem that ratio is the slope of the curve at some \\(${V0}^*\\) in between: the dashed tangent is parallel to the chord.`,
        `${shown} of ${n} chords: polygon length \\(${L.toFixed(5)}\\).`,
        `${n} chords: \\(${L.toFixed(5)}\\); as \\(n \\to \\infty\\) the polygon becomes the curve, and the arc length is \\(${exact}\\). The polygon is always a little shorter: a chord is the shortest path between its endpoints.${p.tex ? "" : " (This integral has no elementary antiderivative; the value is numerical.)"}`
      ];
      rich($("arc-note"), notes[st]);
      S.labels(["one chord and its length", "the slope in between", "add up \\(n\\) chords", "let \\(n \\to \\infty\\): the integral"]);
      const piece = (vv, fresh) => (fresh ? hot : x => x)(`\\underbrace{${p.D(vv)}\\,${dV}}_{\\Delta s}`);
      S.formula([
        `${hot("\\underbrace{\\Delta s = \\sqrt{\\Delta x^2 + \\Delta y^2}}_{\\text{Pythagoras}}")}`,
        `\\Delta s = \\sqrt{1 + \\Big(\\frac{\\Delta ${V0 === "y" ? "x" : "y"}}{${dV}}\\Big)^2}\\,${dV} = ${piece(`${V0}^*`, true)}`,
        `L \\approx ${hot("\\underbrace{\\sum_{i=1}^{n}}_{\\text{add up } n}")} ${piece(`${V0}_i^*`, false)}`,
        `L = ${hot(`\\underbrace{\\int${p.lim}}_{n \\to \\infty}`)} ${p.D(V0)}\\,${hot(`d${V0}`)} ${hot(`${p.tex ? "= " + p.tex + " " : ""}\\approx ${p.exact.toFixed(3)}`)}`
      ][st]);
    });
    nIn.addEventListener("input", () => { if (S.st < 2) { S.st = 2; S.t = 1; } S.settle(); });
    $("arc-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-c]"); if (!b) return;
      cur = pre[b.dataset.c];
      $("arc-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      S.settle();
    });
    $("arc-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.sync();
  })();
})();

// Gabriel's horn: lengthen it and watch the volume level off while the surface area keeps growing
(() => {
  const { $, C, fit, axes, line, path, dot, view, mtext } = window.Lesson;
  const { stage } = window.Space;
  const PI = Math.PI, MAX = 16, K = 0.3;              // K: lengths along the axis are drawn at this scale
  const volume = b => PI * (1 - 1 / b);
  const area = b => {                                 // Simpson's rule in u = ln x
    const n = 80, h = Math.log(b) / n, f = u => Math.sqrt(1 + Math.exp(-4 * u));
    let s = f(0) + f(n * h);
    for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * f(i * h);
    return 2 * PI * s * h / 3;
  };
  const at = (x, phi) => [Math.cos(phi) / x, (x - 1) * K - 2.25, Math.sin(phi) / x];   // the horn lies along the screen
  const circle = x => Array.from({ length: 49 }, (_, i) => at(x, 2 * PI * i / 48));

  const chart = view($("demo-horn-plot"), () => {
    const { c, w, h } = fit($("demo-horn-plot")), b = +$("horn-b").value;
    c.clearRect(0, 0, w, h);
    const v = axes(c, [38, 14, w - 52, h - 44], [0, MAX, 0, 20], "b", [2, 5]);
    const xs = Array.from({ length: 200 }, (_, i) => 1 + (MAX - 1) * i / 199);
    const curve = (f, col) => {
      c.strokeStyle = col; c.lineWidth = 1.4; c.globalAlpha = 0.3; path(c, v, xs.map(x => [x, f(x)])); c.globalAlpha = 1;
      c.lineWidth = 2.6; path(c, v, [...xs.filter(x => x < b), b].map(x => [x, f(x)]));
      dot(c, v.X(b), v.Y(f(b)), col);
    };
    c.strokeStyle = C.flat; c.lineWidth = 1.2; c.setLineDash([6, 5]); line(c, v.X(0), v.Y(PI), v.X(MAX), v.Y(PI)); c.setLineDash([]);
    mtext(c, "\\pi", v.X(MAX) - 4, v.Y(PI) - 9, C.flat, "right", 15);
    curve(volume, C.rise);
    curve(area, C.accent);
    mtext(c, "S(b)", v.X(12), v.Y(area(12)) - 9, C.accent, "right", 15);
    mtext(c, "V(b)", v.X(12), v.Y(volume(12)) + 18, C.rise, "right", 15);
  });

  stage("demo-horn", {
    inputs: ["horn-b"], az: 24, el: 16, extent: 2.3, note: "horn-note", play: { sweep: "horn-b", seconds: 10, hold: 1.5 }
  }, (g, [b]) => {
    // the rest of the horn, faintly, so there is always more to come
    for (const phi of [0, PI / 2, PI, 3 * PI / 2]) {
      g.curve(Array.from({ length: 40 }, (_, i) => at(b * Math.pow(MAX / b, i / 39), phi)), { color: "ink-faint", width: 1, dash: [3, 4] });
    }
    g.curve([at(1, 0).map((v, i) => (i === 1 ? v : 0)), [0, (MAX - 1) * K - 2.25 + 0.3, 0]], { color: "ink-soft", width: 1 });
    g.surface((u, phi) => at(Math.pow(b, u), phi), [0, 1], [0, 2 * PI], { nu: 34, nv: 30, color: "rise", alpha: 0.82, mesh: [8, 8] });
    g.curve(circle(1), { color: "ink", width: 1.6 });
    g.curve(circle(b), { color: "accent", width: 2.4, lift: 0.05 });
    g.label(at(1, PI / 2), "x = 1,\\; r = 1", { color: "ink", dx: 0, dy: -10, align: "center" });
    g.label(at(b, PI / 2), `x = ${b.toFixed(1)},\\; r = ${(1 / b).toFixed(2)}`, { color: "accent", dx: 0, dy: -14, align: "center" });
    g.note(`Cut off at \\(x = b = ${b.toFixed(1)}\\): volume \\(\\pi\\big(1 - \\tfrac1b\\big) = ${volume(b).toFixed(2)}\\), never more than \\(\\pi\\). Area \\(S(b) = ${area(b).toFixed(1)}\\), always more than \\(2\\pi\\ln b\\), so it passes every number: at \\(b = 10^7\\) it is over 100.`);
    chart();
  });
})();
