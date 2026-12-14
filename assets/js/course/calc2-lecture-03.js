// Calculus II, Lecture 3: completing the square as a picture; the midpoint rule. Both play in stages.
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const serif = px => `italic ${px}px 'Source Serif 4', serif`;

  // ======== Figure 1: completing the square ========
  (() => {
    const canvas = $("demo-square-canvas"), xIn = $("square-x"), aIn = $("square-a");
    const S = steps($("demo-square"), { names: ["Square and strip", "Cut", "Move", "Complete"], dur: [1.6, 1.6, 2.2, 1.8], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), x = +xIn.value, a = +aIn.value, hlf = a / 2, { st, t } = S;
      c.clearRect(0, 0, w, h);
      const s = Math.min((h - 46) / (x + a), (w - 80) / (x + a)), ox = Math.max(40, (w - (x + a) * s) / 2), oy = 26;
      const R = (X, Y, W, H, fill, alpha, dash) => {
        c.fillStyle = fill; c.globalAlpha *= alpha; c.fillRect(ox + X * s, oy + Y * s, W * s, H * s); c.globalAlpha /= alpha;
        c.strokeStyle = dash ? C.accent : C.card; c.lineWidth = 2; if (dash) c.setLineDash([5, 4]);
        c.strokeRect(ox + X * s, oy + Y * s, W * s, H * s); c.setLineDash([]);
      };
      const text = (str, X, Y, col = C.ink, px = 16) => mtext(c, str, ox + X * s, oy + Y * s + px / 3, col, "center", px);
      R(0, 0, x, x, C["ink-soft"], 0.45);
      text("x^2", x / 2, x / 2, C.ink, 20);
      text("x", x / 2, -14 / s, C["ink-soft"]);
      // the strip: one piece of width a, then cut into two halves of width a/2
      const e = st === 2 ? ease(t) : st > 2 ? 1 : 0;
      if (st === 0) {
        c.globalAlpha = ease(clamp(t / 0.6)); R(0, x, x, a, C.rise, 0.55); c.globalAlpha = 1;
        text("ax", x / 2, x + a / 2, C.ink, 17);
        text("a", -14 / s, x + a / 2, C["ink-soft"]);
      } else {
        R(0, x, x, hlf, C.rise, 0.55);
        const from = [0, x + hlf, x, hlf], to = [x, 0, hlf, x], m = from.map((f0, i) => f0 + (to[i] - f0) * e);
        R(m[0], m[1], m[2], m[3], C.rise, 0.55);
        if (st === 1) {      // the cut, drawn across the strip
          c.strokeStyle = C.accent; c.lineWidth = 2; c.setLineDash([6, 4]);
          line(c, ox, oy + (x + hlf) * s, ox + x * s * ease(t), oy + (x + hlf) * s); c.setLineDash([]);
        }
        text("\\tfrac a2", -20 / s, x + hlf / 2, C["ink-soft"], 14);
        text("\\tfrac a2 x", x / 2, x + hlf / 2, C.ink, 14);
        if (e < 0.05 || e > 0.95) text("\\tfrac a2 x", m[0] + m[2] / 2, m[1] + m[3] / 2, C.ink, 14);
        if (e > 0.95) text("\\tfrac a2", x + hlf / 2, -14 / s, C["ink-soft"], 14);
      }
      // the missing corner, and the big square around everything
      if (st === 3) {
        const q = ease(clamp(t / 0.7));
        c.globalAlpha = q; R(x, x, hlf, hlf, C.accent, 0.25, true); c.globalAlpha = 1;
        if (q > 0.5 && hlf * s > 34) text("\\left(\\tfrac a2\\right)^2", x + hlf / 2, x + hlf / 2, C.accent, 12);
        c.globalAlpha = clamp((t - 0.5) / 0.5); c.strokeStyle = C.ink; c.lineWidth = 1.5;
        c.strokeRect(ox - 4, oy - 4, (x + hlf) * s + 8, (x + hlf) * s + 8); c.globalAlpha = 1;
      }
      $("square-x-out").textContent = x.toFixed(2); $("square-a-out").textContent = a.toFixed(2);
      const v = n => n.toFixed(2);
      rich($("square-note"), [
        `A square of side \\(x\\) and a strip of width \\(a\\) along it: area \\(x^2 + ax = ${v(x * x)} + ${v(a * x)} = ${v(x * x + a * x)}\\).`,
        `Cut the strip lengthwise into two halves, each of area \\(\\tfrac a2 x = ${v(hlf * x)}\\).`,
        "Move one half to the side of the square. The area has not changed, but the shape is now almost a square of side \\(x + \\tfrac a2\\).",
        `Only a corner of side \\(\\tfrac a2\\) is missing. So \\(x^2 + ax = \\big(x + \\tfrac a2\\big)^2 - \\big(\\tfrac a2\\big)^2\\): here \\(${v((x + hlf) ** 2)} - ${v(hlf * hlf)} = ${v((x + hlf) ** 2 - hlf * hlf)}\\).`
      ][st]);
      S.labels(["\\(x^2 + ax\\)", "two halves of width \\(\\tfrac a2\\)", "one half moves to the side", "fill the corner, then take it away"]);
      S.formula([
        `${hot("\\underbrace{x^2}_{\\text{square}}")} + ${hot("\\underbrace{ax}_{\\text{strip}}")}`,
        `x^2 + ax = x^2 + ${hot("\\underbrace{\\tfrac a2 x}_{\\text{half}}")} + ${hot("\\underbrace{\\tfrac a2 x}_{\\text{half}}")}`,
        `x^2 + \\tfrac a2 x + \\tfrac a2 x = ${hot("\\underbrace{\\big(x + \\tfrac a2\\big)^2}_{\\text{almost}}")} - \\text{a corner}`,
        `x^2 + ax = \\big(x + \\tfrac a2\\big)^2 - ${hot("\\underbrace{\\big(\\tfrac a2\\big)^2}_{\\text{the corner}}")}`
      ][st]);
    });
    [xIn, aIn].forEach(el => el.addEventListener("input", () => S.settle()));
    S.sync();
  })();

  // ======== Figure 2: the midpoint rule ========
  (() => {
    const canvas = $("demo-mid-canvas"), nIn = $("mid-n");
    const simpson = (f, a, b, n = 2000) => {
      const hh = (b - a) / n; let s = f(a) + f(b);
      for (let i = 1; i < n; i++) s += f(a + i * hh) * (i % 2 ? 4 : 2);
      return s * hh / 3;
    };
    const pre = {
      ln: { f: x => Math.log(x) / (x + 1), a: 1, b: 2, box: [0.9, 2.1, 0, 0.28], step: [0.2, 0.05], tex: "\\int_1^2 \\tfrac{\\ln x}{x + 1}\\,dx" },
      sq: { f: x => x * x + 1, a: 0, b: 4, box: [-0.2, 4.2, 0, 18], step: [1, 4], tex: "\\int_0^4 (x^2 + 1)\\,dx" },
      wave: { f: x => 2 + Math.sin(2 * x), a: 0, b: 4, box: [-0.2, 4.2, 0, 3.4], step: [1, 1], tex: "\\int_0^4 (2 + \\sin 2x)\\,dx" },
    };
    for (const k in pre) pre[k].exact = simpson(pre[k].f, pre[k].a, pre[k].b);
    let cur = pre.ln;
    const Mn = (p, n) => { const d = (p.b - p.a) / n; let M = 0; for (let i = 0; i < n; i++) M += p.f(p.a + (i + 0.5) * d) * d; return M; };
    const sci = e => { const [m, x] = e.toExponential(2).split("e"); return `${m}\\times 10^{${+x}}`; };
    const S = steps($("demo-mid"), { names: ["Divide", "One rectangle", "Add up", "Double n"], dur: [2, 2.4, 3, 4.5], formula: true, redraw: () => redraw() });

    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), n0 = +nIn.value, p = cur, { f, a, b } = p, { st, t } = S;
      // in the last stage n doubles twice: n, 2n, 4n
      const level = st === 3 ? Math.min(2, Math.floor(t * 3)) : 0, n = n0 * 2 ** level, dx = (b - a) / n;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], p.box, "x", p.step);
      const k = Math.floor(n0 / 2), l = a + k * dx, m = l + dx / 2;
      const rect = (lx, y, fill, alpha, stroke) => {
        c.fillStyle = fill; c.globalAlpha = alpha; c.fillRect(v.X(lx), v.Y(y), v.X(lx + dx) - v.X(lx), v.Y(0) - v.Y(y)); c.globalAlpha = 1;
        if (stroke) { c.strokeStyle = stroke; c.lineWidth = 1; c.strokeRect(v.X(lx), v.Y(y), v.X(lx + dx) - v.X(lx), v.Y(0) - v.Y(y)); }
      };
      let M = 0, shown = 0;
      // 1 · Divide: the pieces of [a, b] and their midpoints
      if (st === 0) {
        const q = ease(t);
        c.strokeStyle = C.accent; c.lineWidth = 1.4;
        for (let i = 0; i <= n; i++) { const x = a + i * dx; if (i / n <= q + 1e-9) line(c, v.X(x), v.Y(0) - 7, v.X(x), v.Y(0) + 7); }
        for (let i = 0; i < n; i++) if ((i + 0.5) / n <= q) {
          const xm = a + (i + 0.5) * dx; dot(c, v.X(xm), v.Y(0), 3.5, C.accent);
          c.setLineDash([3, 4]); c.strokeStyle = C["ink-faint"]; line(c, v.X(xm), v.Y(0), v.X(xm), v.Y(f(xm))); c.setLineDash([]); c.strokeStyle = C.accent;
        }
        c.font = serif(14); c.fillStyle = C.accent; c.textAlign = "center";
        mtext(c, "\\Delta x", (v.X(l) + v.X(l + dx)) / 2, v.Y(0) - 12, C.accent, "center", 15);
      }
      // 2 · One rectangle: height f at the midpoint; what it adds and what it misses nearly cancel
      if (st === 1) {
        const y = f(m) * ease(clamp(t / 0.5));
        rect(l, y, C.accent, 0.22, C.accent);
        if (t > 0.5) {
          const q = clamp((t - 0.5) / 0.4), xs = sample(x => x, l, l + dx, 40);
          c.globalAlpha = 0.6 * q;
          // above the curve: what the rectangle adds; below it: what the rectangle misses
          for (const [col, sel] of [[C.fall, (yy, ff) => yy > ff], [C.rise, (yy, ff) => yy < ff]]) {
            c.beginPath(); c.moveTo(v.X(l), v.Y(f(m)));
            xs.forEach(x => c.lineTo(v.X(x), v.Y(sel(f(m), f(x)) ? f(x) : f(m))));
            c.lineTo(v.X(l + dx), v.Y(f(m))); c.closePath(); c.fillStyle = col; c.fill();
          }
          c.globalAlpha = 1;
        }
        dot(c, v.X(m), v.Y(y), 4, C.accent);
        c.font = serif(14); c.fillStyle = C.accent; c.textAlign = "left";
        mtext(c, "f(\\bar x_i)", v.X(l + dx) + 6, v.Y(f(m) / 2), C.accent, "left", 15);
      }
      // 3 · Add up, 4 · Double n: all the rectangles
      if (st >= 2) {
        const count = st === 2 ? n * t : n;
        for (let i = 0; i < n; i++) {
          const q = clamp(count - i);
          if (q <= 0) break;
          const li = a + i * dx, y = f(li + dx / 2) * ease(q);
          rect(li, y, st === 2 && i === k ? C.accent : C.rise, st === 2 && i === k ? 0.32 : 0.25, C.rise);
          if (n <= 16) dot(c, v.X(li + dx / 2), v.Y(y), 3, C.accent);
          if (q >= 1) { shown++; M += f(li + dx / 2) * dx; }
        }
      }
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(x => [x, f(x)], p.box[0] + 0.05, p.box[1] - 0.05));

      $("mid-n-out").textContent = n0;
      const E = nn => p.exact - Mn(p, nn);
      const table = [0, 1, 2].filter(j => j <= level).map(j => `\\(n = ${n0 * 2 ** j}\\): error \\(${sci(E(n0 * 2 ** j))}\\)`).join("; ");
      rich($("mid-note"), [
        `Cut \\([${a}, ${b}]\\) into \\(n = ${n0}\\) pieces of width \\(\\Delta x = ${(dx).toFixed(3)}\\), and mark the middle \\(\\bar x_i\\) of each.`,
        "Build a rectangle on one piece, as tall as \\(f\\) at its midpoint. Where the curve is below the top of the rectangle, the rectangle counts too much (red); where it is above, too little (blue). The two slivers nearly cancel.",
        `${shown} of ${n} rectangles: \\(${M.toFixed(6)}\\); exact \\(${p.exact.toFixed(6)}\\).`,
        `${table}.${level ? ` Each doubling divides the error by about \\(${(E(n0 * 2 ** (level - 1)) / E(n0 * 2 ** level)).toFixed(2)}\\), close to 4, because the error bound \\(\\frac{K(b - a)^3}{24n^2}\\) has \\(n^2\\) below.` : ""}`
      ][st]);
      S.labels(["\\(n\\) pieces and their midpoints", "height \\(f(\\bar x_i)\\), width \\(\\Delta x\\)", "add up the \\(n\\) rectangles", "double \\(n\\): the error falls by 4"]);
      S.formula([
        `${hot("\\underbrace{\\Delta x = \\tfrac{b - a}{n}}_{\\text{width}}")}\\qquad ${hot("\\underbrace{\\bar x_i = \\tfrac12(x_{i-1} + x_i)}_{\\text{midpoint}}")}`,
        `\\text{area} = ${hot("\\underbrace{f(\\bar x_i)}_{\\text{height}}")}\\;${hot("\\underbrace{\\Delta x}_{\\text{width}}")}`,
        `M_n = ${hot("\\underbrace{\\sum_{i=1}^{n}}_{\\text{add up } n}")} f(\\bar x_i)\\,\\Delta x ${hot(`\\approx ${M.toFixed(5)}`)}`,
        `\\Big|${p.tex} - M_n\\Big| \\le ${hot("\\underbrace{\\frac{K(b - a)^3}{24\\,n^2}}_{n \\to 2n:\\ \\div 4}")}`
      ][st]);
    });
    nIn.addEventListener("input", () => { if (S.st < 2) { S.st = 2; S.t = 1; } S.settle(); });
    $("mid-pre").addEventListener("click", e => {
      const btn = e.target.closest("button[data-f]"); if (!btn) return;
      cur = pre[btn.dataset.f];
      $("mid-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === btn));
      S.settle();
    });
    $("mid-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.sync();
  })();
})();
