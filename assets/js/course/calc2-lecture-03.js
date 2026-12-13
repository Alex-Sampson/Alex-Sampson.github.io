// Calculus II, Lecture 3: completing the square as a picture; the midpoint rule
(() => {
  const { $, C, reduced, fit, axes, line, dot, path, register, view, rich } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));

  // ======== Figure 1: completing the square ========
  (() => {
    const canvas = $("demo-square-canvas"), xIn = $("square-x"), aIn = $("square-a"), move = $("square-move");
    let p = 0, target = 0;
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), x = +xIn.value, a = +aIn.value, hlf = a / 2;
      c.clearRect(0, 0, w, h);
      const s = Math.min((h - 40) / (x + a), (w * 0.5) / (x + a)), ox = 40, oy = 20;
      const R = (X, Y, W, H, fill, alpha) => {
        c.fillStyle = fill; c.globalAlpha = alpha; c.fillRect(ox + X * s, oy + Y * s, W * s, H * s); c.globalAlpha = 1;
        c.strokeStyle = C.card; c.lineWidth = 2; c.strokeRect(ox + X * s, oy + Y * s, W * s, H * s);
      };
      const ease = q => q * q * (3 - 2 * q), e = ease(p);
      R(0, 0, x, x, C["ink-soft"], 0.45);                                   // x^2
      R(0, x, x, hlf, C.rise, 0.55);                                        // the half that stays
      const from = [0, x + hlf, x, hlf], to = [x, 0, hlf, x];               // the half that moves
      const m = from.map((f0, i) => f0 + (to[i] - f0) * e);
      R(m[0], m[1], m[2], m[3], C.rise, 0.55);
      if (p > 0.6) {                                                        // the missing corner, faded in
        c.globalAlpha = (p - 0.6) / 0.4;
        c.strokeStyle = C.accent; c.lineWidth = 2; c.setLineDash([4, 4]);
        c.strokeRect(ox + x * s, oy + x * s, hlf * s, hlf * s);
        c.fillStyle = C.accent; c.globalAlpha *= 0.25; c.fillRect(ox + x * s, oy + x * s, hlf * s, hlf * s);
        c.setLineDash([]); c.globalAlpha = 1;
      }
      c.font = "13px 'IBM Plex Sans', sans-serif"; c.textAlign = "center"; c.fillStyle = C.ink;
      c.fillText("x²", ox + x * s / 2, oy + x * s / 2 + 4);
      // the algebra, to the right of the picture
      const tx = ox + (x + a) * s + 40;
      c.textAlign = "left"; c.fillStyle = C["ink-soft"];
      const lines = [`x² + ax = ${(x * x).toFixed(2)} + ${(a * x).toFixed(2)} = ${(x * x + a * x).toFixed(2)}`,
                     `(x + a/2)² = ${((x + hlf) ** 2).toFixed(2)}`,
                     `(a/2)² = ${(hlf * hlf).toFixed(2)}`,
                     `(x + a/2)² − (a/2)² = ${((x + hlf) ** 2 - hlf * hlf).toFixed(2)}`];
      lines.forEach((t, i) => c.fillText(t, tx, oy + 20 + i * 24));
      $("square-x-out").textContent = x.toFixed(2); $("square-a-out").textContent = a.toFixed(2);
      rich($("square-note"), p < 1 ? "the strip \\(ax\\) is cut into two halves of width \\(\\tfrac a2\\)"
        : `moved: a square of side \\(x + \\tfrac a2\\) with a corner of area \\(\\big(\\tfrac a2\\big)^2 = ${(hlf * hlf).toFixed(3)}\\) missing`);
      move.textContent = p >= 1 ? "Put it back" : "Move half the strip";
    });
    [xIn, aIn].forEach(el => el.addEventListener("input", redraw));
    move.addEventListener("click", () => { target = target ? 0 : 1; if (reduced) { p = target; redraw(); } });
    register(canvas, dt => {
      if (p === target) return;
      p = target > p ? Math.min(1, p + dt / 1.6) : Math.max(0, p - dt / 1.6);
      redraw();
    });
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
      ln: { f: x => Math.log(x) / (x + 1), a: 1, b: 2, box: [0.9, 2.1, 0, 0.28], step: [0.2, 0.05] },
      sq: { f: x => x * x + 1, a: 0, b: 4, box: [-0.2, 4.2, 0, 18], step: [1, 4] },
      wave: { f: x => 2 + Math.sin(2 * x), a: 0, b: 4, box: [-0.2, 4.2, 0, 3.4], step: [1, 1] },
    };
    for (const k in pre) pre[k].exact = simpson(pre[k].f, pre[k].a, pre[k].b);
    let cur = pre.ln;
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), n = +nIn.value, { f, a, b } = cur, dx = (b - a) / n;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], cur.box, "x", cur.step);
      let M = 0;
      for (let i = 0; i < n; i++) {
        const l = a + i * dx, m = l + dx / 2, y = f(m); M += y * dx;
        c.fillStyle = C.rise; c.globalAlpha = 0.25; c.fillRect(v.X(l), v.Y(y), v.X(l + dx) - v.X(l), v.Y(0) - v.Y(y)); c.globalAlpha = 1;
        c.strokeStyle = C.rise; c.lineWidth = 1; c.strokeRect(v.X(l), v.Y(y), v.X(l + dx) - v.X(l), v.Y(0) - v.Y(y));
        if (n <= 16) dot(c, v.X(m), v.Y(y), 3.5, C.accent);
      }
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(x => [x, f(x)], cur.box[0] + 0.05, cur.box[1] - 0.05));
      $("mid-n-out").textContent = n;
      const err = cur.exact - M;
      rich($("mid-note"), `\\(M_{${n}} = ${M.toFixed(6)}\\), exact \\(${cur.exact.toFixed(6)}\\), error \\(${err.toExponential(2).replace("e", "\\times 10^{") + "}"}\\)`);
    });
    nIn.addEventListener("input", redraw);
    $("mid-pre").addEventListener("click", e => {
      const btn = e.target.closest("button[data-f]"); if (!btn) return;
      cur = pre[btn.dataset.f];
      $("mid-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === btn));
      redraw();
    });
    $("mid-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();
})();
