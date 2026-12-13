// Lecture 2: level curves of an exact equation, and the Bernoulli substitution
(() => {
  const { $, C, reduced, tex, rich, fit, axes, line, dot, path, register, view } = window.Lesson;
  function arrow(c, x, y, dx, dy, color) {
    const a = Math.atan2(dy, dx), x1 = x + dx, y1 = y + dy;
    c.strokeStyle = color; c.lineWidth = 2.5; line(c, x, y, x1, y1);
    line(c, x1, y1, x1 - 9 * Math.cos(a - 0.45), y1 - 9 * Math.sin(a - 0.45));
    line(c, x1, y1, x1 - 9 * Math.cos(a + 0.45), y1 - 9 * Math.sin(a + 0.45));
  }

  // ======== Figure 1: level curves ========
  (() => {
    const canvas = $("demo-levels-canvas");
    const sh = Math.sinh, ch = Math.cosh;
    const fns = {
      a: { psi: (x, y) => x * x + x * y * y, grad: (x, y) => [2 * x + y * y, 2 * x * y], box: [-3, 3, -3, 3], start: [1, 1.2], levels: [-2, -1, -0.3, 0, 0.3, 1, 2, 3, 5, 8, 12] },
      b: { psi: (x, y) => x * x * Math.cos(y) + x - y, grad: (x, y) => [2 * x * Math.cos(y) + 1, -x * x * Math.sin(y) - 1], box: [-3, 3, -3, 3], start: [1.5, 0.5], levels: [-6, -4, -2, -1, 0, 1, 2, 3, 5, 8] },
      c: { psi: (x, y) => Math.cos(y) * sh(x) ** 2, grad: (x, y) => [2 * sh(x) * ch(x) * Math.cos(y), -(sh(x) ** 2) * Math.sin(y)], box: [-2.5, 2.5, -3, 3], start: [1.2, 0.6], levels: [-6, -3, -1.2, -0.3, 0.3, 1.2, 3, 6] }
    };
    let f = fns.a, pts = [], s = 0, playing = !reduced, base = null, v, W = 0, H = 0;

    // follow the level curve: step along the tangent, then nudge back onto the level
    function trace(x, y, dir, level) {
      const out = [[x, y]], ds = 0.02, [a, b, lo, hi] = f.box;
      const tan = (x, y) => { const [m, n] = f.grad(x, y), r = Math.hypot(m, n); return r < 1e-3 ? null : [-dir * n / r, dir * m / r]; };
      const x0 = x, y0 = y;
      for (let i = 0; i < 1500; i++) {
        const k1 = tan(x, y); if (!k1) break;
        const k2 = tan(x + ds / 2 * k1[0], y + ds / 2 * k1[1]); if (!k2) break;
        x += ds * k2[0]; y += ds * k2[1];
        const [m, n] = f.grad(x, y), g2 = m * m + n * n; if (g2 < 1e-6) break;
        const err = (f.psi(x, y) - level) / g2; x -= err * m; y -= err * n;
        if (x < a || x > b || y < lo || y > hi) break;
        out.push([x, y]);
        if (i > 20 && Math.hypot(x - x0, y - y0) < ds) { out.push([x0, y0]); out.closed = true; break; }
      }
      return out;
    }
    function choose(x, y) {
      const level = f.psi(x, y), fwd = trace(x, y, 1, level);
      let start = 0;
      if (fwd.closed) pts = fwd;
      else { const back = trace(x, y, -1, level).slice(1).reverse(); start = back.length; pts = back.concat(fwd); }
      s = start;
      rich($("levels-note"), `${tex(`\\psi = ${level.toFixed(2)}`)} along this curve`);
    }
    // background family by marching squares
    function contour(c, level) {
      const [a, b, lo, hi] = f.box, n = 90, dx = (b - a) / n, dy = (hi - lo) / n;
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
        const x = a + i * dx, y = lo + j * dy;
        const q = [[x, y], [x + dx, y], [x + dx, y + dy], [x, y + dy]].map(([p, r]) => [p, r, f.psi(p, r) - level]);
        const cut = [];
        for (let k = 0; k < 4; k++) {
          const A = q[k], B = q[(k + 1) % 4];
          if ((A[2] > 0) !== (B[2] > 0)) { const t = A[2] / (A[2] - B[2]); cut.push([v.X(A[0] + t * (B[0] - A[0])), v.Y(A[1] + t * (B[1] - A[1]))]); }
        }
        for (let k = 0; k + 1 < cut.length; k += 2) line(c, ...cut[k], ...cut[k + 1]);
      }
    }
    function layout() {
      const sz = fit(canvas); W = sz.w; H = sz.h;
      base = document.createElement("canvas"); base.width = canvas.width; base.height = canvas.height;
      const c = base.getContext("2d"); c.setTransform(canvas.width / W, 0, 0, canvas.height / H, 0, 0);
      v = axes(c, [34, 10, W - 48, H - 34], f.box, "x");
      c.strokeStyle = C.flat; c.lineWidth = 1; c.globalAlpha = 0.55;
      for (const k of f.levels) contour(c, k);
      c.globalAlpha = 1;
    }
    let dirty = true;
    register(canvas, dt => {
      const resized = canvas.clientWidth !== W || canvas.clientHeight !== H;
      if (resized) layout();
      if (!playing && !dirty && !resized) return;
      dirty = false;
      if (!pts.length) choose(...f.start);
      if (playing) s += dt * 45;
      if (pts.closed) s %= pts.length; else if (s >= pts.length - 1) s = 0;
      const c = canvas.getContext("2d"); c.setTransform(canvas.width / W, 0, 0, canvas.height / H, 0, 0);
      c.clearRect(0, 0, W, H); c.drawImage(base, 0, 0, W, H);
      c.strokeStyle = C.ink; c.lineWidth = 2.4; path(c, v, pts);
      const i = Math.floor(s), [x, y] = pts[i], [m, n] = f.grad(x, y);
      // unit directions in pixels, so the right angle looks right
      const sx = v.w / (v.x1 - v.x0), sy = v.h / (v.y1 - v.y0);
      const next = pts[Math.min(pts.length - 1, i + 3)], prev = pts[Math.max(0, i - 3)];
      let tx = (next[0] - prev[0]) * sx, ty = -(next[1] - prev[1]) * sy, tl = Math.hypot(tx, ty) || 1;
      let gx = -ty / tl, gy = tx / tl;
      if (gx * m * sx - gy * n * sy < 0) { gx = -gx; gy = -gy; }
      arrow(c, v.X(x), v.Y(y), tx / tl * 46, ty / tl * 46, C.rise);
      if (Math.hypot(m, n) > 1e-2) arrow(c, v.X(x), v.Y(y), gx * 46, gy * 46, C.accent);
      dot(c, v.X(x), v.Y(y), 6, C.ink);
    });
    canvas.style.cursor = "crosshair";
    canvas.addEventListener("click", e => {
      const r = canvas.getBoundingClientRect(), x = v.x0 + (e.clientX - r.left - v.l) / v.w * (v.x1 - v.x0), y = v.y0 + (v.t + v.h - (e.clientY - r.top)) / v.h * (v.y1 - v.y0);
      if (x >= v.x0 && x <= v.x1 && y >= v.y0 && y <= v.y1) { choose(x, y); dirty = true; }
    });
    const pills = [...document.querySelectorAll("#demo-levels [data-psi]")];
    pills.forEach(b => b.addEventListener("click", () => {
      f = fns[b.dataset.psi]; pts = []; W = 0; dirty = true;
      pills.forEach(p => p.setAttribute("aria-pressed", p === b));
    }));
    const play = $("levels-play");
    play.setAttribute("aria-pressed", playing);
    play.addEventListener("click", () => { playing = !playing; play.setAttribute("aria-pressed", playing); });
  })();

  // ======== Figure 2: y and u = y^2 ========
  (() => {
    const canvas = $("demo-bern-canvas"), input = $("bern-y0");
    const u = (y0, x) => 1 + (y0 * y0 - 1) * Math.exp(-x * x);
    const curve = (fn) => Array.from({ length: 201 }, (_, i) => { const x = -3 + 6 * i / 200; return [x, fn(x)]; });
    const redraw = view(canvas, () => {
      const y0 = +input.value;
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const half = (w - 30) / 2;
      [[34, 3.4, x => y0 => Math.sqrt(u(y0, x)), "y"], [half + 50, 9.5, x => y0 => u(y0, x), "u = y²"]].forEach(([left, top, fn, name], k) => {
        const v = axes(c, [left, 24, half - 30, h - 48], [-3, 3, 0, top], "x", [1, k ? 2 : 1]);
        c.fillStyle = C["ink-soft"]; c.textAlign = "left"; c.font = "13px 'IBM Plex Sans', sans-serif"; c.fillText(name, left + 4, 15);
        c.strokeStyle = C.flat; c.lineWidth = 1.3; c.globalAlpha = 0.6;
        for (const other of [0.25, 0.75, 1, 1.5, 2, 2.5]) path(c, v, curve(x => fn(x)(other)));
        c.globalAlpha = 1;
        c.strokeStyle = C.accent; c.lineWidth = 2.6; path(c, v, curve(x => fn(x)(y0)));
        dot(c, v.X(0), v.Y(fn(0)(y0)), 5, C.accent);
      });
      $("bern-y0-out").textContent = y0.toFixed(2);
      rich($("bern-note"), tex(`u(x) = 1 + (${(y0 * y0 - 1).toFixed(2)})\\,e^{-x^2}`));
    });
    input.addEventListener("input", redraw);
  })();
})();
