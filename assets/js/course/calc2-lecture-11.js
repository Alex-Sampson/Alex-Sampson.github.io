// Calculus II, Lecture 11: tracing a parametric curve with its velocity, tangent line and distance travelled
(() => {
  const { $, C, reduced, fit, axes, line, dot, path, register, view, rich } = window.Lesson;
  const canvas = $("demo-param-canvas"), sIn = $("param-t"), play = $("param-play");
  const PI = Math.PI;
  // each curve: position P(t), velocity V(t), parameter range, plot box (equal scales are set below)
  const pre = {
    par: { P: t => [t * t + t, t * t - t], V: t => [2 * t + 1, 2 * t - 1], a: -5, b: 5, box: [-4, 34, -4, 34], name: "t" },
    half: { P: t => [Math.sin(t / 2), Math.cos(t / 2)], V: t => [Math.cos(t / 2) / 2, -Math.sin(t / 2) / 2], a: -PI, b: PI, box: [-1.6, 1.6, -0.6, 1.6], name: "\\theta" },
    loop: { P: t => [t ** 3 - 3 * t, t * t - 3], V: t => [3 * t * t - 3, 2 * t], a: -2.2, b: 2.2, box: [-4.5, 4.5, -3.8, 2.4], name: "t" },
    spiral: { P: t => [t * Math.sin(t), t * Math.cos(t)], V: t => [Math.sin(t) + t * Math.cos(t), Math.cos(t) - t * Math.sin(t)], a: -2 * PI, b: 2 * PI, box: [-10, 7, -6.5, 7], name: "t" },
    log: { P: t => [Math.exp(3 * t), t + 2], V: t => [3 * Math.exp(3 * t), 1], a: -2.5, b: 0.7, box: [-0.5, 8.5, -1, 3], name: "t" },
  };
  let cur = pre.par, playing = false;
  const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; };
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
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), p = cur, s = +sIn.value, t = tOf(p, s);
    c.clearRect(0, 0, w, h);
    // equal scales on both axes, so circles look round
    const W = w - 60, H = h - 34, [x0, x1, y0, y1] = p.box, k = Math.min(W / (x1 - x0), H / (y1 - y0));
    const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2, hx = W / k / 2, hy = H / k / 2;
    const span = Math.max(x1 - x0, y1 - y0), st = span > 20 ? 5 : span > 8 ? 2 : span > 3 ? 1 : 0.5;
    const v = axes(c, [46, 10, W, H], [cx - hx, cx + hx, cy - hy, cy + hy], "x", [st, st]);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    const N = 600, all = Array.from({ length: N }, (_, i) => p.P(tOf(p, i / (N - 1))));
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.6; path(c, v, all);
    c.strokeStyle = C.ink; c.lineWidth = 2.4; path(c, v, all.slice(0, Math.max(2, Math.round(s * (N - 1)) + 1)));
    const [X, Y] = p.P(t), [vx, vy] = p.V(t), sp = Math.hypot(vx, vy);
    // tangent line
    if (sp > 1e-9) {
      const ux = vx / sp, uy = vy / sp, L = span * 2;
      c.strokeStyle = C.accent; c.lineWidth = 1.4; c.setLineDash([6, 5]);
      line(c, v.X(X - L * ux), v.Y(Y - L * uy), v.X(X + L * ux), v.Y(Y + L * uy)); c.setLineDash([]);
      // velocity arrow, scaled to a readable length
      const len = Math.min(span * 0.18, Math.max(span * 0.06, sp * span * 0.02));
      arrow(c, v.X(X), v.Y(Y), v.X(X + len * ux), v.Y(Y + len * uy), C.rise);
    }
    dot(c, v.X(X), v.Y(Y), 5.5, C.ink);
    c.restore();
    $("param-t-out").textContent = t.toFixed(2);
    const eps = 0.005 * Math.max(sp, 1e-9);
    const slope = Math.abs(vx) < eps ? (sp < 1e-6 ? "\\text{undefined (the point stops)}" : "\\text{undefined: vertical tangent}") : Math.abs(vy) < eps ? "0 \\text{: horizontal tangent}" : (vy / vx).toFixed(3);
    rich($("param-note"), `\\(${p.name} = ${t.toFixed(2)}\\): point \\((${X.toFixed(2)}, ${Y.toFixed(2)})\\), \\(\\frac{dy}{dx} = ${slope}\\), speed \\(${sp.toFixed(2)}\\); distance travelled so far \\(${lengthTo(p, t).toFixed(3)}\\).`);
  });
  sIn.addEventListener("input", () => { set(false); redraw(); });
  $("param-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-c]"); if (!b) return;
    cur = pre[b.dataset.c];
    $("param-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    redraw();
  });
  play.addEventListener("click", () => {
    if (reduced) { sIn.value = 1; redraw(); return; }
    if (!playing && +sIn.value >= 0.999) sIn.value = 0;
    set(!playing);
  });
  register(canvas, dt => {
    if (!playing) return;
    const s = Math.min(1, +sIn.value + dt / 8); sIn.value = s;
    if (s >= 1) set(false);
    redraw();
  });
  $("param-pre").querySelector("button").setAttribute("aria-pressed", "true");
})();
