// Lecture 8: partial sums of a series solution against the solution itself
(() => {
  const { $, C, reduced, fit, axes, line, path, register, view, rich } = window.Lesson;
  const canvas = $("demo-series-canvas"), nIn = $("series-n"), play = $("series-play");
  const X = 3.2, M = 60;

  // coefficients a_0..a_M from each recurrence
  const coef = (a0, a1, step) => { const a = [a0, a1]; for (let n = 0; n + 2 <= M; n++) a[n + 2] = step(a, n); return a; };
  // numerical solution of y'' = f(x, y, y') from x = 0 in both directions (RK4)
  const numeric = (f, y0, v0) => {
    const run = dir => {
      const h = dir * X / 800, out = []; let x = 0, y = y0, v = v0;
      for (let i = 0; i <= 800; i++) {
        out.push([x, y]);
        const k1 = [v, f(x, y, v)], k2 = [v + h / 2 * k1[1], f(x + h / 2, y + h / 2 * k1[0], v + h / 2 * k1[1])],
          k3 = [v + h / 2 * k2[1], f(x + h / 2, y + h / 2 * k2[0], v + h / 2 * k2[1])], k4 = [v + h * k3[1], f(x + h, y + h * k3[0], v + h * k3[1])];
        y += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); v += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); x += h;
      }
      return out;
    };
    return run(-1).reverse().concat(run(1).slice(1));
  };
  const curve = fn => Array.from({ length: 641 }, (_, i) => { const x = -X + 2 * X * i / 640; return [x, fn(x)]; });
  const EQ = [
    { a: coef(1, 1, (a, n) => -a[n] / ((n + 2) * (n + 1))), sol: curve(x => Math.cos(x) + Math.sin(x)), R: Infinity,
      text: "\\(y = \\cos x + \\sin x\\); no singular points, so the series converges for every \\(x\\)" },
    { a: coef(1, 0, (a, n) => -(a[n] + (n >= 2 ? a[n - 2] : 0)) / ((n + 2) * (n + 1))), sol: numeric((x, y) => -(1 + x * x) * y, 1, 0), R: Infinity,
      text: "\\(a_0 = 1,\\ a_1 = 0\\), solution computed numerically; no singular points, \\(R = \\infty\\)" },
    { a: coef(0, 1, (a, n) => -n * a[n] / (n + 2)), sol: curve(Math.atan), R: 1,
      text: "\\(y = \\tan^{-1}x\\); singular points \\(\\pm i\\), so \\(R = 1\\)" },
  ];
  let eq = 0, playing = false, acc = 0;
  const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Add terms"; };
  const buttons = [...canvas.closest("figure").querySelectorAll("[data-eq]")];

  const redraw = view(canvas, () => {
    const E = EQ[eq], N = +nIn.value;
    const { c, w, h } = fit(canvas);
    c.clearRect(0, 0, w, h);
    const v = axes(c, [36, 10, w - 50, h - 34], [-X, X, -2.5, 2.5], "x", [1, 1]);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    const r = Math.min(E.R, X + 1);
    c.fillStyle = C.rise; c.globalAlpha = 0.08; c.fillRect(v.X(-r), v.t, v.X(r) - v.X(-r), v.h); c.globalAlpha = 1;
    if (E.R < X) { c.strokeStyle = C.rise; c.lineWidth = 1.5; c.setLineDash([4, 5]); line(c, v.X(-r), v.t, v.X(-r), v.t + v.h); line(c, v.X(r), v.t, v.X(r), v.t + v.h); c.setLineDash([]); }
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
    c.strokeStyle = C.ink; c.lineWidth = 2; c.setLineDash([7, 6]); path(c, v, E.sol); c.setLineDash([]);
    const S = x => { let s = 0, p = 1; for (let n = 0; n <= N; n++) { s += E.a[n] * p; p *= x; } return s; };
    c.strokeStyle = C.accent; c.lineWidth = 2.6; path(c, v, curve(x => Math.max(-50, Math.min(50, S(x)))));
    c.restore();
    $("series-n-out").textContent = N;
    rich($("series-note"), E.text);
    buttons.forEach((b, i) => b.classList.toggle("on", i === eq));
  });
  nIn.addEventListener("input", () => { set(false); redraw(); });
  buttons.forEach(b => b.addEventListener("click", e => { eq = +e.target.closest("button").dataset.eq; nIn.value = 1; set(!reduced); if (reduced) nIn.value = 20; redraw(); }));
  play.addEventListener("click", () => { if (!playing && +nIn.value >= +nIn.max) nIn.value = 1; set(!playing && !reduced); redraw(); });
  register(canvas, dt => {
    if (!playing) return;
    acc += dt; if (acc < 0.45) return; acc = 0;
    nIn.value = +nIn.value + 1; if (+nIn.value >= +nIn.max) set(false); redraw();
  });
})();
