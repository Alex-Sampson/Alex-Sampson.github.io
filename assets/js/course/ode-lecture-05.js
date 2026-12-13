// Lecture 5: determining coefficients by hand, and the approach to steady state
(() => {
  const { $, C, reduced, fit, axes, line, dot, path, register, view } = window.Lesson;
  const sample = (fn, end, n = 401) => Array.from({ length: n }, (_, i) => [end * i / (n - 1), fn(end * i / (n - 1))]);

  // ======== Figure 1: y'' + 4y' + 5y applied to A sin x + B cos x ========
  (() => {
    const canvas = $("demo-guess-canvas"), a = $("guess-a"), b = $("guess-b");
    const END = 4 * Math.PI;
    let anim = null;
    const redraw = view(canvas, () => {
      const A = +a.value, B = +b.value, s = 4 * A - 4 * B, k = 4 * A + 4 * B;
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const v = axes(c, [34, 10, w - 48, h - 34], [0, END, -8, 8], "x", [2, 4]);
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      c.strokeStyle = C.flat; c.lineWidth = 1.5; path(c, v, sample(x => A * Math.sin(x) + B * Math.cos(x), END));
      c.strokeStyle = C.accent; c.lineWidth = 3; path(c, v, sample(x => s * Math.sin(x) + k * Math.cos(x), END));
      c.strokeStyle = C.ink; c.lineWidth = 2; c.setLineDash([7, 6]); path(c, v, sample(x => 2 * Math.sin(x), END)); c.setLineDash([]);
      $("guess-a-out").textContent = A.toFixed(2); $("guess-b-out").textContent = B.toFixed(2);
      const gap = Math.hypot(s - 2, k);
      window.Lesson.rich($("guess-note"), gap < 0.02 ? "Matched: \\(y_p\\) solves the equation." : `left side \\(= ${s.toFixed(2)}\\sin x + ${k < 0 ? `(${k.toFixed(2)})` : k.toFixed(2)}\\cos x\\) · gap \\(${gap.toFixed(2)}\\)`);
    });
    [a, b].forEach(i => i.addEventListener("input", () => { anim = null; redraw(); }));
    $("guess-solve").addEventListener("click", () => { anim = { a: +a.value, b: +b.value, u: reduced ? 1 : 0 }; });
    register(canvas, dt => {
      if (!anim) return;
      anim.u = Math.min(1, anim.u + dt / 1.8);
      const e = anim.u < 0.5 ? 2 * anim.u ** 2 : 1 - (2 - 2 * anim.u) ** 2 / 2;
      a.value = anim.a + (0.25 - anim.a) * e; b.value = anim.b + (-0.25 - anim.b) * e;
      if (anim.u >= 1) anim = null;
      redraw();
    });
  })();

  // ======== Figure 2: transient and steady state ========
  (() => {
    const canvas = $("demo-steady-canvas"), y0In = $("steady-y0"), v0In = $("steady-v0"), play = $("steady-play");
    const END = 10, yp = x => (Math.sin(x) - Math.cos(x)) / 4;
    const solution = (y0, v0) => { const c1 = y0 + 0.25, c2 = v0 + 2 * c1 - 0.25; return x => Math.exp(-2 * x) * (c1 * Math.cos(x) + c2 * Math.sin(x)) + yp(x); };
    let t = END, playing = false;
    const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; };
    const redraw = view(canvas, () => {
      const y0 = +y0In.value, v0 = +v0In.value;
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const v = axes(c, [34, 10, w - 48, h - 34], [0, END, -2.2, 2.2], "x");
      const upto = fn => sample(fn, END).filter(([x]) => x <= t + 1e-9);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C.flat; c.lineWidth = 1.3; c.globalAlpha = 0.6;
      for (const [p, q] of [[-2, 0], [-1, 2], [0, -3], [0.5, 3], [2, -1], [-1.5, -3], [1, 4]]) path(c, v, upto(solution(p, q)));
      c.globalAlpha = 1;
      c.strokeStyle = C.accent; c.lineWidth = 2.5; c.setLineDash([7, 6]); path(c, v, sample(yp, END)); c.setLineDash([]);
      const main = solution(y0, v0);
      c.strokeStyle = C.ink; c.lineWidth = 2.6; path(c, v, upto(main));
      dot(c, v.X(t), v.Y(main(t)), 5, C.ink);
      c.restore();
      $("steady-y0-out").textContent = y0.toFixed(1); $("steady-v0-out").textContent = v0.toFixed(2);
      window.Lesson.rich($("steady-note"), `distance from steady state at \\(x = ${t.toFixed(1)}\\): \\(${Math.abs(main(t) - yp(t)).toFixed(3)}\\)`);
    });
    [y0In, v0In].forEach(i => i.addEventListener("input", redraw));
    play.addEventListener("click", () => { if (!playing && t >= END) t = reduced ? END : 0; set(!playing && t < END); redraw(); });
    register(canvas, dt => { if (playing) { t = Math.min(END, t + dt * 1.6); if (t >= END) set(false); redraw(); } });
  })();
})();
