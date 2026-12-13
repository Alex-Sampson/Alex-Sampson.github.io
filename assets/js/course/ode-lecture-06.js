// Lecture 6: resonance and beats; the homogeneous solution that touches y_p
(() => {
  const { $, C, reduced, fit, axes, line, dot, path, register, view, rich } = window.Lesson;

  // ======== Figure 1: y'' + c y' + 16 y = 56 cos(w t), from rest ========
  (() => {
    const canvas = $("demo-resonance-canvas"), wIn = $("res-w"), cIn = $("res-c"), play = $("res-play");
    const END = 12, N = 2400;
    let t = END, playing = false, pts = [];
    const solve = (w, c) => {               // RK4 on (y, v)
      const h = END / N, f = (s, y, v) => [v, 56 * Math.cos(w * s) - c * v - 16 * y];
      let y = 0, v = 0; const out = [[0, 0]];
      for (let i = 0; i < N; i++) {
        const s = i * h, k1 = f(s, y, v), k2 = f(s + h / 2, y + h / 2 * k1[0], v + h / 2 * k1[1]),
          k3 = f(s + h / 2, y + h / 2 * k2[0], v + h / 2 * k2[1]), k4 = f(s + h, y + h * k3[0], v + h * k3[1]);
        y += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); v += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
        out.push([s + h, y]);
      }
      return out;
    };
    const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; };
    const recompute = () => { pts = solve(+wIn.value, +cIn.value); };
    const redraw = view(canvas, () => {
      const w = +wIn.value, cc = +cIn.value;
      const { c, w: W, h: H } = fit(canvas);
      c.clearRect(0, 0, W, H);
      const v = axes(c, [40, 10, W - 54, H - 34], [0, END, -90, 90], "t", [2, 30]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C.flat; c.lineWidth = 1.5; c.setLineDash([5, 6]);
      path(c, v, [[0, 0], [END, 7 * END]]); path(c, v, [[0, 0], [END, -7 * END]]); c.setLineDash([]);
      const amp = 56 / Math.hypot(16 - w * w, cc * w);
      if (isFinite(amp) && amp < 90) {
        c.strokeStyle = C.accent; c.lineWidth = 1.5; c.globalAlpha = 0.8;
        line(c, v.l, v.Y(amp), v.l + v.w, v.Y(amp)); line(c, v.l, v.Y(-amp), v.l + v.w, v.Y(-amp)); c.globalAlpha = 1;
      }
      const shown = pts.filter(([s]) => s <= t + 1e-9);
      c.strokeStyle = C.ink; c.lineWidth = 2; path(c, v, shown);
      const [lt, ly] = shown[shown.length - 1];
      dot(c, v.X(lt), v.Y(Math.max(-89, Math.min(89, ly))), 5, C.ink);
      c.restore();
      $("res-w-out").textContent = w.toFixed(2); $("res-c-out").textContent = cc.toFixed(2);
      let note;
      if (cc === 0 && Math.abs(w - 4) < 1e-9) note = "\\(\\omega = 4\\): resonance, \\(y = 7t\\sin 4t\\) grows without bound";
      else if (cc === 0) note = `beats: \\(y = \\tfrac{56}{16 - \\omega^2}(\\cos\\omega t - \\cos 4t)\\), never larger than \\(${(112 / Math.abs(16 - w * w)).toFixed(1)}\\)`;
      else note = `damped: the transient dies and the steady amplitude is \\(\\tfrac{56}{\\sqrt{(16 - \\omega^2)^2 + c^2\\omega^2}} = ${amp.toFixed(1)}\\)`;
      rich($("res-note"), note);
    });
    [wIn, cIn].forEach(i => i.addEventListener("input", () => { recompute(); set(false); t = END; redraw(); }));
    canvas.closest("figure").querySelectorAll("[data-set]").forEach(b => b.addEventListener("click", e => {
      const [w, cc] = e.target.closest("button").dataset.set.split(",");
      wIn.value = w; cIn.value = cc; recompute(); t = reduced ? END : 0; set(!reduced); redraw();
    }));
    play.addEventListener("click", () => { if (!playing && t >= END) t = reduced ? END : 0; set(!playing && t < END); redraw(); });
    register(canvas, dt => { if (playing) { t = Math.min(END, t + dt * 2); if (t >= END) set(false); redraw(); } });
    recompute();
  })();

  // ======== Figure 2: y'' + 4y = csc 2x, the frozen homogeneous solution at x0 ========
  (() => {
    const canvas = $("demo-vary-canvas"), xIn = $("vary-x"), play = $("vary-play");
    const A = 0.08, B = 1.49, END = Math.PI / 2;
    const u1 = x => -x / 2, u2 = x => Math.log(Math.sin(2 * x)) / 4;
    const yp = x => u1(x) * Math.cos(2 * x) + u2(x) * Math.sin(2 * x);
    const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => { const x = a + (b - a) * i / (n - 1); return [x, fn(x)]; });
    let playing = false, dir = 1, x0 = +xIn.value;
    const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; };
    const redraw = view(canvas, () => {
      const a = u1(x0), b = u2(x0), frozen = x => a * Math.cos(2 * x) + b * Math.sin(2 * x);
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const v = axes(c, [40, 10, w - 54, h - 34], [0, END, -1, 1], "x", [0.25, 0.5]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      c.strokeStyle = C.ink; c.lineWidth = 1.8; path(c, v, sample(frozen, 0, END));
      c.strokeStyle = C.accent; c.lineWidth = 3; path(c, v, sample(yp, 0.004, END - 0.004));
      dot(c, v.X(x0), v.Y(yp(x0)), 6, C.accent);
      c.restore();
      $("vary-x-out").textContent = x0.toFixed(2);
      rich($("vary-note"), `\\(u_1(x_0) = ${a.toFixed(3)}\\), \\(u_2(x_0) = ${b.toFixed(3)}\\); same value and slope at \\(x_0\\)`);
    });
    xIn.addEventListener("input", () => { x0 = +xIn.value; set(false); redraw(); });
    play.addEventListener("click", () => set(!playing && !reduced));
    register(canvas, dt => {
      if (!playing) return;
      let x = x0 + dir * dt * 0.22;
      if (x >= B) { x = B; dir = -1; } if (x <= A) { x = A; dir = 1; }
      x0 = x; xIn.value = x; redraw();
    });
  })();
})();
