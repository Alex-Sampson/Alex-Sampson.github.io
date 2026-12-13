// Lecture 14: response to a kick and a delayed cosine; convolution as flip, slide, multiply, integrate
(() => {
  const { $, C, reduced, fit, axes, line, dot, path, register, view, rich } = window.Lesson;
  const sample = (fn, a, b, n = 400) => Array.from({ length: n }, (_, i) => { const x = a + (b - a) * i / (n - 1); return [x, fn(x)]; });
  const nice = span => { const r = span / 4, p = 10 ** Math.floor(Math.log10(r)), m = r / p; return (m < 1.5 ? 1 : m < 3.5 ? 2 : 5) * p; };

  // ======== Figure 1: y'' + 5y' + 6y = δ(t - π/2) + u(t - π) cos t ========
  (() => {
    const canvas = $("demo-kick-canvas"), play = $("kick-play"), END = 12, H = Math.PI / 2, P = Math.PI;
    const f2 = t => (Math.cos(t) + Math.sin(t)) / 10 - 0.4 * Math.exp(-2 * t) + 0.3 * Math.exp(-3 * t);
    const y = t => (t >= H ? Math.exp(-2 * (t - H)) - Math.exp(-3 * (t - H)) : 0) - (t >= P ? f2(t - P) : 0);
    let t = END, playing = false;
    const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; };
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], [0, END, -0.16, 0.16], "t", [1, 0.05]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C["ink-faint"]; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      c.strokeStyle = C.accent; c.lineWidth = 1.5; c.setLineDash([4, 5]); line(c, v.X(P), v.t, v.X(P), v.t + v.h); c.setLineDash([]);
      c.lineWidth = 2.5; line(c, v.X(H), v.Y(0), v.X(H), v.t + 8);           // the impulse, drawn as an arrow
      c.fillStyle = C.accent; c.beginPath(); c.moveTo(v.X(H), v.t + 2); c.lineTo(v.X(H) - 5, v.t + 12); c.lineTo(v.X(H) + 5, v.t + 12); c.fill();
      c.strokeStyle = C.flat; c.lineWidth = 1.5; c.setLineDash([5, 5]); path(c, v, sample(s => (Math.cos(s) + Math.sin(s)) / 10, P, END)); c.setLineDash([]);
      const shown = sample(y, 0, Math.max(t, 1e-3), Math.max(2, Math.round(600 * t / END)));
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, shown);
      dot(c, v.X(t), v.Y(y(t)), 5, C.ink);
      c.restore();
      const phase = t < H ? "at rest: nothing has happened yet" : t < P ? "after the kick: \\(y'\\) jumped by 1 at \\(t = \\tfrac\\pi2\\), and \\(y\\) rises and decays" : "the cosine is on: transients fade, leaving \\(\\tfrac{1}{10}(\\cos t + \\sin t)\\)";
      rich($("kick-note"), `\\(t = ${t.toFixed(2)}\\): ${phase}`);
    });
    play.addEventListener("click", () => { if (!playing && t >= END) t = reduced ? END : 0; set(!playing && t < END); redraw(); });
    register(canvas, dt => { if (playing) { t = Math.min(END, t + dt * 1.6); if (t >= END) set(false); redraw(); } });
  })();

  // ======== Figure 2: (f * g)(t) = ∫ f(τ) g(t - τ) dτ ========
  (() => {
    const canvas = $("demo-conv-canvas"), tIn = $("conv-t"), play = $("conv-play");
    const pre = {
      coscos: { f: s => Math.cos(2 * s), g: s => Math.cos(2 * s), T: 8, top: [-1.3, 1.3], conv: s => Math.sin(2 * s) / 4 + s / 2 * Math.cos(2 * s), tex: "\\cos 2t * \\cos 2t = \\tfrac14\\sin 2t + \\tfrac t2\\cos 2t" },
      sins: { f: Math.sin, g: s => Math.sin(5 * s), T: 8, top: [-1.3, 1.3], conv: s => (5 * Math.sin(s) - Math.sin(5 * s)) / 24, tex: "\\sin t * \\sin 5t = \\tfrac{1}{24}(5\\sin t - \\sin 5t)" },
      onee: { f: () => 1, g: s => Math.exp(2 * s), T: 2, top: [0, 56], conv: s => (Math.exp(2 * s) - 1) / 2, tex: "1 * e^{2t} = \\tfrac12(e^{2t} - 1)" },
      filter: {
        f: s => Math.exp(-2 * s), g: s => (s >= 1 && s < 3 ? 1 : 0), T: 6, top: [0, 1.2],
        conv: s => (s < 1 ? 0 : s < 3 ? (1 - Math.exp(-2 * (s - 1))) / 2 : (Math.exp(-2 * (s - 3)) - Math.exp(-2 * (s - 1))) / 2),
        tex: "e^{-2t} * [u(t-1) - u(t-3)]", note: "a pulse passed through the impulse response \\(e^{-2t}\\) comes out smoothed and delayed",
      },
    };
    let cur = pre.coscos, t = +tIn.value, playing = false, curve = [];
    const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; };
    const redraw = view(canvas, () => {
      const { f, g, T, top, conv } = cur, { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const split = h * 0.5;
      const v = axes(c, [46, 10, w - 60, split - 34], [0, T, top[0], top[1]], "τ", [T > 4 ? 1 : 0.5, nice(top[1] - top[0])]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C["ink-faint"]; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      const prod = sample(s => f(s) * g(t - s), 0, t, Math.max(2, Math.round(500 * t / T)));
      c.fillStyle = C.accent; c.globalAlpha = 0.25; c.beginPath(); c.moveTo(v.X(0), v.Y(0)); prod.forEach(([s, q]) => c.lineTo(v.X(s), v.Y(q))); c.lineTo(v.X(t), v.Y(0)); c.fill(); c.globalAlpha = 1;
      c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.6; path(c, v, sample(f, 0, T, 600));
      c.strokeStyle = C.rise; c.lineWidth = 1.8; path(c, v, sample(s => g(t - s), 0, t, Math.max(2, Math.round(500 * t / T))));
      c.strokeStyle = C.accent; c.lineWidth = 2.2; path(c, v, prod);
      c.setLineDash([3, 4]); c.strokeStyle = C.rise; c.lineWidth = 1; line(c, v.X(t), v.t, v.X(t), v.t + v.h); c.setLineDash([]);
      c.restore();
      const lo = Math.min(0, ...curve.map(p => p[1])), hi = Math.max(0, ...curve.map(p => p[1])), pad = (hi - lo) * 0.08 || 0.1;
      const u = axes(c, [46, split + 6, w - 60, h - split - 40], [0, T, lo - pad, hi + pad], "t", [T > 4 ? 1 : 0.5, nice(hi - lo + 2 * pad)]);
      c.save(); c.beginPath(); c.rect(u.l, u.t, u.w, u.h); c.clip();
      c.strokeStyle = C["ink-faint"]; line(c, u.l, u.Y(0), u.l + u.w, u.Y(0));
      c.strokeStyle = C.flat; c.lineWidth = 1.2; c.setLineDash([4, 5]); path(c, u, curve); c.setLineDash([]);
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, u, curve.filter(([s]) => s <= t));
      dot(c, u.X(t), u.Y(conv(t)), 5.5, C.accent);
      c.restore();
      c.fillStyle = C["ink-faint"]; c.textAlign = "left"; c.font = "11px 'IBM Plex Sans', sans-serif"; c.fillText("(f * g)(t)", u.l + 6, u.t + 14);
      $("conv-t-out").textContent = t.toFixed(2);
      rich($("conv-note"), `\\(${cur.tex}\\); at \\(t = ${t.toFixed(2)}\\) the area is \\(${conv(t).toPrecision(3)}\\)` + (cur.note ? `; ${cur.note}` : ""));
    });
    const choose = name => {
      cur = pre[name]; curve = sample(cur.conv, 0, cur.T, 500);
      tIn.max = cur.T; t = Math.min(t, cur.T); tIn.value = t;
      $("conv-pre").querySelectorAll("button").forEach(b => b.setAttribute("aria-pressed", b.dataset.c === name));
      redraw();
    };
    tIn.addEventListener("input", () => { t = +tIn.value; set(false); redraw(); });
    $("conv-pre").addEventListener("click", e => { const b = e.target.closest("button[data-c]"); if (b) choose(b.dataset.c); });
    play.addEventListener("click", () => { if (!playing && t >= cur.T - 1e-6) t = 0; set(!playing && !reduced); redraw(); });
    register(canvas, dt => {
      if (!playing) return;
      t = Math.min(cur.T, t + dt * cur.T / 8); tIn.value = t;
      if (t >= cur.T) set(false);
      redraw();
    });
    choose("coscos");
  })();
})();
