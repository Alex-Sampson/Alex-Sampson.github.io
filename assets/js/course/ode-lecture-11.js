// Lecture 11: the transform as a weighted area; a ramp-then-hold forcing switched at t = a
(() => {
  const { $, C, reduced, fit, axes, line, dot, path, register, view, rich } = window.Lesson;
  const nice = span => { const r = span / 5, p = 10 ** Math.floor(Math.log10(r)), m = r / p; return (m < 1.5 ? 1 : m < 3.5 ? 2 : 5) * p; };
  const sample = (fn, a, b, n = 400) => Array.from({ length: n }, (_, i) => { const x = a + (b - a) * i / (n - 1); return [x, fn(x)]; });

  // ======== Figure 1: F(s) = area under e^{-st} f(t) ========
  (() => {
    const canvas = $("demo-lap-canvas"), sIn = $("lap-s");
    const T = 8, S0 = 0.2, S1 = 4;
    const fs = {
      one: { f: () => 1, F: s => 1 / s, y: [0, 1.25], tex: "1", Ftex: "\\tfrac1s" },
      t: { f: t => t, F: s => 1 / (s * s), y: [0, 8], tex: "t", Ftex: "\\tfrac{1}{s^2}" },
      exp: { f: t => Math.exp(t / 2), F: s => (s > 0.5 ? 1 / (s - 0.5) : NaN), y: [0, 20], tex: "e^{t/2}", Ftex: "\\tfrac{1}{s - 1/2}", min: 0.5 },
      cos: { f: t => Math.cos(3 * t), F: s => s / (s * s + 9), y: [-1.25, 1.25], tex: "\\cos 3t", Ftex: "\\tfrac{s}{s^2 + 9}" },
      tsin: { f: t => t * Math.sin(2 * t), F: s => 4 * s / (s * s + 4) ** 2, y: [-8, 8], tex: "t\\sin 2t", Ftex: "\\tfrac{4s}{(s^2 + 4)^2}" },
      win: { f: t => (t > 2 && t < 4 ? Math.sin(Math.PI * t) : 0), F: s => Math.PI / (s * s + Math.PI ** 2) * (Math.exp(-2 * s) - Math.exp(-4 * s)), y: [-1.25, 1.25], tex: "\\sin(\\pi t)[u(t-2) - u(t-4)]", Ftex: "\\tfrac{\\pi(e^{-2s} - e^{-4s})}{s^2 + \\pi^2}" },
    };
    let cur = fs.one;
    const redraw = view(canvas, () => {
      const s = +sIn.value, { f, F, y } = cur;
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const split = w > 620 ? 0.6 : 1, lw = split === 1 ? w : w * split;
      // left: f, weight, product
      const lh = split === 1 ? h * 0.56 : h;
      const v = axes(c, [40, 10, lw - 54, lh - 34], [0, T, y[0], y[1]], "t", [1, nice(y[1] - y[0])]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C["ink-faint"]; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      const prod = sample(t => Math.exp(-s * t) * f(t), 0, T, 600);
      c.fillStyle = C.accent; c.globalAlpha = 0.22; c.beginPath(); c.moveTo(v.X(0), v.Y(0));
      prod.forEach(([t, q]) => c.lineTo(v.X(t), v.Y(q))); c.lineTo(v.X(T), v.Y(0)); c.fill(); c.globalAlpha = 1;
      c.strokeStyle = C.flat; c.lineWidth = 1.5; c.setLineDash([5, 5]); path(c, v, sample(t => y[1] * Math.exp(-s * t), 0, T)); c.setLineDash([]);
      c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.6; path(c, v, sample(f, 0, T, 600));
      c.strokeStyle = C.accent; c.lineWidth = 2.4; path(c, v, prod);
      c.restore();
      // right: F(s)
      const rect = split === 1 ? [40, lh + 6, w - 54, h - lh - 40] : [lw + 30, 10, w - lw - 44, h - 34];
      const pts = sample(F, S0, S1, 300).filter(([, q]) => Number.isFinite(q));
      const cap = cur.min ? 6 : Infinity;
      let lo = Math.min(0, ...pts.map(p => p[1])), hi = Math.min(cap, Math.max(...pts.map(p => p[1])));
      const pad = (hi - lo) * 0.08; lo -= lo < 0 ? pad : 0; hi += pad;
      const u = axes(c, rect, [0, S1, lo, hi], "s", [1, nice(hi - lo)]);
      c.save(); c.beginPath(); c.rect(u.l, u.t, u.w, u.h); c.clip();
      c.strokeStyle = C["ink-faint"]; line(c, u.l, u.Y(0), u.l + u.w, u.Y(0));
      if (cur.min) { c.fillStyle = C.grid; c.globalAlpha = 0.5; c.fillRect(u.X(0), u.t, u.X(cur.min) - u.X(0), u.h); c.globalAlpha = 1; }
      c.strokeStyle = C.ink; c.lineWidth = 2; path(c, u, pts);
      const Fs = F(s);
      if (Number.isFinite(Fs)) { c.strokeStyle = C.accent; c.setLineDash([3, 4]); line(c, u.X(s), u.Y(0), u.X(s), u.Y(Math.min(Fs, hi))); c.setLineDash([]); dot(c, u.X(s), u.Y(Math.min(Fs, hi)), 5.5, C.accent); }
      c.restore();
      c.fillStyle = C["ink-faint"]; c.textAlign = "left"; c.font = "11px 'IBM Plex Sans', sans-serif"; c.fillText("F(s)", u.l + 6, u.t + 14);
      $("lap-s-out").textContent = s.toFixed(2);
      rich($("lap-note"), Number.isFinite(Fs)
        ? `\\(\\mathcal{L}\\{${cur.tex}\\} = ${cur.Ftex}\\); at \\(s = ${s.toFixed(2)}\\) the area is \\(F(s) = ${Fs.toPrecision(3)}\\)`
        : `at \\(s = ${s.toFixed(2)} \\le \\tfrac12\\), \\(e^{-st}e^{t/2}\\) grows, so the integral diverges: \\(F(s)\\) exists only for \\(s \\gt \\tfrac12\\)`);
    });
    sIn.addEventListener("input", redraw);
    $("lap-f").addEventListener("click", e => {
      const b = e.target.closest("button[data-f]"); if (!b) return;
      cur = fs[b.dataset.f];
      $("lap-f").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    $("lap-f").querySelector("button").setAttribute("aria-pressed", "true");
  })();

  // ======== Figure 2: y'' + 2y' + 2y = 4t (t < a), 8 (t > a), from rest ========
  (() => {
    const canvas = $("demo-switch-canvas"), aIn = $("sw-a"), play = $("sw-play");
    const END = 10, N = 2000;
    let t = END, playing = false, pts = [];
    const force = (s, a) => (s < a ? 4 * s : 8);
    const solve = a => {
      const h = END / N, f = (s, y, v) => [v, force(s, a) - 2 * v - 2 * y];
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
    const redraw = view(canvas, () => {
      const a = +aIn.value, { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const v = axes(c, [40, 10, w - 54, h - 34], [0, END, 0, 9], "t", [1, 2]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C.accent; c.lineWidth = 1.5; c.setLineDash([4, 5]); line(c, v.X(a), v.t, v.X(a), v.t + v.h); c.setLineDash([]);
      c.strokeStyle = C.flat; c.lineWidth = 2;
      path(c, v, [[0, 0], [a, 2 * a]]); path(c, v, [[a, 4], [END, 4]]);
      c.globalAlpha = 0.5; c.setLineDash([2, 4]); line(c, v.X(a), v.Y(2 * a), v.X(a), v.Y(4)); c.setLineDash([]); c.globalAlpha = 1;
      const shown = pts.filter(([s]) => s <= t + 1e-9);
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, shown);
      const [lt, ly] = shown[shown.length - 1]; dot(c, v.X(lt), v.Y(ly), 5, C.ink);
      c.restore();
      $("sw-a-out").textContent = a.toFixed(2);
      const peak = Math.max(...pts.map(p => p[1]));
      rich($("sw-note"), `the forcing jumps from \\(${(4 * a).toFixed(1)}\\) to \\(8\\) at \\(t = ${a.toFixed(2)}\\); \\(y\\) peaks at \\(${peak.toFixed(2)}\\) and settles to \\(8/2 = 4\\)`);
    });
    const recompute = () => (pts = solve(+aIn.value));
    aIn.addEventListener("input", () => { recompute(); set(false); t = END; redraw(); });
    play.addEventListener("click", () => { if (!playing && t >= END) t = reduced ? END : 0; set(!playing && t < END); redraw(); });
    register(canvas, dt => { if (playing) { t = Math.min(END, t + dt * 2.5); if (t >= END) set(false); redraw(); } });
    recompute();
  })();
})();
