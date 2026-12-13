// Calculus II, Lecture 4: improper integrals as limits of areas; vertical versus horizontal strips
(() => {
  const { $, C, reduced, fit, axes, line, dot, path, register, view, rich } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const simpson = (f, a, b, n = 400) => {
    if (b === a) return 0;
    const hh = (b - a) / n; let s = f(a) + f(b);
    for (let i = 1; i < n; i++) s += f(a + i * hh) * (i % 2 ? 4 : 2);
    return s * hh / 3;
  };
  const fill = (c, v, pts, color, alpha = 0.22) => {
    c.fillStyle = color; c.globalAlpha = alpha; c.beginPath();
    pts.forEach(([x, y], i) => (i ? c.lineTo(v.X(x), v.Y(y)) : c.moveTo(v.X(x), v.Y(y))));
    c.closePath(); c.fill(); c.globalAlpha = 1;
  };

  // ======== Figure 1: improper integrals ========
  (() => {
    const canvas = $("demo-imp-canvas"), sIn = $("imp-t"), play = $("imp-play");
    const pre = {
      inv:   { f: x => 1 / x, type: 1, a: 1, t: s => 10 ** (3 * s), area: t => Math.log(t), limit: Infinity, ymax: 7.5, fy: 1.2,
               tex: "\\int_1^t\\tfrac1x\\,dx = \\ln t" },
      inv2:  { f: x => 1 / (x * x), type: 1, a: 1, t: s => 10 ** (3 * s), area: t => 1 - 1 / t, limit: 1, ymax: 1.2, fy: 1.2,
               tex: "\\int_1^t\\tfrac{1}{x^2}\\,dx = 1 - \\tfrac1t" },
      gauss: { f: x => Math.exp(-x * x), g: x => Math.exp(-x), type: 1, a: 0, t: s => 4 * s, area: t => simpson(x => Math.exp(-x * x), 0, t),
               limit: Math.sqrt(Math.PI) / 2, ymax: 1, fy: 1.1, fixedX: 4.2, tex: "\\int_0^t e^{-x^2}\\,dx" },
      root:  { f: x => 1 / Math.sqrt(x), type: 2, b: 1, t: s => 10 ** (-4 * s), area: t => 2 - 2 * Math.sqrt(t), limit: 2, ymax: 2.2, fy: 12,
               tex: "\\int_t^1\\tfrac{1}{\\sqrt x}\\,dx = 2 - 2\\sqrt t" },
      inv2b: { f: x => 1 / (x * x), type: 2, b: 1, t: s => 10 ** (-3 * s), area: t => 1 / t - 1, limit: Infinity, ymax: 40, fy: 12,
               tex: "\\int_t^1\\tfrac{1}{x^2}\\,dx = \\tfrac1t - 1" },
    };
    let cur = pre.inv, playing = false;
    const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; };
    const fmt = q => (Math.abs(q) >= 1000 ? q.toFixed(0) : Math.abs(q) >= 1 ? q.toFixed(3) : q.toPrecision(3));
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), s = +sIn.value, p = cur, t = p.t(s), A = p.area(t);
      c.clearRect(0, 0, w, h);
      const half = (w - 40) / 2;
      // left: the function and the area so far
      const X1 = p.type === 1 ? (p.fixedX || Math.max(6, t * 1.15)) : 1.15;
      const v = axes(c, [40, 10, half - 50, h - 34], [0, X1, 0, p.fy], "x", [X1 > 30 ? 100 : X1 > 8 ? 2 : X1 > 2 ? 1 : 0.25, p.fy > 2 ? 2 : 0.25]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      const [lo, hi] = p.type === 1 ? [p.a, t] : [t, p.b];
      if (hi > lo) fill(c, v, [[lo, 0], ...sample(x => [x, Math.min(p.f(x), p.fy * 2)], lo, hi, 300), [hi, 0]], C.rise, 0.3);
      if (p.g) { c.strokeStyle = C["ink-soft"]; c.setLineDash([5, 4]); c.lineWidth = 1.6; path(c, v, sample(x => [x, p.g(x)], 0, X1)); c.setLineDash([]); }
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(x => [x, p.f(x)], p.type === 1 && !p.g ? 0.08 : 1e-4, X1, 500).filter(([, y]) => y < p.fy * 2));
      c.strokeStyle = C.accent; c.lineWidth = 1.5; c.setLineDash([3, 4]); line(c, v.X(t), v.t, v.X(t), v.t + v.h); c.setLineDash([]);
      c.restore();
      // right: the area as a function of the slider
      const u = axes(c, [half + 40, 10, half - 50, h - 34], [0, 1, 0, p.ymax], "", [0.25, p.ymax > 10 ? 10 : p.ymax > 3 ? 1 : 0.25]);
      c.save(); c.beginPath(); c.rect(u.l, u.t, u.w, u.h); c.clip();
      if (isFinite(p.limit)) { c.strokeStyle = C.flat; c.setLineDash([5, 5]); c.lineWidth = 1.5; line(c, u.l, u.Y(p.limit), u.l + u.w, u.Y(p.limit)); c.setLineDash([]); }
      c.strokeStyle = C.accent; c.lineWidth = 2.2; path(c, u, sample(q => [q, p.area(p.t(q))], 0, s, Math.max(2, Math.round(200 * s))));
      dot(c, u.X(s), u.Y(Math.min(A, p.ymax)), 5, C.accent);
      c.restore();
      c.fillStyle = C["ink-faint"]; c.textAlign = "left"; c.font = "11px 'IBM Plex Sans', sans-serif";
      c.fillText(p.type === 1 ? "area, as t → ∞ (slider)" : "area, as t → 0⁺ (slider)", u.l + 6, u.t + 14);
      $("imp-t-out").textContent = fmt(t);
      rich($("imp-note"), `\\(${p.tex}\\); at \\(t = ${fmt(t)}\\) the area is \\(${fmt(A)}\\). ` +
        (isFinite(p.limit) ? `It levels off at \\(${p.limit === 2 || p.limit === 1 ? p.limit : "\\tfrac{\\sqrt\\pi}{2} \\approx " + p.limit.toFixed(4)}\\): converges.` : "It grows without bound: diverges."));
    });
    sIn.addEventListener("input", () => { set(false); redraw(); });
    $("imp-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-f]"); if (!b) return;
      cur = pre[b.dataset.f];
      $("imp-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    play.addEventListener("click", () => {
      if (reduced) { sIn.value = 1; redraw(); return; }
      if (!playing && +sIn.value >= 0.999) sIn.value = 0;
      set(!playing);
    });
    register(canvas, dt => {
      if (!playing) return;
      const s = Math.min(1, +sIn.value + dt / 6); sIn.value = s;
      if (s >= 1) set(false);
      redraw();
    });
    $("imp-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();

  // ======== Figure 2: vertical versus horizontal strips ========
  (() => {
    const canvas = $("demo-slice-canvas"), sIn = $("slice-s");
    let dir = "h";
    const P = y => 3 - y * y / 4;
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), s = +sIn.value;
      c.clearRect(0, 0, w, h);
      const pw = w - 60, ph = h - 34, k = Math.min(pw / 11.5, ph / 10.5);
      const v = axes(c, [46, 10, pw, ph], [-7.5, -7.5 + pw / k, -7, -7 + ph / k], "x", [1, 1]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C["ink-faint"]; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0)); line(c, v.X(0), v.t, v.X(0), v.t + v.h);
      fill(c, v, [...sample(y => [y, y], -6, 2, 2), ...sample(y => [P(y), y], 2, -6, 200)], C["ink-soft"], 0.18);
      c.lineWidth = 2.2; c.strokeStyle = C.fall; path(c, v, sample(y => [P(y), y], -8, 4, 300));
      c.strokeStyle = C.rise; path(c, v, sample(x => [x, x], -8, 5, 2));
      let note;
      c.strokeStyle = C.accent; c.lineWidth = 3;
      if (dir === "h") {
        const y = -6 + 8 * s, x0 = y, x1 = P(y);
        line(c, v.X(x0), v.Y(y), v.X(x1), v.Y(y)); dot(c, v.X(x0), v.Y(y), 4, C.rise); dot(c, v.X(x1), v.Y(y), 4, C.fall);
        note = `at \\(y = ${y.toFixed(2)}\\) the strip runs from \\(x = y\\) to \\(x = 3 - \\tfrac{y^2}{4}\\): length \\(${(x1 - x0).toFixed(3)}\\). One integral for every strip: \\(\\int_{-6}^{2}\\big(3 - \\tfrac{y^2}{4} - y\\big)\\,dy = \\tfrac{64}{3}\\)`;
      } else {
        const x = -6 + 9 * s, r = Math.sqrt(Math.max(0, 12 - 4 * x)), y0 = -r, y1 = x <= 2 ? x : r;
        line(c, v.X(x), v.Y(y0), v.X(x), v.Y(y1)); dot(c, v.X(x), v.Y(y0), 4, C.fall); dot(c, v.X(x), v.Y(y1), 4, x <= 2 ? C.rise : C.fall);
        c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.setLineDash([3, 4]); line(c, v.X(2), v.t, v.X(2), v.t + v.h); c.setLineDash([]);
        note = x <= 2
          ? `at \\(x = ${x.toFixed(2)}\\) the strip runs from the lower branch \\(y = -\\sqrt{12 - 4x}\\) up to the line \\(y = x\\): length \\(${(y1 - y0).toFixed(3)}\\)`
          : `at \\(x = ${x.toFixed(2)}\\), past \\(x = 2\\), the strip runs between the two branches \\(y = \\pm\\sqrt{12 - 4x}\\): a different formula, so a second integral`;
      }
      c.restore();
      $("slice-s-out").textContent = s.toFixed(2);
      rich($("slice-note"), note);
    });
    sIn.addEventListener("input", redraw);
    $("slice-dir").addEventListener("click", e => {
      const b = e.target.closest("button[data-d]"); if (!b) return;
      dir = b.dataset.d;
      $("slice-dir").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
  })();
})();
