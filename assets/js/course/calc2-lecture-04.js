// Calculus II, Lecture 4: improper integrals as limits of areas; vertical versus horizontal strips
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp } = window.Lesson;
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
    const canvas = $("demo-imp-canvas"), sIn = $("imp-t");
    // imp: the improper integral; lim: the limit that defines it; val: its value
    const pre = {
      inv:   { f: x => 1 / x, type: 1, a: 1, t: s => 10 ** (3 * s), area: t => Math.log(t), limit: Infinity, ymax: 7.5, fy: 1.2,
               tex: "\\int_1^t\\tfrac1x\\,dx = \\ln t", imp: "\\int_1^\\infty \\tfrac1x\\,dx", lim: "\\lim_{t \\to \\infty} \\ln t", val: "\\infty" },
      inv2:  { f: x => 1 / (x * x), type: 1, a: 1, t: s => 10 ** (3 * s), area: t => 1 - 1 / t, limit: 1, ymax: 1.2, fy: 1.2,
               tex: "\\int_1^t\\tfrac{1}{x^2}\\,dx = 1 - \\tfrac1t", imp: "\\int_1^\\infty \\tfrac{1}{x^2}\\,dx", lim: "\\lim_{t \\to \\infty} \\big(1 - \\tfrac1t\\big)", val: "1" },
      gauss: { f: x => Math.exp(-x * x), g: x => Math.exp(-x), type: 1, a: 0, t: s => 4 * s, area: t => simpson(x => Math.exp(-x * x), 0, t),
               limit: Math.sqrt(Math.PI) / 2, ymax: 1, fy: 1.1, fixedX: 4.2, tex: "\\int_0^t e^{-x^2}\\,dx",
               imp: "\\int_0^\\infty e^{-x^2}\\,dx", lim: "\\le 1 + \\int_1^\\infty e^{-x}\\,dx", val: "\\tfrac{\\sqrt\\pi}{2} \\approx 0.8862",
               why: " There is no formula for the area up to \\(t\\), but on \\([1, \\infty)\\) the curve stays under \\(e^{-x}\\) (dashed), whose area is finite, so the area is bounded and must converge (comparison)." },
      root:  { f: x => 1 / Math.sqrt(x), type: 2, b: 1, t: s => 10 ** (-4 * s), area: t => 2 - 2 * Math.sqrt(t), limit: 2, ymax: 2.2, fy: 12,
               tex: "\\int_t^1\\tfrac{1}{\\sqrt x}\\,dx = 2 - 2\\sqrt t", imp: "\\int_0^1 \\tfrac{1}{\\sqrt x}\\,dx", lim: "\\lim_{t \\to 0^+} \\big(2 - 2\\sqrt t\\big)", val: "2" },
      inv2b: { f: x => 1 / (x * x), type: 2, b: 1, t: s => 10 ** (-3 * s), area: t => 1 / t - 1, limit: Infinity, ymax: 40, fy: 12,
               tex: "\\int_t^1\\tfrac{1}{x^2}\\,dx = \\tfrac1t - 1", imp: "\\int_0^1 \\tfrac{1}{x^2}\\,dx", lim: "\\lim_{t \\to 0^+} \\big(\\tfrac1t - 1\\big)", val: "\\infty" },
    };
    let cur = pre.inv, manual = false, seen = "";
    const fmt = q => (Math.abs(q) >= 1000 ? q.toFixed(0) : Math.abs(q) >= 1 ? q.toFixed(3) : q.toPrecision(3));
    const S = steps($("demo-imp"), { names: ["Area up to t", "Push t out", "The limit"], dur: [1.8, 5, 1.6], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { st, t: q } = S, key = `${st}:${q}`;
      // the stepper drives t, unless the reader has just dragged the slider
      if (key !== seen) { manual = false; seen = key; }
      if (!manual) sIn.value = st === 0 ? 0.25 * ease(q) : st === 1 ? 0.25 + 0.75 * ease(q) : 1;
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
      c.font = "italic 14px 'Source Serif 4', serif"; c.fillStyle = C.accent; c.textAlign = "center";
      c.fillText("t", Math.min(v.l + v.w - 6, v.X(t)), v.t + v.h + 26);
      // right: the area as a function of the slider
      const u = axes(c, [half + 40, 10, half - 50, h - 34], [0, 1, 0, p.ymax], "", [0.25, p.ymax > 10 ? 10 : p.ymax > 3 ? 1 : 0.25]);
      c.save(); c.beginPath(); c.rect(u.l, u.t, u.w, u.h); c.clip();
      if (isFinite(p.limit)) {
        c.strokeStyle = st === 2 ? C.accent : C.flat; c.setLineDash([5, 5]); c.lineWidth = st === 2 ? 2.2 : 1.5;
        line(c, u.l, u.Y(p.limit), u.l + u.w, u.Y(p.limit)); c.setLineDash([]);
      }
      c.strokeStyle = C.accent; c.lineWidth = 2.2; path(c, u, sample(r => [r, p.area(p.t(r))], 0, s, Math.max(2, Math.round(200 * s))));
      dot(c, u.X(s), u.Y(Math.min(A, p.ymax)), 5, C.accent);
      if (st === 2 && !isFinite(p.limit)) { c.fillStyle = C.accent; c.font = "18px 'IBM Plex Sans', sans-serif"; c.textAlign = "center"; c.fillText("↑", u.X(s) - 10, u.t + 22); }
      c.restore();
      c.fillStyle = C["ink-faint"]; c.textAlign = "left"; c.font = "11px 'IBM Plex Sans', sans-serif";
      c.fillText(p.type === 1 ? "the area, as t → ∞" : "the area, as t → 0⁺", u.l + 6, u.t + 14);
      $("imp-t-out").textContent = fmt(t);
      const fin = isFinite(p.limit);
      rich($("imp-note"), [
        `The region reaches ${p.type === 1 ? "to infinity" : "up to a vertical asymptote"}, so first cut it off at \\(t\\): \\(${p.tex}\\). At \\(t = ${fmt(t)}\\) the area is \\(${fmt(A)}\\).`,
        `Now let \\(t\\) ${p.type === 1 ? "grow" : "shrink toward 0"}. At \\(t = ${fmt(t)}\\) the area is \\(${fmt(A)}\\). On the right, the area as \\(t\\) moves${fin ? " levels off" : " keeps climbing"}.${p.why || ""}`,
        fin ? `The area has a finite limit, so the integral converges: \\(${p.imp} = ${p.val}\\).${p.why || ""}` : `The area grows without bound, so the integral diverges: \\(${p.imp} = \\infty\\).`
      ][st]);
      S.labels([`cut it off at \\(t\\)`, `let \\(t \\to ${p.type === 1 ? "\\infty" : "0^+"}\\)`, fin ? "converges" : "diverges"]);
      S.formula([
        `${hot(`\\underbrace{${p.tex}}_{\\text{finite region}}`)}`,
        `${p.tex}\\,\\Big|_{t = ${fmt(t)}} = ${hot(fmt(A))}`,
        p.type === 1 && p.g
          ? `${p.imp} = \\lim_{t \\to \\infty}\\int_0^t e^{-x^2}\\,dx ${hot(`= ${p.val}`)}`
          : `${p.imp} = ${hot(`\\underbrace{${p.lim}}_{\\text{the limit}}`)} ${hot(`= ${p.val}`)}`
      ][st]);
    });
    sIn.addEventListener("input", () => { manual = true; S.run = null; redraw(); });
    $("imp-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-f]"); if (!b) return;
      cur = pre[b.dataset.f];
      $("imp-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      manual = false; S.settle();
    });
    $("imp-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.st = 1; S.sync();
  })();

  // ======== Figure 2: vertical versus horizontal strips, swept across the region ========
  (() => {
    const canvas = $("demo-slice-canvas"), sIn = $("slice-s");
    const P = y => 3 - y * y / 4;
    const lowY = x => -Math.sqrt(Math.max(0, 12 - 4 * x)), topY = x => (x <= 2 ? x : Math.sqrt(Math.max(0, 12 - 4 * x)));
    // area swept so far by each kind of strip, from the left or bottom edge up to the strip
    const sweptH = y => simpson(u => P(u) - u, -6, y);
    const sweptV = x => simpson(u => topY(u) - lowY(u), -6, Math.min(x, 2)) + (x > 2 ? simpson(u => 2 * Math.sqrt(12 - 4 * u), 2, x) : 0);
    let manual = false, seen = "";
    const S = steps($("demo-slice"), { names: ["Horizontal strips", "Vertical, x ≤ 2", "Vertical, x ≥ 2"], dur: [3.2, 3.2, 2], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { st, t } = S, key = `${st}:${t}`;
      if (key !== seen) { manual = false; seen = key; }
      if (!manual) sIn.value = (0.01 + 0.98 * ease(t)).toFixed(3);
      const { c, w, h } = fit(canvas), s = +sIn.value;
      c.clearRect(0, 0, w, h);
      const pw = w - 60, ph = h - 34, k = Math.min(pw / 11.5, ph / 10.5);
      const v = axes(c, [46, 10, pw, ph], [-7.5, -7.5 + pw / k, -7, -7 + ph / k], "x", [1, 1]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      fill(c, v, [...sample(y => [y, y], -6, 2, 2), ...sample(y => [P(y), y], 2, -6, 200)], C["ink-soft"], 0.12);
      let pos, A, note;
      if (st === 0) {
        // the part already swept, from y = -6 up to the strip
        const y = -6 + 8 * s, x0 = y, x1 = P(y);
        fill(c, v, [...sample(u => [u, u], -6, y, 2), ...sample(u => [P(u), u], y, -6, 120)], C.rise, 0.28);
        c.strokeStyle = C.accent; c.lineWidth = 3; line(c, v.X(x0), v.Y(y), v.X(x1), v.Y(y));
        dot(c, v.X(x0), v.Y(y), 4, C.rise); dot(c, v.X(x1), v.Y(y), 4, C.fall);
        pos = `y = ${y.toFixed(2)}`; A = sweptH(y);
        note = `Every horizontal strip runs from the line \\(x = y\\) on the left to the parabola \\(x = 3 - \\tfrac{y^2}{4}\\) on the right, all the way from \\(y = -6\\) to \\(y = 2\\): one formula, one integral. At \\(${pos}\\) its length is \\(${(x1 - x0).toFixed(3)}\\); area swept so far \\(${A.toFixed(3)}\\).`;
      } else {
        const x = st === 1 ? -6 + 8 * s : 2 + s, y0 = lowY(x), y1 = topY(x);
        const xs = sample(u => u, -6, x, 160);
        fill(c, v, [...xs.map(u => [u, lowY(u)]), ...xs.reverse().map(u => [u, topY(u)])], C.rise, 0.28);
        c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.setLineDash([3, 4]); line(c, v.X(2), v.t, v.X(2), v.t + v.h); c.setLineDash([]);
        c.strokeStyle = C.accent; c.lineWidth = 3; line(c, v.X(x), v.Y(y0), v.X(x), v.Y(y1));
        dot(c, v.X(x), v.Y(y0), 4, C.fall); dot(c, v.X(x), v.Y(y1), 4, x <= 2 ? C.rise : C.fall);
        pos = `x = ${x.toFixed(2)}`; A = sweptV(x);
        note = st === 1
          ? `A vertical strip at \\(${pos}\\) runs from the lower half of the parabola, \\(y = -\\sqrt{12 - 4x}\\), up to the line \\(y = x\\): length \\(${(y1 - y0).toFixed(3)}\\). Area swept so far \\(${A.toFixed(3)}\\).`
          : `Past \\(x = 2\\) the line is gone: the strip at \\(${pos}\\) runs between the two halves \\(y = \\pm\\sqrt{12 - 4x}\\), a different formula, so a second integral. Area swept so far \\(${A.toFixed(3)}\\)${x > 2.99 ? ": the same \\(\\tfrac{64}{3}\\) either way, but with more work" : ""}.`;
      }
      c.restore();
      c.lineWidth = 2.2; c.strokeStyle = C.fall; c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      path(c, v, sample(y => [P(y), y], -8, 4, 300));
      c.strokeStyle = C.rise; path(c, v, sample(x => [x, x], -8, 5, 2)); c.restore();
      $("slice-s-out").textContent = s.toFixed(2);
      rich($("slice-note"), note);
      S.labels(["one integral in \\(y\\)", "first integral in \\(x\\)", "second integral in \\(x\\)"]);
      S.formula([
        `A = \\int_{-6}^{2} \\Big(${hot("\\underbrace{3 - \\tfrac{y^2}{4}}_{\\text{right}}")} - ${hot("\\underbrace{y}_{\\text{left}}")}\\Big)\\,dy = \\tfrac{64}{3}`,
        `A = ${hot("\\underbrace{\\int_{-6}^{2} \\big(x + \\sqrt{12 - 4x}\\big)\\,dx}_{\\text{line to lower half}}")} + \\int_{2}^{3} 2\\sqrt{12 - 4x}\\,dx`,
        `A = \\underbrace{\\int_{-6}^{2} \\big(x + \\sqrt{12 - 4x}\\big)\\,dx}_{56/3} + ${hot("\\underbrace{\\int_{2}^{3} 2\\sqrt{12 - 4x}\\,dx}_{\\text{between the halves}}")} = \\tfrac{64}{3}`
      ][st]);
    });
    sIn.addEventListener("input", () => { manual = true; S.run = null; redraw(); });
    S.sync();
  })();
})();
