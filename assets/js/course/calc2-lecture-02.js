// Calculus II, Lecture 2: the half-disc swept by x = r sin θ; reference triangles; partial fractions as a sum
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const label = (c, text, x, y, color, align = "center") => {
    c.font = "13px 'IBM Plex Sans', sans-serif"; c.fillStyle = color; c.textAlign = align; c.fillText(text, x, y);
  };

  // ======== Figure 1: the half-disc, swept by x = r sin θ, in stages ========
  (() => {
    const canvas = $("demo-circle-canvas"), tIn = $("circle-t"), r = 2, H = Math.PI / 2;
    const S = steps($("demo-circle"), {
      names: ["Substitute", "Sweep", "Half-disc"], dur: [1.6, 5, 1.2], formula: true, redraw: () => redraw(),
      drive: { input: tIn, value: (st, t) => (st === 0 ? 0.6 : st === 1 ? -H + 2 * H * ease(t) : H).toFixed(3) }
    });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), t = +tIn.value, x = r * Math.sin(t), y = r * Math.cos(t), { st, t: q } = S;
      c.clearRect(0, 0, w, h);
      const pw = w - 60, ph = h - 34, s = Math.min(pw / 5.2, ph / 2.9);         // equal scale on both axes
      const spanX = pw / s, spanY = ph / s;
      const v = axes(c, [46, 10, pw, ph], [-spanX / 2, spanX / 2, -0.35, spanY - 0.35], "x", [1, 1]);
      c.strokeStyle = C["ink-faint"]; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0)); line(c, v.X(0), v.t, v.X(0), v.t + v.h);
      // shaded area from -r to x (from the second stage on)
      if (st >= 1) {
        const under = sample(s2 => [s2, Math.sqrt(Math.max(0, r * r - s2 * s2))], -r, x, 200);
        c.fillStyle = C.accent; c.globalAlpha = 0.2; c.beginPath(); c.moveTo(v.X(-r), v.Y(0));
        under.forEach(([a, b]) => c.lineTo(v.X(a), v.Y(b))); c.lineTo(v.X(x), v.Y(0)); c.closePath(); c.fill(); c.globalAlpha = 1;
      }
      // the semicircle and the dashed lower half
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(a => [r * Math.cos(a), r * Math.sin(a)], 0, Math.PI, 200));
      c.strokeStyle = C["ink-faint"]; c.setLineDash([3, 5]); c.lineWidth = 1.2; path(c, v, sample(a => [r * Math.cos(a), -r * Math.sin(a)], 0, Math.PI, 200)); c.setLineDash([]);
      // the triangle O, (0, y), (x, y): hypotenuse r, opposite x, adjacent sqrt(r^2 - x^2)
      const show = st === 0 ? ease(q) : 1;
      c.globalAlpha = show;
      c.strokeStyle = C.rise; c.lineWidth = 2;
      line(c, v.X(0), v.Y(0), v.X(x), v.Y(y)); line(c, v.X(0), v.Y(y), v.X(x), v.Y(y));
      c.lineWidth = 2.6; line(c, v.X(0), v.Y(0), v.X(0), v.Y(y));
      if (Math.abs(t) > 0.05) {                                              // angle θ, measured from the vertical
        c.lineWidth = 1.4; c.beginPath();
        const a0 = -Math.PI / 2, a1 = -Math.PI / 2 + t;
        c.arc(v.X(0), v.Y(0), 22, Math.min(a0, a1), Math.max(a0, a1)); c.stroke();
      }
      label(c, "r", v.X(x / 2) + (x >= 0 ? -10 : 10), v.Y(y / 2), C.rise);
      label(c, "θ", v.X(0) + (t >= 0 ? 10 : -10), v.Y(0) - 28, C.rise);
      if (st === 0) { label(c, "x", v.X(x / 2), v.Y(y) - 8, C.accent); label(c, "√(r² − x²)", v.X(0) - 8, v.Y(y / 2) + 4, C.rise, "right"); }
      c.globalAlpha = 1;
      c.strokeStyle = C.accent; c.lineWidth = 1.5; c.setLineDash([4, 4]); line(c, v.X(x), v.Y(0), v.X(x), v.Y(y)); c.setLineDash([]);
      dot(c, v.X(x), v.Y(y), 5, C.ink); dot(c, v.X(x), v.Y(0), 4.5, C.accent);
      const area = (r * r / 2) * (t + Math.sin(t) * Math.cos(t)) + Math.PI * r * r / 4;
      $("circle-t-out").textContent = t.toFixed(2);
      rich($("circle-note"), [
        `Put \\(x = r\\sin\\theta\\). In the triangle with hypotenuse \\(r\\) and angle \\(\\theta\\) at the origin, \\(x\\) is the side opposite \\(\\theta\\), and the other side is \\(\\sqrt{r^2 - x^2} = r\\cos\\theta\\): the square root is gone. Here \\(r = 2\\), \\(\\theta = ${t.toFixed(2)}\\): \\(x = ${x.toFixed(3)}\\), \\(r\\cos\\theta = ${y.toFixed(3)}\\).`,
        `As \\(\\theta\\) runs from \\(-\\tfrac\\pi2\\) to \\(\\tfrac\\pi2\\), \\(x = r\\sin\\theta\\) runs across the diameter exactly once, and the area under the semicircle builds up: \\(${area.toFixed(3)}\\) at \\(\\theta = ${t.toFixed(2)}\\).`,
        `At \\(\\theta = \\tfrac\\pi2\\) the whole half-disc is covered: area \\(${area.toFixed(3)} = \\tfrac{\\pi r^2}{2}\\).`
      ][st]);
      S.labels(["\\(x = r\\sin\\theta\\)", "\\(\\theta\\) from \\(-\\tfrac\\pi2\\) to \\(\\tfrac\\pi2\\)", "\\(\\tfrac{\\pi r^2}{2}\\)"]);
      S.formula([
        `${hot("\\underbrace{x = r\\sin\\theta}_{\\text{opposite}}")},\\quad ${hot("\\underbrace{dx = r\\cos\\theta\\,d\\theta}_{}")},\\quad ${hot("\\underbrace{\\sqrt{r^2 - x^2} = r\\cos\\theta}_{\\text{adjacent}}")}`,
        `\\int_{-r}^{x}\\sqrt{r^2 - s^2}\\,ds = \\int_{-\\pi/2}^{\\theta} ${hot("\\underbrace{r\\cos\\phi}_{\\sqrt{\\ }}\\cdot\\underbrace{r\\cos\\phi\\,d\\phi}_{dx}")} = ${hot(area.toFixed(3))}`,
        `\\int_{-r}^{r}\\sqrt{r^2 - x^2}\\,dx = \\int_{-\\pi/2}^{\\pi/2} r^2\\cos^2\\theta\\,d\\theta = ${hot("\\tfrac{\\pi r^2}{2}")}`
      ][st]);
    });
    S.st = 1; S.sync();
  })();

  // ======== Figure 2: reference triangles ========
  (() => {
    const canvas = $("demo-tri-canvas"), tIn = $("tri-t"), a = 2;
    let mode = "sin";
    const modes = {
      sin: t => ({ hyp: [a, "ink", "a"], opp: [a * Math.sin(t), "accent", "x"], adj: [a * Math.cos(t), "rise", "√(a² − x²)"],
                   tex: `x = a\\sin\\theta = ${(a * Math.sin(t)).toFixed(3)},\\quad \\sqrt{a^2 - x^2} = a\\cos\\theta = ${(a * Math.cos(t)).toFixed(3)}` }),
      tan: t => ({ hyp: [a / Math.cos(t), "rise", "√(a² + x²)"], opp: [a * Math.tan(t), "accent", "x"], adj: [a, "ink", "a"],
                   tex: `x = a\\tan\\theta = ${(a * Math.tan(t)).toFixed(3)},\\quad \\sqrt{a^2 + x^2} = a\\sec\\theta = ${(a / Math.cos(t)).toFixed(3)}` }),
      sec: t => ({ hyp: [a / Math.cos(t), "accent", "x"], opp: [a * Math.tan(t), "rise", "√(x² − a²)"], adj: [a, "ink", "a"],
                   tex: `x = a\\sec\\theta = ${(a / Math.cos(t)).toFixed(3)},\\quad \\sqrt{x^2 - a^2} = a\\tan\\theta = ${(a * Math.tan(t)).toFixed(3)}` }),
    };
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), t = +tIn.value, m = modes[mode](t);
      c.clearRect(0, 0, w, h);
      const A = m.adj[0], O = m.opp[0], s = Math.min((w - 220) / A, (h - 60) / O);
      const x0 = (w - A * s) / 2, y0 = h - 30, P = [x0 + A * s, y0], Q = [x0 + A * s, y0 - O * s];
      const side = (p, q, [, col], lw) => { c.strokeStyle = C[col]; c.lineWidth = lw; line(c, p[0], p[1], q[0], q[1]); };
      side([x0, y0], P, m.adj, 3); side(P, Q, m.opp, 3); side([x0, y0], Q, m.hyp, 3);
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.strokeRect(P[0] - 12, P[1] - 12, 12, 12);
      c.strokeStyle = C.ink; c.lineWidth = 1.4; c.beginPath(); c.arc(x0, y0, 30, -t, 0); c.stroke();
      label(c, "θ", x0 + 40, y0 - 8, C.ink, "left");
      label(c, m.adj[2], (x0 + P[0]) / 2, y0 + 20, C[m.adj[1]]);
      label(c, m.opp[2], P[0] + 10, (P[1] + Q[1]) / 2 + 4, C[m.opp[1]], "left");
      const mx = (x0 + Q[0]) / 2, my = (y0 + Q[1]) / 2;
      label(c, m.hyp[2], mx - 12, my - 6, C[m.hyp[1]], "right");
      $("tri-t-out").textContent = t.toFixed(2);
      rich($("tri-note"), `\\(a = 2\\): \\(${m.tex}\\)`);
    });
    tIn.addEventListener("input", redraw);
    $("tri-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-s]"); if (!b) return;
      mode = b.dataset.s;
      $("tri-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    $("tri-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();

  // ======== Figure 3: partial fractions, adding one piece at a time ========
  (() => {
    const canvas = $("demo-pf-canvas"), on = [true, true, true];
    const f = x => (4 * x * x - 7 * x - 12) / (x * (x + 2) * (x - 3));
    const terms = [x => 2 / x, x => 1.8 / (x + 2), x => 0.2 / (x - 3)], poles = [-2, 0, 3];
    const tex = ["\\frac{2}{x}", "\\frac{9/5}{x + 2}", "\\frac{1/5}{x - 3}"];
    const buttons = [...document.querySelectorAll("#pf-terms button[data-k]")];
    let toggled = false, seen = "";
    const S = steps($("demo-pf"), { names: ["The function", "First piece", "Second piece", "Third piece"], dur: [1.2, 1.4, 1.4, 1.4], formula: true, redraw: () => redraw() });
    const graph = (c, v, fn) => {                                   // break the curve at each pole
      const cuts = [v.x0, ...poles, v.x1];
      for (let i = 0; i < cuts.length - 1; i++) {
        const pts = sample(x => [x, fn(x)], cuts[i] + 1e-3, cuts[i + 1] - 1e-3, 400).filter(([, y]) => Math.abs(y) < 60);
        if (pts.length > 1) path(c, v, pts);
      }
    };
    const redraw = view(canvas, () => {
      const { st, t } = S, key = `${st}:${t}`;
      // the stages switch the pieces on in turn, unless the reader has just toggled one
      if (key !== seen) { toggled = false; seen = key; }
      if (!toggled) [0, 1, 2].forEach(k => { on[k] = st > k; });
      buttons.forEach((b, k) => b.setAttribute("aria-pressed", on[k]));
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], [-5, 6, -6, 6], "x", [1, 2]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C["ink-faint"]; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      c.setLineDash([3, 5]); poles.forEach(p => line(c, v.X(p), v.t, v.X(p), v.t + v.h)); c.setLineDash([]);
      c.lineWidth = 1.3; c.strokeStyle = C.flat;
      terms.forEach((g, k) => on[k] && graph(c, v, g));
      c.lineWidth = 4; c.strokeStyle = C.ink; c.globalAlpha = 0.35; graph(c, v, f); c.globalAlpha = 1;
      const sum = x => terms.reduce((s, g, k) => s + (on[k] ? g(x) : 0), 0);
      if (on.some(Boolean)) { c.lineWidth = 2; c.strokeStyle = C.accent; c.globalAlpha = toggled || st === 0 ? 1 : 0.4 + 0.6 * ease(t); graph(c, v, sum); c.globalAlpha = 1; }
      c.restore();
      const n = on.filter(Boolean).length, x = 1, newest = toggled ? -1 : st - 1;
      const pole = ["\\(x = 0\\)", "\\(x = -2\\)", "\\(x = 3\\)"];
      rich($("pf-note"), n === 0 ? "The rational function (thick grey), with vertical asymptotes at \\(x = -2\\), \\(0\\) and \\(3\\). It splits into three simple pieces, one for each factor of the denominator."
        : (newest >= 0 ? `The new piece \\(${tex[newest]}\\) blows up at ${pole[newest]}, where the function does. ` : "")
          + (n === 3 ? `All three pieces: the sum (scarlet) equals the function everywhere (at \\(x = 1\\) both are \\(${f(x).toFixed(4)}\\)).`
            : `${n} of 3 pieces: at \\(x = 1\\) the function is \\(${f(x).toFixed(4)}\\) but the sum is \\(${sum(x).toFixed(4)}\\).`));
      S.labels(["three asymptotes", "\\(\\tfrac2x\\)", "\\(+\\,\\tfrac{9/5}{x + 2}\\)", "\\(+\\,\\tfrac{1/5}{x - 3}\\)"]);
      const parts = [0, 1, 2].filter(k => on[k]).map(k => (k === newest ? hot(`\\underbrace{${tex[k]}}_{\\text{at } x = ${[0, -2, 3][k]}}`) : tex[k]));
      S.formula(`\\frac{4x^2 - 7x - 12}{x(x + 2)(x - 3)} ${n === 3 ? "=" : n ? "\\ne" : ""} ${parts.join(" + ")}${n && n < 3 ? " + \\cdots" : ""}`);
    });
    $("pf-terms").addEventListener("click", e => {
      const b = e.target.closest("button[data-k]"); if (!b) return;
      const k = +b.dataset.k; on[k] = !on[k]; toggled = true; S.run = null; redraw();
    });
    S.st = 3; S.sync();
  })();
})();
