// Calculus II, Lecture 2: the half-disc swept by x = r sin θ; reference triangles; partial fractions as a sum
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const label = (c, text, x, y, color, align = "center") => {
    c.font = "13px 'IBM Plex Sans', sans-serif"; c.fillStyle = color; c.textAlign = align; c.fillText(text, x, y);
  };

  // ======== Figure 1: one area, two pictures: the half-disc in x beside r² cos²θ in θ ========
  // Both panels use the same pixels per unit, so the two shaded regions really do cover equal areas.
  (() => {
    const canvas = $("demo-circle-canvas"), tIn = $("circle-t"), r = 2, H = Math.PI / 2, D = 0.22;
    const g = a => r * r * Math.cos(a) ** 2;
    const area = a => (r * r / 2) * (a + Math.sin(a) * Math.cos(a)) + Math.PI * r * r / 4;
    const S = steps($("demo-circle"), {
      names: ["Substitute", "One strip", "Sweep", "Half the box"], dur: [1.8, 3.6, 5, 2.4], formula: true, redraw: () => redraw(),
      drive: { input: tIn, value: (st, t) => (st === 0 ? 0.2 + 0.5 * ease(t) : st === 1 ? -1.35 + 2 * ease(t) : st === 2 ? -H + 2 * H * ease(t) : H).toFixed(3) }
    });
    const say = (c, text, x, y, color, align = "center", size = 14) => {
      c.font = `${size}px 'IBM Plex Sans', sans-serif`; c.fillStyle = color; c.textAlign = align;
      c.lineJoin = "round"; c.lineWidth = 4; c.strokeStyle = C.card; c.strokeText(text, x, y);   // a halo, so curves don't cross the letters
      c.fillText(text, x, y);
    };
    const region = (c, v, pts, color, alpha) => {
      c.fillStyle = color; c.globalAlpha = alpha; c.beginPath();
      pts.forEach(([a, b], i) => (i ? c.lineTo(v.X(a), v.Y(b)) : c.moveTo(v.X(a), v.Y(b))));
      c.closePath(); c.fill(); c.globalAlpha = 1;
    };
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), t = +tIn.value, x = r * Math.sin(t), y = r * Math.cos(t), { st, t: q } = S;
      c.clearRect(0, 0, w, h);

      // layout: side by side, or stacked on a phone, always with one common scale s
      const narrow = w < 560, XL = 4.6, XR = 3.6;
      const s = narrow ? Math.min((w - 40) / XL, (h - 138) / 7.6) : Math.min((w - 110) / (XL + XR), (h - 98) / 4.9);
      const left0 = narrow ? (w - XL * s) / 2 + 8 : (w - (XL + XR) * s - 56) / 2 + 28;
      const baseL = narrow ? 34 + 2.4 * s : 34 + 4.6 * s, baseR = narrow ? baseL + 0.3 * s + 62 + 4.6 * s : baseL;
      const right0 = narrow ? (w - XR * s) / 2 + 8 : left0 + XL * s + 56;
      const v = axes(c, [left0, baseL - 2.4 * s, XL * s, 2.7 * s], [-2.3, 2.3, -0.3, 2.4], "", [1, 1]);
      const u = axes(c, [right0, baseR - 4.6 * s, XR * s, 4.9 * s], [-1.8, 1.8, -0.3, 4.6], "", [99, 1]);
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0)); line(c, u.l, u.Y(0), u.l + u.w, u.Y(0));
      say(c, "−π/2", u.X(-H), u.t + u.h + 15, C["ink-faint"], "center", 11); say(c, "π/2", u.X(H), u.t + u.h + 15, C["ink-faint"], "center", 11);
      say(c, "x", v.l + v.w, v.Y(0) - 7, C["ink-faint"], "right", 12); say(c, "θ", u.l + u.w, u.Y(0) - 7, C["ink-faint"], "right", 12);
      say(c, "in x: under the semicircle", v.l, v.t - 10, C["ink-soft"], "left", 13);
      say(c, "in θ: under r² cos² θ", u.l, u.t - 10, C["ink-soft"], "left", 13);

      // equal steps in θ cut x unequally
      if (st <= 1) {
        c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.globalAlpha = 0.45;
        for (let i = 1; i < 12; i++) {
          const a = -H + (i * Math.PI) / 12;
          line(c, v.X(r * Math.sin(a)), v.Y(0), v.X(r * Math.sin(a)), v.Y(r * Math.cos(a)));
          line(c, u.X(a), u.Y(0), u.X(a), u.Y(g(a)));
        }
        c.globalAlpha = 1;
      }
      // the area so far: the same number in both pictures
      if (st === 2) {
        region(c, v, [[-r, 0], ...sample(a => [a, Math.sqrt(Math.max(0, r * r - a * a))], -r, x, 200), [x, 0]], C.accent, 0.26);
        region(c, u, [[-H, 0], ...sample(a => [a, g(a)], -H, t, 200), [t, 0]], C.accent, 0.26);
      }
      // half the box: the humps above r²/2 fill the gaps below it
      if (st === 3) {
        const k = ease(q), mid = r * r / 2, box = [[-H, 0], [-H, mid], [H, mid], [H, 0]];
        region(c, v, [[-r, 0], ...sample(a => [a, Math.sqrt(Math.max(0, r * r - a * a))], -r, r, 200), [r, 0]], C.accent, 0.26);
        region(c, u, [[-H, 0], ...sample(a => [a, Math.min(g(a), mid)], -H, H, 300), [H, 0]], C.accent, 0.26);
        region(c, u, [...sample(a => [a, g(a)], -H / 2, H / 2, 200)], C.rise, 0.5 * (1 - k) + 0.05);        // the hump
        [-1, 1].forEach(sign => region(c, u, [[sign * H, 0], ...sample(a => [sign * a, g(a)], H, H / 2, 100), [sign * H, mid]], C.rise, 0.5 * k));   // the gaps
        c.strokeStyle = C.ink; c.lineWidth = 1.3; c.setLineDash([5, 4]);
        c.strokeRect(u.X(-H), u.Y(r * r), u.X(H) - u.X(-H), u.Y(0) - u.Y(r * r));
        line(c, u.X(-H), u.Y(mid), u.X(H), u.Y(mid)); c.setLineDash([]);
        say(c, "r²/2", u.X(-H) + 7, u.Y(mid) - 7, C.ink, "left", 13);
        say(c, "the box: π by r²", u.X(0), u.Y(r * r) - 7, C["ink-soft"], "center", 13);
      }

      // the curves
      c.strokeStyle = C.ink; c.lineWidth = 2.4;
      path(c, v, sample(a => [r * Math.cos(a), r * Math.sin(a)], 0, Math.PI, 200));
      path(c, u, sample(a => [a, g(a)], -H, H, 200));

      // one strip: the same sliver of area, seen both ways
      if (st === 1) {
        const a0 = Math.max(-H, t - D / 2), a1 = Math.min(H, t + D / 2), x0 = r * Math.sin(a0), x1 = r * Math.sin(a1);
        region(c, v, [[x0, 0], [x0, y], [x1, y], [x1, 0]], C.rise, 0.6);
        region(c, u, [[a0, 0], [a0, g(t)], [a1, g(t)], [a1, 0]], C.rise, 0.6);
        c.strokeStyle = C.rise; c.lineWidth = 1.6;
        c.strokeRect(v.X(x0), v.Y(y), v.X(x1) - v.X(x0), v.Y(0) - v.Y(y));
        c.strokeRect(u.X(a0), u.Y(g(t)), u.X(a1) - u.X(a0), u.Y(0) - u.Y(g(t)));
        say(c, "width r cos θ Δθ", v.X((x0 + x1) / 2), v.t + v.h + 30, C.rise);
        say(c, "height r cos θ", v.X((x0 + x1) / 2), v.Y(y) - 8, C.rise);
        say(c, "width Δθ", u.X(t), u.t + u.h + 30, C.rise);
        say(c, "height r² cos² θ", u.X(clamp(t, -0.8, 0.8)), u.Y(g(t)) - 8, C.rise);
      }
      // where θ is: the triangle on the left, the line on the right
      if (st === 0 || st === 2) {
        c.strokeStyle = C.rise; c.lineWidth = 2;
        line(c, v.X(0), v.Y(0), v.X(x), v.Y(y)); line(c, v.X(x), v.Y(y), v.X(x), v.Y(0)); line(c, v.X(0), v.Y(0), v.X(x), v.Y(0));
        line(c, u.X(t), u.Y(0), u.X(t), u.Y(g(t)));
        dot(c, v.X(x), v.Y(y), 5, C.rise); dot(c, u.X(t), u.Y(g(t)), 5, C.rise);
      }
      if (st === 0 && Math.abs(t) > 0.12) {
        c.lineWidth = 1.4; c.beginPath(); c.arc(v.X(0), v.Y(0), 26, -H, -H + t); c.stroke();
        c.setLineDash([3, 4]); line(c, v.X(0), v.Y(0), v.X(0), v.Y(r)); c.setLineDash([]);
        say(c, "θ", v.X(0) + 10, v.Y(0) - 31, C.rise);
        say(c, "r", v.X(x / 2) - 10, v.Y(y / 2) - 2, C.rise);
        say(c, "x = r sin θ", v.X(x / 2), v.t + v.h + 30, C.rise);
        say(c, "r cos θ", v.X(x) + 8, v.Y(y / 2), C.rise, "left");
      }
      if (st >= 2) {
        const A = st === 3 ? area(H) : area(t), text = `area ${A.toFixed(3)}`;
        say(c, text, v.X(0), v.Y(0.45), C.ink, "center", 16);
        say(c, text, u.X(0), u.Y(0.75), C.ink, "center", 16);
      }

      $("circle-t-out").textContent = t.toFixed(2);
      rich($("circle-note"), [
        `Can we trade this square root for something easier? Put \\(x = r\\sin\\theta\\). The height of the semicircle becomes \\(r\\cos\\theta\\), with no root. The faint lines are equal steps in \\(\\theta\\): notice how unequally they cut up \\(x\\).`,
        `Follow one step \\(\\Delta\\theta\\). On the left the strip has height \\(r\\cos\\theta\\) and width about \\(r\\cos\\theta\\,\\Delta\\theta\\). On the right it has height \\(r^2\\cos^2\\theta\\) and width \\(\\Delta\\theta\\). Same area, different shape: that extra \\(r\\cos\\theta\\) is what \\(dx\\) carries.`,
        `So the two regions fill at exactly the same rate. They are drawn at the same scale: at every \\(\\theta\\) they cover equal areas.`,
        `Now the right-hand picture is easy. Since \\(\\cos^2\\theta = \\tfrac12(1 + \\cos 2\\theta)\\), the humps above \\(\\tfrac{r^2}{2}\\) fit the gaps below it, so the area is half the box: \\(\\tfrac12\\cdot\\pi\\cdot r^2 = \\tfrac{\\pi r^2}{2} \\approx ${area(H).toFixed(3)}\\), the half-disc.`
      ][st]);
      S.labels(["\\(x = r\\sin\\theta\\)", "\\(dx = r\\cos\\theta\\,d\\theta\\)", "equal areas", "\\(\\tfrac{\\pi r^2}{2}\\)"]);
      S.formula([
        `${hot("\\underbrace{x = r\\sin\\theta}_{\\text{substitute}}")},\\qquad ${hot("\\underbrace{\\sqrt{r^2 - x^2} = r\\cos\\theta}_{\\text{no more root}}")}`,
        `${hot("\\underbrace{\\sqrt{r^2 - x^2}}_{r\\cos\\theta}")}\\,${hot("\\underbrace{dx}_{r\\cos\\theta\\,d\\theta}")} = r^2\\cos^2\\theta\\,d\\theta`,
        `\\int_{-r}^{x}\\sqrt{r^2 - s^2}\\,ds = \\int_{-\\pi/2}^{\\theta} r^2\\cos^2\\phi\\,d\\phi = ${hot(area(t).toFixed(3))}`,
        `\\int_{-\\pi/2}^{\\pi/2} r^2\\cos^2\\theta\\,d\\theta = ${hot("\\underbrace{\\tfrac12}_{\\text{average of }\\cos^2}\\cdot\\,\\pi r^2")}`
      ][st]);
    });
    S.st = 0; S.sync();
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
