// Calculus II, Lecture 2: the half-disc swept by x = r sin θ; reference triangles; partial fractions as a sum
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const say = (c, text, x, y, color, align = "center", size = 14) => {
    c.font = `${size}px 'IBM Plex Sans', sans-serif`; c.fillStyle = color; c.textAlign = align;
    c.lineJoin = "round"; c.lineWidth = 4; c.strokeStyle = C.card; c.strokeText(text, x, y);   // a halo, so curves don't cross the letters
    c.fillText(text, x, y);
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
      mtext(c, "-\\tfrac{\\pi}{2}", u.X(-H), u.t + u.h + 17, C["ink-faint"], "center", 13); mtext(c, "\\tfrac{\\pi}{2}", u.X(H), u.t + u.h + 17, C["ink-faint"], "center", 13);
      mtext(c, "x", v.l + v.w, v.Y(0) - 7, C["ink-faint"], "right", 14); mtext(c, "\\theta", u.l + u.w, u.Y(0) - 7, C["ink-faint"], "right", 14);
      mtext(c, "\\text{in }x\\text{: under the semicircle}", v.l, v.t - 10, C["ink-soft"], "left", 13);
      mtext(c, "\\text{in }\\theta\\text{: under }r^2\\cos^2\\theta", u.l, u.t - 10, C["ink-soft"], "left", 13);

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
        mtext(c, "\\tfrac{r^2}{2}", u.X(-H) + 7, u.Y(mid) - 7, C.ink, "left", 13);
        mtext(c, "\\text{the box: }\\pi\\text{ by }r^2", u.X(0), u.Y(r * r) - 7, C["ink-soft"], "center", 13);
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
        mtext(c, "\\text{width }r\\cos\\theta\\,\\Delta\\theta", v.X((x0 + x1) / 2), v.t + v.h + 30, C.rise);
        mtext(c, "\\text{height }r\\cos\\theta", v.X((x0 + x1) / 2), v.Y(y) - 8, C.rise);
        mtext(c, "\\text{width }\\Delta\\theta", u.X(t), u.t + u.h + 30, C.rise);
        mtext(c, "\\text{height }r^2\\cos^2\\theta", u.X(clamp(t, -0.8, 0.8)), u.Y(g(t)) - 8, C.rise);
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
        mtext(c, "\\theta", v.X(0) + 10, v.Y(0) - 31, C.rise);
        mtext(c, "r", v.X(x / 2) - 10, v.Y(y / 2) - 2, C.rise);
        mtext(c, "x = r\\sin\\theta", v.X(x / 2), v.t + v.h + 30, C.rise);
        mtext(c, "r\\cos\\theta", v.X(x) + 8, v.Y(y / 2), C.rise, "left");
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

  // ======== Figure 2: reference triangles, following the worked examples ========
  (() => {
    const canvas = $("demo-tri-canvas"), tIn = $("tri-t");
    // each mode: which sides the substitution names (var, con), which Pythagoras gives (found), and what is read off
    const modes = {
      ex1: {
        v: "z", a: 4, hyp: "found", opp: "var", adj: "con", use: ["opp", "hyp"],
        sides: t => { const z = 4 * Math.tan(t); return { adj: [4, "4"], opp: [z, `z = ${z.toFixed(2)}`], hyp: [Math.hypot(4, z), "\\sqrt{z^2 + 16}", Math.hypot(4, z)] }; },
        tex: [`z = 4\\tan\\theta \\quad\\Longrightarrow\\quad \\tan\\theta = ${"\\frac{z}{4}"} = \\frac{\\text{opposite}}{\\text{adjacent}}`,
              `\\text{hypotenuse} = \\sqrt{z^2 + 16}`,
              `\\sin\\theta = \\frac{\\text{opposite}}{\\text{hypotenuse}} = \\frac{z}{\\sqrt{z^2 + 16}}`,
              `-\\frac{1}{48\\sin^3\\theta} + C = -\\frac{(z^2 + 16)^{3/2}}{48z^3} + C`],
        note: ["Example 1 ended with \\(-\\dfrac{1}{48\\sin^3\\theta}\\), but the question was asked in \\(z\\). The substitution itself names two sides of a right triangle.",
               "The third side comes from the Pythagorean theorem. It is exactly the square root we started with.",
               "Example 1 needs \\(\\sin\\theta\\): read it off the two highlighted sides.",
               "Put it into the answer. Drag \\(\\theta\\): the sides change with \\(z\\), the relationship does not."]
      },
      ex2: {
        v: "x", a: Math.SQRT2, hyp: "con", opp: "var", adj: "found", use: ["opp", "hyp"],
        sides: t => { const x = Math.SQRT2 * Math.sin(t), r = Math.SQRT2 * Math.cos(t); return { adj: [r, "\\sqrt{2 - x^2}", r], opp: [x, `x = ${x.toFixed(2)}`], hyp: [Math.SQRT2, "\\sqrt2"] }; },
        tex: [`x = \\sqrt2\\sin\\theta \\quad\\Longrightarrow\\quad \\sin\\theta = \\frac{x}{\\sqrt2} = \\frac{\\text{opposite}}{\\text{hypotenuse}}`,
              `\\text{adjacent} = \\sqrt{2 - x^2}`,
              `\\theta = \\arcsin\\Big(\\frac{x}{\\sqrt2}\\Big)`,
              `\\theta + C = \\arcsin\\Big(\\frac{x}{\\sqrt2}\\Big) + C`],
        note: ["Example 2 ended with \\(\\theta + C\\). To return to \\(x\\), start from the substitution: it names the opposite side and the hypotenuse.",
               "The third side is \\(\\sqrt{2 - x^2}\\), the square root in the integral.",
               "Here we only need \\(\\theta\\) itself, so the two sides we started with are enough.",
               "Put it into the answer. Drag \\(\\theta\\): the hypotenuse stays \\(\\sqrt2\\) while \\(x\\) changes."]
      },
      sec: {
        v: "x", a: 2, hyp: "var", opp: "found", adj: "con", use: ["opp", "adj"],
        sides: t => { const x = 2 / Math.cos(t), r = 2 * Math.tan(t); return { adj: [2, "2"], opp: [r, "\\sqrt{x^2 - 4}", r], hyp: [x, `x = ${x.toFixed(2)}`] }; },
        tex: [`x = 2\\sec\\theta \\quad\\Longrightarrow\\quad \\cos\\theta = \\frac{2}{x} = \\frac{\\text{adjacent}}{\\text{hypotenuse}}`,
              `\\text{opposite} = \\sqrt{x^2 - 4}`,
              `\\tan\\theta = \\frac{\\sqrt{x^2 - 4}}{2}`,
              `\\sqrt{x^2 - 4} = 2\\tan\\theta, \\qquad \\theta = \\operatorname{arcsec}\\Big(\\frac x2\\Big)`],
        note: ["The third substitution (with \\(a = 2\\)). A secant puts \\(x\\) on the hypotenuse.",
               "Pythagoras gives the opposite side, which is the square root.",
               "Any trigonometric function of \\(\\theta\\) can now be read off. For example, \\(\\tan\\theta\\).",
               "These two facts turn an answer in \\(\\theta\\) back into \\(x\\)."]
      }
    };
    let mode = "ex1";
    const S = steps($("demo-tri"), {
      names: ["The substitution", "Pythagoras", "Read off", "Back to x"], dur: [2.4, 1.6, 1.4, 1.4], formula: true, redraw: () => redraw(),
      drive: { input: tIn, value: (st, t) => (st === 0 ? 0.4 + 0.35 * ease(t) : 0.75).toFixed(3) }
    });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), t = +tIn.value, m = modes[mode], sd = m.sides(t), { st, t: q } = S;
      c.clearRect(0, 0, w, h);
      const narrow = w < 560, fs = narrow ? 14 : 17, A = sd.adj[0], O = sd.opp[0];
      const s = Math.min((w - (narrow ? 150 : 240)) / A, (h - 74) / O);
      const x0 = (w - A * s) / 2 - (narrow ? 46 : 40), y0 = h - 36;
      const P = [x0, y0], R = [x0 + A * s, y0], Q = [x0 + A * s, y0 - O * s], ends = { adj: [P, R], opp: [R, Q], hyp: [P, Q] };
      const colorOf = k => (m[k] === "var" ? C.accent : m[k] === "found" ? C.rise : C.ink);
      // faint fill, then the three sides
      c.fillStyle = C.accent; c.globalAlpha = 0.07; c.beginPath(); c.moveTo(...P); c.lineTo(...R); c.lineTo(...Q); c.closePath(); c.fill(); c.globalAlpha = 1;
      const used = k => st < 2 || m.use.includes(k);
      ["adj", "opp", "hyp"].forEach(k => {
        const [p, r] = ends[k];
        if (m[k] === "found" && st <= 1) {                     // unknown, then drawn in
          c.strokeStyle = C["ink-faint"]; c.lineWidth = 2; c.setLineDash([6, 6]); line(c, p[0], p[1], r[0], r[1]); c.setLineDash([]);
          if (st === 0) return;
          const e = ease(q); c.strokeStyle = C.rise; c.lineWidth = 4;
          line(c, p[0], p[1], p[0] + (r[0] - p[0]) * e, p[1] + (r[1] - p[1]) * e); return;
        }
        c.strokeStyle = colorOf(k); c.lineWidth = used(k) ? (st >= 2 ? 6 : 4) : 2; c.globalAlpha = used(k) ? 1 : 0.35;
        line(c, p[0], p[1], r[0], r[1]); c.globalAlpha = 1;
      });
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.strokeRect(R[0] - 13, R[1] - 13, 13, 13);
      c.strokeStyle = C.ink; c.lineWidth = 1.4; c.beginPath(); c.arc(x0, y0, 34, -t, 0); c.stroke();
      mtext(c, "\\theta", x0 + 45 * Math.cos(t / 2), y0 - 45 * Math.sin(t / 2) + 5, C.ink, "left", fs);
      const text = k => (m[k] === "found" && (st === 0 || (st === 1 && q < 0.6)) ? "?" : sd[k][2] !== undefined ? `${sd[k][1]} = ${sd[k][2].toFixed(2)}` : sd[k][1]);
      const col = k => (m[k] === "found" && st === 0 ? C["ink-faint"] : colorOf(k));
      mtext(c, text("adj"), (x0 + R[0]) / 2, y0 + fs + 9, col("adj"), "center", fs);
      mtext(c, text("opp"), R[0] + 12, (R[1] + Q[1]) / 2 + 5, col("opp"), "left", fs);
      mtext(c, text("hyp"), (x0 + Q[0]) / 2 - 15 * Math.sin(t), (y0 + Q[1]) / 2 - 15 * Math.cos(t) + 0.35 * fs, col("hyp"), "center", fs, -t);   // lies along it
      $("tri-t-out").textContent = t.toFixed(2);
      rich($("tri-note"), m.note[st]);
      S.labels(["two sides", "the third side", "the ratio you need", `in \\(${m.v}\\)`]);
      S.formula(st === 3 ? hot(m.tex[3]) : m.tex[st]);
    });
    $("tri-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-s]"); if (!b) return;
      mode = b.dataset.s;
      $("tri-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      S.run = null; S.manual = false; S.st = 0; S.t = 1; S.sync();
    });
    $("tri-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.st = 0; S.sync();
  })();

  // ======== Figure 3: partial fractions, stacking the signed pieces at one x ========
  (() => {
    const canvas = $("demo-pf-canvas"), xIn = $("pf-x"), on = [true, true, true];
    const f = x => (4 * x * x - 7 * x - 12) / (x * (x + 2) * (x - 3));
    const terms = [x => 2 / x, x => 1.8 / (x + 2), x => 0.2 / (x - 3)], poles = [-2, 0, 3];
    const tex = ["\\frac{2}{x}", "\\frac{9/5}{x + 2}", "\\frac{1/5}{x - 3}"], names = ["\\dfrac{2}{x}", "\\dfrac{9/5}{x+2}", "\\dfrac{1/5}{x-3}"];
    const buttons = [...document.querySelectorAll("#pf-terms button[data-k]")];
    const clear = x => poles.reduce((u, p) => (Math.abs(u - p) < 0.08 ? p + (u < p ? -0.08 : 0.08) : u), x);
    let toggled = false, seen = -1, geo = null;
    const slide = t => {                                     // 1, down to near 0, across to near 3, back to 1
      const legs = [[1, 0.25], [0.25, 2.88], [2.88, 1]], cut = [0, 0.25, 0.78, 1];
      const i = t < cut[1] ? 0 : t < cut[2] ? 1 : 2;
      return legs[i][0] + (legs[i][1] - legs[i][0]) * ease((t - cut[i]) / (cut[i + 1] - cut[i]));
    };
    const S = steps($("demo-pf"), {
      names: ["One fraction", "First piece", "Second piece", "Third piece", "Slide x"], dur: [1.2, 1.4, 1.4, 1.4, 7], formula: true, redraw: () => redraw(),
      drive: { input: xIn, value: (st, t) => (st === 4 ? slide(t) : 1).toFixed(2) }
    });
    const graph = (c, v, fn) => {                            // break the curve at each pole
      const cuts = [v.x0, ...poles, v.x1];
      for (let i = 0; i < cuts.length - 1; i++) {
        const pts = sample(x => [x, fn(x)], cuts[i] + 1e-3, cuts[i + 1] - 1e-3, 400).filter(([, y]) => Math.abs(y) < 60);
        if (pts.length > 1) path(c, v, pts);
      }
    };
    const redraw = view(canvas, () => {
      const { st, t } = S, x = clear(+xIn.value);
      if (st !== seen) { toggled = false; seen = st; }       // a new stage takes over from hand-toggled pieces
      if (!toggled) [0, 1, 2].forEach(k => { on[k] = st > k; });
      buttons.forEach((b, k) => b.setAttribute("aria-pressed", on[k]));
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const narrow = w < 640;
      const gr = narrow ? [34, 26, w - 46, h * 0.5 - 40] : [38, 28, (w - 38) * 0.56, h - 58];
      const br = narrow ? [34, h * 0.5 + 24, w - 46, h * 0.5 - 56] : [gr[0] + gr[2] + 56, 28, w - gr[0] - gr[2] - 68, h - 58];
      const v = axes(c, gr, [-5, 6, -6, 6], "x", [1, 2]);
      const bv = axes(c, br, [0.2, 4.2, -6, 6], "", [99, 2]);
      geo = v;
      mtext(c, "\\text{the graph}", v.l, v.t - 10, C["ink-soft"], "left", 13);
      mtext(c, `\\text{the pieces at }x = ${x.toFixed(2)}`, bv.l, bv.t - 10, C["ink-soft"], "left", 13);
      const newest = !toggled && st >= 1 && st <= 3 ? st - 1 : -1, grow = k => (k === newest ? ease(t) : 1);
      const sum = u => terms.reduce((s, g, k) => s + (on[k] ? g(u) : 0), 0);

      // the graph
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      c.setLineDash([3, 5]); poles.forEach(p => line(c, v.X(p), v.t, v.X(p), v.t + v.h)); c.setLineDash([]);
      c.strokeStyle = C.rise;
      terms.forEach((g, k) => { if (!on[k]) return; c.lineWidth = k === newest ? 2.4 : 1.3; c.globalAlpha = k === newest ? grow(k) : 0.45; graph(c, v, g); });
      c.globalAlpha = 0.3; c.lineWidth = 5; c.strokeStyle = C.ink; graph(c, v, f); c.globalAlpha = 1;
      if (on.some(Boolean)) { c.lineWidth = 2; c.strokeStyle = C.accent; graph(c, v, sum); }
      c.strokeStyle = C.ink; c.lineWidth = 1.2; line(c, v.X(x), v.t, v.X(x), v.t + v.h);
      c.restore();
      const inY = y => Math.max(-6, Math.min(6, y));
      if (on.some(Boolean)) dot(c, v.X(x), v.Y(inY(sum(x))), 5, C.accent);
      dot(c, v.X(x), v.Y(inY(f(x))), 3, C.ink);

      // the bars: each piece starts where the last one stopped
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, bv.l, bv.Y(0), bv.l + bv.w, bv.Y(0));
      const bw = Math.min(46, bv.w / 4 * 0.6), mid = i => bv.X(i + 0.7);
      const column = (i, from, to, color, alpha) => {
        const y0 = bv.Y(inY(from)), y1 = bv.Y(inY(to));
        c.fillStyle = color; c.globalAlpha = alpha; c.fillRect(mid(i) - bw / 2, Math.min(y0, y1), bw, Math.abs(y1 - y0)); c.globalAlpha = 1;
        c.strokeStyle = color; c.lineWidth = 1.5; c.strokeRect(mid(i) - bw / 2, Math.min(y0, y1), bw, Math.abs(y1 - y0));
        if (Math.abs(to) > 6) say(c, to > 0 ? "▲ off scale" : "▼", mid(i), to > 0 ? bv.t + 11 : bv.t + bv.h - 4, color, "center", 11);
      };
      const signed = y => `${y >= 0 ? "+" : "−"}${Math.abs(y).toFixed(2)}`;
      let run = 0;
      terms.forEach((g, k) => {
        mtext(c, names[k], mid(k), bv.t + bv.h + 20, on[k] ? C.rise : C["ink-faint"], "center", narrow ? 12 : 14);
        if (!on[k]) return;
        const val = g(x), end = run + val * grow(k);
        column(k, run, end, C.rise, 0.4);
        if (k < 2) { c.strokeStyle = C["ink-faint"]; c.setLineDash([3, 3]); line(c, mid(k) + bw / 2, bv.Y(inY(end)), mid(k + 1) - bw / 2, bv.Y(inY(end))); c.setLineDash([]); }
        const top = Math.min(bv.Y(inY(run)), bv.Y(inY(end)));
        say(c, signed(val), mid(k), Math.max(bv.t + 24, top - 6), C.rise, "center", 13);
        run = end;
      });
      say(c, "sum", mid(3), bv.t + bv.h + 16, on.some(Boolean) ? C.accent : C["ink-faint"], "center", narrow ? 11 : 13);
      if (on.some(Boolean)) {
        column(3, 0, run, C.accent, 0.4);
        say(c, run.toFixed(2), mid(3), Math.max(bv.t + 24, Math.min(bv.Y(inY(run)), bv.Y(0)) - 6), C.accent, "center", 13);
      }
      const target = f(x);                                   // where the sum has to end up
      if (Math.abs(target) <= 6) {
        c.strokeStyle = C.ink; c.lineWidth = 2.5; line(c, mid(3) - bw / 2 - 5, bv.Y(target), mid(3) + bw / 2 + 5, bv.Y(target));
      } else say(c, `mark: ${target.toFixed(1)} ${target > 0 ? "▲" : "▼"}`, mid(3), target > 0 ? bv.t + 11 : bv.t + bv.h - 6, C.ink, "center", 12);

      $("pf-x-out").textContent = x.toFixed(2);
      const n = on.filter(Boolean).length, short = f(x) - sum(x);
      rich($("pf-note"), [
        `One awkward fraction: at \\(x = ${x.toFixed(2)}\\) it equals \\(${f(x).toFixed(2)}\\) (the black mark on the right). Which simple pieces make up that number? There is one for each factor of the denominator.`,
        `\\(\\tfrac2x\\) gets part of the way. It is the piece that blows up at \\(x = 0\\).`,
        `\\(\\tfrac{9/5}{x + 2}\\) starts where the first stopped. It takes care of the asymptote at \\(x = -2\\).`,
        `\\(\\tfrac{1/5}{x - 3}\\) is ${x < 3 ? "negative here, so it comes back down" : "positive here, so it goes up"}, and lands exactly on the mark.`,
        `Slide \\(x\\): the stack always lands on the mark. Near \\(0\\) almost all of it is \\(\\tfrac2x\\); near \\(3\\) the small third piece takes over.`
      ][st] + (toggled && n < 3 ? ` Selected pieces fall short of the mark by \\(${short.toFixed(2)}\\).` : ""));
      S.labels(["the target", "\\(\\tfrac2x\\)", "\\(+\\,\\tfrac{9/5}{x + 2}\\)", "\\(+\\,\\tfrac{1/5}{x - 3}\\)", "every \\(x\\)"]);
      const parts = [0, 1, 2].filter(k => on[k]).map(k => (k === newest ? hot(tex[k]) : tex[k]));
      S.formula(`\\frac{4x^2 - 7x - 12}{x(x + 2)(x - 3)} ${n === 3 ? "=" : n ? "\\ne" : "= \;?"} ${parts.join(" + ")}${n && n < 3 ? " + \\cdots" : ""}`);
    });
    // drag across the graph to move x
    canvas.style.touchAction = "pan-y";
    const drag = e => {
      const r = canvas.getBoundingClientRect(), px = e.clientX - r.left, py = e.clientY - r.top;
      if (!geo || py < geo.t || py > geo.t + geo.h) return false;
      xIn.value = clear(Math.max(-5, Math.min(6, geo.x0 + ((px - geo.l) / geo.w) * (geo.x1 - geo.x0)))).toFixed(2);
      S.run = null; S.manual = true; redraw(); return true;
    };
    canvas.addEventListener("pointerdown", e => { if (drag(e)) canvas.setPointerCapture(e.pointerId); });
    canvas.addEventListener("pointermove", e => { if (canvas.hasPointerCapture(e.pointerId)) drag(e); });
    $("pf-terms").addEventListener("click", e => {
      const b = e.target.closest("button[data-k]"); if (!b) return;
      const k = +b.dataset.k; on[k] = !on[k]; toggled = true; S.run = null; redraw();
    });
    S.st = 0; S.sync();
  })();
})();
