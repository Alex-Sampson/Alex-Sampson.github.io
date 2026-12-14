// Calculus II, Lecture 1: integration by parts as areas; two antiderivatives that differ by a constant. Both in stages.
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const shade = (c, v, pts, color, alpha = 0.22) => {
    c.fillStyle = color; c.globalAlpha = alpha; c.beginPath();
    pts.forEach(([x, y], i) => (i ? c.lineTo(v.X(x), v.Y(y)) : c.moveTo(v.X(x), v.Y(y))));
    c.closePath(); c.fill(); c.globalAlpha = 1;
  };

  // ======== Figure 1: ∫u dv + ∫v du = uv ========
  (() => {
    const canvas = $("demo-parts-canvas"), bIn = $("parts-b");
    const pre = {
      ln: { a: 1, lo: 1, hi: 8, u: Math.log, v: x => x, box: [0, 2.3, 0, 8.6], step: [0.5, 1],
            vdu: b => b - 1, udv: b => b * Math.log(b) - b + 1, ut: "\\ln x", vt: "x", at: "1",
            tex: "\\int_1^b \\ln x\\,dx = b\\ln b - \\int_1^b x\\cdot\\tfrac1x\\,dx" },
      xe: { a: 0, lo: 0, hi: 2, u: x => x, v: Math.exp, box: [0, 2.2, 0, 7.9], step: [0.5, 1],
            vdu: b => Math.exp(b) - 1, udv: b => (b - 1) * Math.exp(b) + 1, ut: "x", vt: "e^x", at: "0",
            tex: "\\int_0^b x e^x\\,dx = b e^b - \\int_0^b e^x\\,dx" },
    };
    let cur = pre.ln;
    const fmt = q => q.toFixed(3);
    const S = steps($("demo-parts"), { names: ["The curve", "Below", "Left", "Together"], dur: [2, 2, 2, 1.6], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = cur, b = p.lo + (p.hi - p.lo) * +bIn.value, { st, t } = S;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], p.box, "u", p.step);
      mtext(c, "v", v.l + 6, v.t + 12, C["ink-faint"], "left", 13);
      // 1 · the point (u(x), v(x)) traces a curve as x runs from a to b
      const reach = st === 0 ? p.a + (b - p.a) * ease(t) : b;
      const curve = sample(x => [p.u(x), p.v(x)], p.a, Math.max(reach, p.a + 1e-6));
      const ua = p.u(p.a), va = p.v(p.a), ub = p.u(b), vb = p.v(b);
      // 2 · below the curve, down to the u-axis: the integral of v du, swept left to right
      if (st >= 1) {
        const q = st === 1 ? ease(t) : 1, part = sample(x => [p.u(x), p.v(x)], p.a, p.a + (b - p.a) * Math.max(q, 1e-4));
        shade(c, v, [[ua, 0], ...part, [part[part.length - 1][0], 0]], C.rise, st === 3 ? 0.3 : 0.24);
      }
      // 3 · left of the curve, across to the v-axis: the integral of u dv, swept bottom to top
      if (st >= 2) {
        const q = st === 2 ? ease(t) : 1, part = sample(x => [p.u(x), p.v(x)], p.a, p.a + (b - p.a) * Math.max(q, 1e-4));
        shade(c, v, [[0, va], ...part, [0, part[part.length - 1][1]]], C.accent, st === 3 ? 0.3 : 0.24);
      }
      // 4 · together they fill the rectangle u(b) by v(b)
      if (st === 3) {
        c.strokeStyle = C.ink; c.lineWidth = 2; c.globalAlpha = ease(t);
        c.strokeRect(v.X(0), v.Y(vb), v.X(ub) - v.X(0), v.Y(0) - v.Y(vb)); c.globalAlpha = 1;
      } else if (st >= 1) {
        c.strokeStyle = C["ink-soft"]; c.lineWidth = 1; c.setLineDash([4, 4]);
        line(c, v.X(0), v.Y(vb), v.X(ub), v.Y(vb)); line(c, v.X(ub), v.Y(0), v.X(ub), v.Y(vb)); c.setLineDash([]);
      }
      c.strokeStyle = C["ink-faint"]; c.globalAlpha = 0.6; path(c, v, sample(x => [p.u(x), p.v(x)], p.a, p.hi)); c.globalAlpha = 1;
      c.strokeStyle = C.ink; c.lineWidth = 2.4; path(c, v, curve);
      const [ue, ve] = curve[curve.length - 1];
      dot(c, v.X(ua), v.Y(va), 4.5, C.ink); dot(c, v.X(ue), v.Y(ve), 5.5, C.accent);
      $("parts-b-out").textContent = b.toFixed(2);
      const A = p.udv(b), B = p.vdu(b), U = `u = ${p.ut}`, Vv = `v = ${p.vt}`;
      rich($("parts-note"), [
        `Plot the point \\((u, v) = (${p.ut}, ${p.vt})\\) as \\(x\\) runs from \\(a = ${p.at}\\) to \\(b = ${b.toFixed(2)}\\). Both \\(u\\) and \\(v\\) increase, so the point moves up and to the right.`,
        `The area between the curve and the \\(u\\)-axis is \\(\\int v\\,du = ${fmt(B)}\\): heights \\(v\\), widths \\(du\\).`,
        `The area between the curve and the \\(v\\)-axis is \\(\\int u\\,dv = ${fmt(A)}\\): lengths \\(u\\), thicknesses \\(dv\\).`,
        `Together the two areas fill the rectangle of width \\(u(b)\\) and height \\(v(b)\\) (the curve starts on the \\(v\\)-axis, where \\(u = 0\\)). So \\(${p.tex}\\): \\(${fmt(A)} = ${fmt(ub * vb)} - ${fmt(B)}\\).`
      ][st]);
      S.labels([`\\((u, v)\\) as \\(x\\) runs`, "\\(\\int v\\,du\\)", "\\(\\int u\\,dv\\)", "\\(\\int u\\,dv + \\int v\\,du = uv\\)"]);
      S.formula([
        `${hot(`\\underbrace{${U}}_{\\text{across}}`)},\\quad ${hot(`\\underbrace{${Vv}}_{\\text{up}}`)},\\qquad ${p.at} \\le x \\le ${b.toFixed(2)}`,
        `${hot(`\\underbrace{\\int v\\,du}_{\\text{below}} = ${fmt(B)}`)}`,
        `\\underbrace{\\int v\\,du}_{\\text{below}} = ${fmt(B)},\\qquad ${hot(`\\underbrace{\\int u\\,dv}_{\\text{left}} = ${fmt(A)}`)}`,
        `\\int u\\,dv = ${hot(`\\underbrace{uv\\,\\Big|_{${p.at}}^{${b.toFixed(2)}}}_{\\text{rectangle}}`)} - \\int v\\,du \\qquad ${fmt(A)} = ${fmt(ub * vb)} - ${fmt(B)}`
      ][st]);
    });
    bIn.addEventListener("input", () => S.settle());
    $("parts-pre").addEventListener("click", e => {
      const btn = e.target.closest("button[data-p]"); if (!btn) return;
      cur = pre[btn.dataset.p];
      $("parts-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === btn));
      S.settle();
    });
    $("parts-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.st = 3; S.sync();
  })();

  // ======== Figure 2: two antiderivatives of cos^3 sin^5 ========
  (() => {
    const canvas = $("demo-two-canvas"), tIn = $("two-t");
    const F1 = t => -(Math.cos(t) ** 4) / 4 + Math.cos(t) ** 6 / 3 - Math.cos(t) ** 8 / 8;
    const F2 = t => Math.sin(t) ** 6 / 6 - Math.sin(t) ** 8 / 8;
    const TAU = 2 * Math.PI;
    const S = steps($("demo-two"), {
      names: ["Two answers", "The gap", "Shift by C"], dur: [2.4, 4, 1.8], formula: true, redraw: () => redraw(),
      drive: { input: tIn, value: (st, t) => (st === 1 ? 0.3 + 5.7 * ease(t) : 1.2).toFixed(2) }
    });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), t = +tIn.value, { st, t: q } = S;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [54, 10, w - 68, h - 34], [0, TAU, -0.05, 0.05], "θ", [Math.PI / 2, 0.025]);
      c.strokeStyle = C["ink-faint"]; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      const reach = st === 0 ? TAU * ease(q) : TAU, lift = st === 2 ? ease(q) / 24 : 0;
      c.lineWidth = 2.2; c.strokeStyle = C.rise; path(c, v, sample(s => [s, F2(s)], 0, Math.max(reach, 1e-3), 500));
      c.strokeStyle = C.fall; path(c, v, sample(s => [s, F1(s) + lift], 0, Math.max(reach, 1e-3), 500));
      if (st === 1) {
        c.strokeStyle = C.accent; c.lineWidth = 2; line(c, v.X(t), v.Y(F2(t)), v.X(t), v.Y(F1(t)));
        dot(c, v.X(t), v.Y(F2(t)), 5, C.rise); dot(c, v.X(t), v.Y(F1(t)), 5, C.fall);
      }
      $("two-t-out").textContent = t.toFixed(2);
      rich($("two-note"), [
        "Two ways of working the same integral give two answers that look nothing alike (one in powers of \\(\\sin\\theta\\), one in powers of \\(\\cos\\theta\\)). Yet their graphs have the same shape.",
        `At \\(\\theta = ${t.toFixed(2)}\\): \\(${F2(t).toFixed(5)}\\) and \\(${F1(t).toFixed(5)}\\); the gap is \\(${(F2(t) - F1(t)).toFixed(5)} = \\tfrac{1}{24}\\), and it is the same for every \\(\\theta\\).`,
        "Raise the lower curve by \\(\\tfrac1{24}\\) and the two coincide. Both are correct: antiderivatives of the same function differ by a constant, which is what the \\(+\\,C\\) is for."
      ][st]);
      S.labels(["same shape", "a constant gap", "\\(F_2 = F_1 + \\tfrac1{24}\\)"]);
      S.formula([
        `${hot("\\underbrace{\\tfrac16\\sin^6\\theta - \\tfrac18\\sin^8\\theta}_{F_2}")}\\quad\\text{and}\\quad ${hot("\\underbrace{-\\tfrac14\\cos^4\\theta + \\tfrac13\\cos^6\\theta - \\tfrac18\\cos^8\\theta}_{F_1}")}`,
        `F_2(\\theta) - F_1(\\theta) = ${hot(`\\underbrace{${(F2(t) - F1(t)).toFixed(5)}}_{\\theta = ${t.toFixed(2)}}`)} = \\tfrac{1}{24}`,
        `F_2 = F_1 + ${hot("\\underbrace{\\tfrac{1}{24}}_{C}")}\\qquad F_1' = F_2' = \\cos^3\\theta\\sin^5\\theta`
      ][st]);
    });
    S.st = 1; S.sync();
  })();
})();

// Why cos^2 averages one half: what is above the curve is the same shape as what is below it
(() => {
  const { $, C, fit, axes, line, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const PI = Math.PI;
  const canvas = $("demo-square-avg-canvas");
  const cos2 = q => Math.cos(q) ** 2, sin2 = q => Math.sin(q) ** 2;
  const S = steps($("demo-square-avg"), { names: ["Below the curve", "Above the curve", "Same shape", "So, half"], dur: [2.4, 2, 4, 3], formula: true, redraw: () => redraw() });

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), { st, t } = S, e = ease(t);
    c.clearRect(0, 0, w, h);
    const v = axes(c, [38, 24, w - 52, h - 56], [0, PI, 0, 1.16], "θ", [PI / 4, 0.5]);
    const xs = Array.from({ length: 241 }, (_, i) => PI * i / 240);
    const region = (lo, hi, upTo, col, alpha) => {                   // the region between two heights
      const some = xs.filter(q => q <= upTo + 1e-9); if (some.length < 2) return;
      c.beginPath(); some.forEach((q, i) => (i ? c.lineTo(v.X(q), v.Y(hi(q))) : c.moveTo(v.X(q), v.Y(hi(q)))));
      some.slice().reverse().forEach(q => c.lineTo(v.X(q), v.Y(lo(q)))); c.closePath();
      c.globalAlpha = alpha; c.fillStyle = col; c.fill(); c.globalAlpha = 1;
    };
    const curve = (f, col, width) => { c.strokeStyle = col; c.lineWidth = width; path(c, v, xs.map(q => [q, f(q)])); };
    const zero = () => 0, one = () => 1;
    c.strokeStyle = C.ink; c.lineWidth = 1.4; c.strokeRect(v.X(0), v.Y(1), v.X(PI) - v.X(0), v.Y(0) - v.Y(1));
    mtext(c, "\\text{a box of area } \\pi \\times 1", v.X(PI) - 4, v.Y(1) - 8, C["ink-soft"], "right", 14);

    if (st < 3) region(zero, cos2, st === 0 ? PI * e : PI, C.rise, 0.3);
    if (st === 1) region(cos2, one, PI * e, C.accent, 0.3);
    if (st === 2) {
      region(cos2, one, PI, C.accent, 0.1);                           // where it came from
      // a copy of the upper region drops to the floor, then slides a quarter turn to the right
      const drop = ease(clamp(t / 0.4)), s = (PI / 2) * ease(clamp((t - 0.45) / 0.5));
      const base = q => (1 - drop) * cos2(q), top = q => base(q) + sin2(q - s);
      region(base, top, PI, C.accent, 0.34);
      c.strokeStyle = C.accent; c.lineWidth = 2; path(c, v, xs.map(q => [q, top(q)]));
    }
    if (st === 3) {                                                   // the bumps above 1/2 fill the dips below
      const half = () => 0.5;
      region(zero, q => Math.min(cos2(q), 0.5), PI, C.rise, 0.3);
      const excess = q => Math.max(cos2(q), 0.5);
      const move = ease(clamp((t - 0.25) / 0.65));
      region(half, q => 0.5 + (excess(q) - 0.5) * (1 - move), PI, C.rise, 0.55);
      // each bump reappears upside down in the dip, a quarter turn away
      region(q => 0.5 - Math.max(0, cos2(q - PI / 2) - 0.5) * move, half, PI, C.rise, 0.55);
      c.strokeStyle = C.accent; c.lineWidth = 2; c.setLineDash([7, 5]); line(c, v.X(0), v.Y(0.5), v.X(PI), v.Y(0.5)); c.setLineDash([]);
      mtext(c, "\\text{average } \\tfrac12", v.X(PI / 2), v.Y(0.5) - 9, C.accent, "center", 15);
    }
    curve(cos2, C.rise, 2.6);
    mtext(c, "y = \\cos^2\\theta", v.X(0.52), v.Y(cos2(0.52)) - 6, C.rise, "left", 15);
    if (st === 1) mtext(c, "\\sin^2\\theta", v.X(PI / 2), v.Y(0.62), C.accent, "center", 16);

    rich($("square-avg-note"), [
      "How much of the box lies under \\(\\cos^2\\theta\\)? The curve is not a shape with an area formula.",
      "What is left above has height \\(1 - \\cos^2\\theta = \\sin^2\\theta\\). The two pieces fill the box: together, area \\(\\pi\\).",
      "Drop the upper piece to the floor and slide it a quarter turn, wrapping around. It lands exactly on the lower piece, since \\(\\sin^2(\\theta - \\tfrac\\pi2) = \\cos^2\\theta\\).",
      "Two equal pieces in a box of area \\(\\pi\\): each is \\(\\tfrac\\pi2\\). The curve averages \\(\\tfrac12\\), with bumps above that exactly fill the dips: \\(\\cos^2\\theta = \\tfrac12 + \\tfrac12\\cos 2\\theta\\)."
    ][st]);
    S.labels(["\\(\\cos^2\\theta\\)", "\\(\\sin^2\\theta\\)", "a shift by \\(\\tfrac\\pi2\\)", "\\(\\tfrac\\pi2\\)"]);
    S.formula([
      `\\int_0^{\\pi}\\cos^2\\theta\\,d\\theta = ${hot("\\,?")}`,
      `\\int_0^{\\pi}\\cos^2\\theta\\,d\\theta + \\int_0^{\\pi}${hot("\\sin^2\\theta")}\\,d\\theta = \\pi`,
      `\\int_0^{\\pi}\\sin^2\\theta\\,d\\theta = ${hot("\\int_0^{\\pi}\\cos^2\\theta\\,d\\theta")}`,
      `\\int_0^{\\pi}\\cos^2\\theta\\,d\\theta = ${hot("\\tfrac{\\pi}{2}")}, \\qquad \\cos^2\\theta = \\tfrac12 + \\tfrac12\\cos 2\\theta`
    ][st]);
  });
  S.st = 0; S.sync();
})();

// Example 2: two integrations by parts lead back to the start, with a minus sign
(() => {
  const { $, C, fit, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const R = String.raw;
  const canvas = $("demo-loop-canvas");
  const S = steps($("demo-loop"), { names: ["Start", "First pass", "Second pass", "Solve"], dur: [1.5, 3, 3, 2.5], formula: true, redraw: () => redraw() });
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), { st, t } = S, e = ease(t);
    c.clearRect(0, 0, w, h);
    const cx = w / 2, top = 46, bottom = h - 50, dx = Math.min(w * 0.22, 130);
    const node = (y, tex, on) => {
      c.fillStyle = C.card; c.strokeStyle = on ? C.accent : C["ink-faint"]; c.lineWidth = on ? 2.4 : 1.2;
      c.beginPath(); c.roundRect(cx - 92, y - 28, 184, 56, 6); c.fill(); c.stroke();
      mtext(c, tex, cx, y + 6, C.ink, "center", 15);
    };
    const arrow = (side, k, col) => {                     // a curved arrow from one box to the other, drawn up to k
      const y0 = side < 0 ? top + 28 : bottom - 28, y1 = side < 0 ? bottom - 28 : top + 28, x0 = cx + side * 40;
      const B = s => [(1 - s) ** 2 * x0 + 2 * s * (1 - s) * (cx + side * dx) + s * s * x0, (1 - s) ** 2 * y0 + 2 * s * (1 - s) * (y0 + y1) / 2 + s * s * y1];
      if (k <= 0) return;
      c.strokeStyle = col; c.lineWidth = 2.4; c.beginPath();
      for (let i = 0; i <= 60; i++) { const [x, y] = B(k * i / 60); i ? c.lineTo(x, y) : c.moveTo(x, y); }
      c.stroke();
      const [x, y] = B(k), [px, py] = B(Math.max(0, k - 0.04)), ang = Math.atan2(y - py, x - px);
      c.fillStyle = col; c.beginPath(); c.moveTo(x, y);
      for (const s of [-0.45, 0.45]) c.lineTo(x - 11 * Math.cos(ang + s), y - 11 * Math.sin(ang + s));
      c.closePath(); c.fill();
    };
    const k1 = st === 0 ? 0 : st === 1 ? clamp(t / 0.7) : 1, k2 = st < 2 ? 0 : st === 2 ? clamp(t / 0.7) : 1;
    arrow(-1, k1, C.rise); arrow(1, k2, C.accent);
    const mid = (top + bottom) / 2, side = Math.min(dx / 2 + 24, w / 2 - 62);
    if (k1 >= 1) {
      mtext(c, R`-e^x\cos x`, cx - side - 8, mid - 6, C.rise, "right", 15);
      mtext(c, R`\text{left over}`, cx - side - 8, mid + 16, C["ink-faint"], "right", 12);
    }
    if (k2 >= 1) {
      mtext(c, R`+e^x\sin x`, cx + side + 8, mid - 6, C.accent, "left", 15);
      mtext(c, R`\text{and a } -`, cx + side + 8, mid + 16, C.accent, "left", 12);
    }
    node(top, R`I = \int e^x\sin x\,dx`, st === 0 || st === 3 || (st === 2 && t > 0.7));
    node(bottom, R`\int e^x\cos x\,dx`, st === 1 && t > 0.7);
    if (st === 3) mtext(c, R`2I`, cx, mid + 9, C.accent, "center", 22 + 6 * e);

    rich($("loop-note"), [
      "Call the integral we want \\(I\\). Integrating by parts will not finish it, but watch where it leads.",
      R`Parts with \(u = e^x\) leaves \(-e^x\cos x\) behind and hands us a cosine integral, just as hard.`,
      R`Parts again, still with \(u = e^x\), leaves \(e^x\sin x\) behind and hands back \(I\) itself, with a minus sign.`,
      R`So \(I\) equals the two leftovers minus \(I\). Because of that minus sign the loop does not cancel: \(2I\) is what was left over.`
    ][st]);
    S.labels(["\\(I\\)", "\\(u = e^x\\)", "\\(u = e^x\\) again", R`\(2I\)`]);
    S.formula([
      R`I = \int e^x\sin x\,dx`,
      R`I = ${hot(R`-e^x\cos x`)} + \int e^x\cos x\,dx`,
      R`I = -e^x\cos x + ${hot(R`e^x\sin x - I`)}`,
      R`I = ${hot(R`\tfrac12 e^x(\sin x - \cos x)`)} + C`
    ][st]);
  });
  S.st = 0; S.sync();
})();
