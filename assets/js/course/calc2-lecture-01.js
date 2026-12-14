// Calculus II, Lecture 1: integration by parts as areas; two antiderivatives that differ by a constant. Both in stages.
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp } = window.Lesson;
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
      c.fillStyle = C["ink-faint"]; c.textAlign = "left"; c.fillText("v", v.l + 6, v.t + 12);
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
