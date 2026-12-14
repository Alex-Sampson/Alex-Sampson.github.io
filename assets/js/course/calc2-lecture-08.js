// Calculus II, Lecture 8: the integral test (boxes above, boxes below, the squeeze); alternating sums closing in
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const sci = e => { const [m, x] = e.toExponential(2).split("e"); return `${m}\\times 10^{${+x}}`; };

  // ======== Figure 1: integral test ========
  (() => {
    const canvas = $("demo-int-canvas"), pIn = $("int-p");
    const X = 12;
    const S = steps($("demo-int"), { names: ["Boxes above", "Boxes below", "Squeeze"], dur: [3, 3, 1.6], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = +pIn.value, f = x => x ** -p, { st, t } = S;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], [0, X + 0.5, 0, 1.15], "x", [1, 0.25]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      // boxes of height a_n = f(n): on [n, n + 1] they stick out above the graph; on [n - 1, n] they sit under it
      const boxes = (shift, count, col, alpha, stroke) => {
        for (let n = 1; n <= X; n++) {
          const q = clamp(count - n + 1), x0 = n - shift;
          if (q <= 0 || x0 + 1 > X + 0.5) continue;
          const y = f(n) * ease(q);
          c.fillStyle = col; c.globalAlpha = alpha; c.fillRect(v.X(x0), v.Y(y), v.X(x0 + 1) - v.X(x0), v.Y(0) - v.Y(y)); c.globalAlpha = 1;
          c.strokeStyle = stroke; c.lineWidth = 1.1; c.strokeRect(v.X(x0), v.Y(y), v.X(x0 + 1) - v.X(x0), v.Y(0) - v.Y(y));
        }
      };
      if (st === 0) boxes(0, X * t, C.rise, 0.25, C.rise);
      if (st === 1) boxes(1, X * t, C.accent, 0.2, C.accent);
      if (st === 2) { boxes(0, X, C.rise, 0.16, C.rise); boxes(1, X, C.accent, 0.22, C.accent); }
      // the area under the graph from 1 on
      c.fillStyle = C["ink-soft"]; c.globalAlpha = 0.1; c.beginPath(); c.moveTo(v.X(1), v.Y(0));
      sample(x => [x, f(x)], 1, X + 0.5).forEach(([x, y]) => c.lineTo(v.X(x), v.Y(y))); c.lineTo(v.X(X + 0.5), v.Y(0)); c.fill(); c.globalAlpha = 1;
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(x => [x, f(x)], 0.87, X + 0.5));
      c.strokeStyle = C["ink-faint"]; c.setLineDash([3, 4]); line(c, v.X(1), v.t, v.X(1), v.Y(0)); c.setLineDash([]);
      c.restore();
      $("int-p-out").textContent = p.toFixed(2);
      const I = p > 1 + 1e-9 ? 1 / (p - 1) : Infinity;
      let sum = 0; for (let n = 1; n < 2000; n++) sum += n ** -p;
      if (p > 1) sum += 2000 ** (1 - p) / (p - 1) + 0.5 * 2000 ** -p; // Euler–Maclaurin tail
      const P = p.toFixed(2);
      rich($("int-note"), [
        "Put a box of height \\(a_n = f(n)\\) on each \\([n, n + 1]\\). The graph is falling, so each box sticks out above it: the boxes hold more area than the graph, \\(S_N \\ge \\int_1^{N+1} f\\). If the integral is infinite, so is the series.",
        "Now slide each box one step left, onto \\([n - 1, n]\\). Now each box fits under the graph: \\(S_N - a_1 \\le \\int_1^N f\\) (the first box, on \\([0, 1]\\), is left over). If the integral is finite, the partial sums are bounded, and the series converges.",
        isFinite(I)
          ? `\\(p = ${P} \\gt 1\\): \\(\\int_1^\\infty x^{-p}\\,dx = ${I.toFixed(3)}\\), so \\(\\sum n^{-p}\\) converges, to a value between \\(${I.toFixed(3)}\\) and \\(${(I + 1).toFixed(3)}\\) (it is \\(\\approx ${sum.toFixed(3)}\\)).`
          : `\\(p = ${P} \\le 1\\): the integral diverges, so the boxes above it add up to infinity too: \\(\\sum n^{-p}\\) diverges.`
      ][st]);
      S.labels(["\\(S_N \\ge\\) the integral", "\\(S_N - a_1 \\le\\) the integral", "series and integral together"]);
      S.formula([
        `${hot("\\underbrace{a_1 + a_2 + \\cdots + a_N}_{\\text{boxes above}}")} \\ge \\int_1^{N+1} f(x)\\,dx`,
        `${hot("\\underbrace{a_2 + a_3 + \\cdots + a_N}_{\\text{boxes below}}")} \\le \\int_1^{N} f(x)\\,dx`,
        `\\int_1^{N+1} f \\;\\le\\; ${hot("S_N")} \\;\\le\\; a_1 + \\int_1^{N} f \\qquad ${hot(isFinite(I) ? `p = ${P}:\\ ${I.toFixed(3)} \\le \\textstyle\\sum n^{-p} \\le ${(I + 1).toFixed(3)}` : `p = ${P}:\\ \\text{both infinite}`)}`
      ][st]);
    });
    pIn.addEventListener("input", () => S.settle());
    S.st = 2; S.sync();
  })();

  // ======== Figure 2: alternating series ========
  (() => {
    const canvas = $("demo-alt-canvas"), nIn = $("alt-n");
    const fact = n => { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; };
    const pre = {
      harm: { b: n => 1 / n, S: Math.LN2, tex: "\\ln 2", bt: "\\tfrac1n" },
      sq: { b: n => 1 / (n * n), S: Math.PI ** 2 / 12, tex: "\\tfrac{\\pi^2}{12}", bt: "\\tfrac1{n^2}" },
      fact: { b: n => 1 / fact(n), S: 1 - 1 / Math.E, tex: "1 - \\tfrac1e", bt: "\\tfrac1{n!}" },
    };
    let cur = pre.harm;
    const K = 30;
    const S = steps($("demo-alt"), { names: ["Zigzag", "Bracket", "Error bound"], dur: [3.5, 3, 1.6], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), n = +nIn.value, p = cur, { st, t } = S;
      c.clearRect(0, 0, w, h);
      const P = []; let s = 0;
      for (let k = 1; k <= K; k++) { s += (-1) ** (k - 1) * p.b(k); P.push(s); }
      const v = axes(c, [46, 10, w - 60, h - 34], [0, K + 1, Math.min(0, p.S - 0.6), 1.1], "n", [5, 0.25]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C.accent; c.lineWidth = 1.6; c.setLineDash([6, 5]); line(c, v.l, v.Y(p.S), v.l + v.w, v.Y(p.S)); c.setLineDash([]);
      // 1 · Zigzag: each step goes up by b_k or down by b_k, and the steps shrink
      const upTo = st === 0 ? K * t : K;
      for (let k = 1; k <= K; k++) {
        const q = clamp(upTo - k + 1);
        if (q <= 0) break;
        const from = k > 1 ? P[k - 2] : 0, to = from + (P[k - 1] - from) * ease(q);
        c.strokeStyle = k % 2 ? C.rise : C.fall; c.lineWidth = 1.6;
        line(c, v.X(k), v.Y(from), v.X(k), v.Y(to));
        if (k > 1) { c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, v.X(k - 1), v.Y(from), v.X(k), v.Y(from)); }
        if (q >= 1) dot(c, v.X(k), v.Y(P[k - 1]), 3.2, st === 2 && k > n ? C["ink-faint"] : C.ink);
      }
      // 2 · Bracket: the sum is always between two consecutive partial sums
      if (st >= 1) {
        const last = st === 1 ? Math.max(1, Math.round(n * ease(t))) : n;
        for (let k = 1; k <= last; k++) {
          const lo = Math.min(P[k - 1], P[k]), hi = Math.max(P[k - 1], P[k]), on = k === last;
          c.fillStyle = C.accent; c.globalAlpha = on ? 0.22 : 0.06;
          c.fillRect(v.X(k), v.Y(hi), v.X(k + 1) - v.X(k), v.Y(lo) - v.Y(hi)); c.globalAlpha = 1;
        }
        if (st === 2) {
          const bn = p.b(n + 1), Sn = P[n - 1];
          c.strokeStyle = C.accent; c.lineWidth = 2.2;
          line(c, v.X(n) - 8, v.Y(Sn - bn), v.X(n) - 8, v.Y(Sn + bn));
          [Sn - bn, Sn + bn].forEach(y => line(c, v.X(n) - 13, v.Y(y), v.X(n) - 3, v.Y(y)));
          dot(c, v.X(n), v.Y(Sn), 5, C.accent);
        }
      }
      c.restore();
      $("alt-n-out").textContent = n;
      const Sn = P[n - 1], bn = p.b(n + 1), err = Math.abs(p.S - Sn);
      rich($("alt-note"), [
        `The terms take turns: up by \\(b_1\\), down by \\(b_2\\), up by \\(b_3\\), and so on, with \\(b_n = ${p.bt}\\) shrinking to 0. Each step overshoots the sum (dashed) by less than the one before.`,
        `Because the steps shrink and alternate, the sum always lies between two consecutive partial sums \\(S_n\\) and \\(S_{n+1}\\) (shaded). Those brackets are nested and shrink to the single point \\(S = ${p.tex}\\).`,
        `\\(S_{${n}} = ${Sn.toFixed(6)}\\); the sum is \\(${p.tex} \\approx ${p.S.toFixed(6)}\\). True error \\(${sci(err)} \\le b_{${n + 1}} = ${sci(bn)}\\): the next term bounds the error.`
      ][st]);
      S.labels(["steps of \\(\\pm b_k\\)", "the sum is always bracketed", "\\(|S - S_n| \\le b_{n+1}\\)"]);
      S.formula([
        `${hot("\\underbrace{S_n = b_1 - b_2 + b_3 - \\cdots \\pm b_n}_{\\text{up, down, up, ...}}")},\\qquad b_n = ${p.bt} \\searrow 0`,
        `${hot("\\underbrace{S \\text{ lies between } S_n \\text{ and } S_{n+1}}_{\\text{a bracket of width } b_{n+1}}")}`,
        `|S - S_{${n}}| = ${sci(err)} \\;\\le\\; ${hot(`\\underbrace{b_{${n + 1}}}_{\\text{next term}} = ${sci(bn)}`)}`
      ][st]);
    });
    nIn.addEventListener("input", () => { if (S.st < 2) S.st = 2; S.settle(); });
    $("alt-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-a]"); if (!b) return;
      cur = pre[b.dataset.a];
      $("alt-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      S.settle();
    });
    $("alt-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.st = 2; S.sync();
  })();
})();
