// Calculus II, Lecture 9: ratio and root sequences settling down, compared with the line at 1, in stages
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp } = window.Lesson;
  const canvas = $("demo-ratio-canvas");
  const K = 40;
  // log|a_n|, computed in logs so that n^n and n! do not overflow
  const lgam = n => { let s = 0; for (let i = 2; i <= n; i++) s += Math.log(i); return s; };
  const pre = {
    nn: { la: n => n * Math.log(n) - lgam(n), L: Math.E, Ltex: "e \\approx 2.718", an: "\\tfrac{n^n}{n!}", short: "L = e \\gt 1:\\ \\text{diverges}",
          verdict: "\\(L = e \\gt 1\\): diverges." },
    cube: { la: n => 3 * Math.log(n) - n * Math.log(3), L: 1 / 3, Ltex: "\\tfrac13", an: "\\tfrac{n^3}{3^n}", short: "L = \\tfrac13 \\lt 1:\\ \\text{converges absolutely}",
            verdict: "\\(L = \\tfrac13 \\lt 1\\): converges absolutely. Both sequences approach \\(\\tfrac13\\), the root more slowly." },
    sin: { la: n => Math.log(1 + Math.sin(n)) - n * Math.log(10), L: 0.1, Ltex: "\\tfrac1{10}", an: "\\tfrac{1 + \\sin n}{10^n}", short: "\\text{roots} \\to \\tfrac1{10} \\lt 1:\\ \\text{converges absolutely}",
           verdict: "The ratios jump around (\\(1 + \\sin n\\) varies), so the ratio test has no limit to use; the roots settle toward \\(\\tfrac1{10}\\). Root test: converges absolutely." },
    p2: { la: n => -2 * Math.log(n), L: 1, Ltex: "1", an: "\\tfrac1{n^2}", short: "L = 1:\\ \\text{no verdict}",
          verdict: "\\(L = 1\\): both tests are inconclusive, yet the series converges (\\(p = 2\\))." },
    p1: { la: n => -Math.log(n), L: 1, Ltex: "1", an: "\\tfrac1n", short: "L = 1:\\ \\text{no verdict}",
          verdict: "\\(L = 1\\): both tests are inconclusive, and this series diverges (\\(p = 1\\)). Compare with \\(\\tfrac1{n^2}\\)." },
  };
  let cur = pre.nn;
  const S = steps($("demo-ratio"), { names: ["Ratios", "Roots", "Compare with 1"], dur: [3, 3, 1.4], formula: true, redraw: () => redraw() });
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), p = cur, { st, t } = S;
    c.clearRect(0, 0, w, h);
    const ratio = [], root = [];
    for (let n = 1; n <= K; n++) {
      ratio.push([n, Math.exp(p.la(n + 1) - p.la(n))]);
      root.push([n, Math.exp(p.la(n) / n)]);
    }
    const top = p === pre.nn ? 3.2 : p === pre.sin ? 1.6 : 1.4;
    const v = axes(c, [46, 10, w - 60, h - 34], [0, K + 1, 0, top], "n", [5, top > 2 ? 0.5 : 0.25]);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    // the verdict regions, strong in the last stage
    const shade = st === 2 ? 0.035 + 0.04 * ease(t) : 0.025;
    c.fillStyle = C.fall; c.globalAlpha = shade; c.fillRect(v.l, v.t, v.w, v.Y(1) - v.t);
    c.fillStyle = C.rise; c.fillRect(v.l, v.Y(1), v.w, v.t + v.h - v.Y(1)); c.globalAlpha = 1;
    c.strokeStyle = C.accent; c.lineWidth = st === 2 ? 2.4 : 1.6; line(c, v.l, v.Y(1), v.l + v.w, v.Y(1));
    if (p.L !== 1) { c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.2; c.setLineDash([5, 5]); line(c, v.l, v.Y(p.L), v.l + v.w, v.Y(p.L)); c.setLineDash([]); }
    const series = (pts, col, count) => {
      const m = Math.min(K, Math.floor(count));
      if (m >= 2) { c.strokeStyle = col; c.lineWidth = 1.2; path(c, v, pts.slice(0, m).map(([x, y]) => [x, Math.min(y, top * 1.5)])); }
      pts.slice(0, m).forEach(([x, y]) => dot(c, v.X(x), v.Y(Math.min(y, top * 1.5)), 3.2, col));
    };
    series(ratio, C.rise, st === 0 ? 1 + (K - 1) * t : K);
    if (st >= 1) series(root, C.fall, st === 1 ? 1 + (K - 1) * t : K);
    c.fillStyle = C["ink-soft"]; c.font = "11px 'IBM Plex Sans', sans-serif"; c.textAlign = "right";
    c.fillText("above 1: diverges", v.l + v.w - 8, v.t + 14); c.fillText("below 1: converges", v.l + v.w - 8, v.Y(1) + 15);
    c.restore();
    const last = (arr, count) => arr[Math.max(0, Math.min(K, Math.floor(count)) - 1)];
    const [nr, r] = last(ratio, st === 0 ? 1 + (K - 1) * t : K), [nq, q] = last(root, st === 1 ? 1 + (K - 1) * t : K);
    rich($("ratio-note"), [
      `For \\(a_n = ${p.an}\\), the ratio of each term to the one before (blue). At \\(n = ${nr}\\): \\(${r.toFixed(4)}\\).`,
      `The \\(n\\)-th root of each term (red). At \\(n = ${nq}\\): \\(${q.toFixed(4)}\\). Both sequences estimate the same \\(L\\) when they settle.`,
      `At \\(n = ${K}\\): ratio \\(${ratio[K - 1][1].toFixed(4)}\\), root \\(${root[K - 1][1].toFixed(4)}\\); the limit is \\(L = ${p.Ltex}\\). ${p.verdict}`
    ][st]);
    S.labels(["\\(|a_{n+1}/a_n|\\)", "\\(\\sqrt[n]{|a_n|}\\)", "\\(L \\lt 1\\), \\(L \\gt 1\\) or \\(L = 1\\)"]);
    S.formula([
      `${hot("\\underbrace{\\Big|\\frac{a_{n+1}}{a_n}\\Big|}_{\\text{ratio}}")} \\to L`,
      `\\Big|\\frac{a_{n+1}}{a_n}\\Big| \\to L, \\qquad ${hot("\\underbrace{\\sqrt[n]{|a_n|}}_{\\text{root}}")} \\to L`,
      `a_n = ${p.an}:\\qquad ${hot(p.short)}`
    ][st]);
  });
  $("ratio-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-s]"); if (!b) return;
    cur = pre[b.dataset.s];
    $("ratio-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    S.settle();
  });
  $("ratio-pre").querySelector("button").setAttribute("aria-pressed", "true");
  S.st = 2; S.sync();
})();
