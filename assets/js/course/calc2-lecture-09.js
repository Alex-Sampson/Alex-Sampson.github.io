// Calculus II, Lecture 9: ratio and root sequences for several series
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich } = window.Lesson;
  const canvas = $("demo-ratio-canvas");
  const K = 40;
  // log|a_n|, computed in logs so that n^n and n! do not overflow
  const lgam = n => { let s = 0; for (let i = 2; i <= n; i++) s += Math.log(i); return s; };
  const pre = {
    nn: { la: n => n * Math.log(n) - lgam(n), L: Math.E, Ltex: "e \\approx 2.718", verdict: "\\(L = e \\gt 1\\): diverges." },
    cube: { la: n => 3 * Math.log(n) - n * Math.log(3), L: 1 / 3, Ltex: "\\tfrac13", verdict: "\\(L = \\tfrac13 \\lt 1\\): converges absolutely. Both sequences approach \\(\\tfrac13\\), the root more slowly." },
    sin: { la: n => Math.log(1 + Math.sin(n)) - n * Math.log(10), L: 0.1, Ltex: "\\tfrac1{10}", verdict: "The ratios jump around (\\(1 + \\sin n\\) varies), so the ratio test has no limit to use; the roots settle toward \\(\\tfrac1{10}\\). Root test: converges absolutely." },
    p2: { la: n => -2 * Math.log(n), L: 1, Ltex: "1", verdict: "\\(L = 1\\): both tests are inconclusive, yet the series converges (\\(p = 2\\))." },
    p1: { la: n => -Math.log(n), L: 1, Ltex: "1", verdict: "\\(L = 1\\): both tests are inconclusive, and this series diverges (\\(p = 1\\)). Compare with \\(\\tfrac1{n^2}\\)." },
  };
  let cur = pre.nn;
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), p = cur;
    c.clearRect(0, 0, w, h);
    const ratio = [], root = [];
    for (let n = 1; n <= K; n++) {
      ratio.push([n, Math.exp(p.la(n + 1) - p.la(n))]);
      root.push([n, Math.exp(p.la(n) / n)]);
    }
    const top = p === pre.nn ? 3.2 : p === pre.sin ? 1.6 : 1.4;
    const v = axes(c, [46, 10, w - 60, h - 34], [0, K + 1, 0, top], "n", [5, top > 2 ? 0.5 : 0.25]);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    c.fillStyle = C.accent; c.globalAlpha = 0.07; c.fillRect(v.l, v.t, v.w, v.Y(1) - v.t); c.globalAlpha = 1;
    c.strokeStyle = C.accent; c.lineWidth = 1.8; line(c, v.l, v.Y(1), v.l + v.w, v.Y(1));
    if (p.L !== 1) { c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2; c.setLineDash([5, 5]); line(c, v.l, v.Y(p.L), v.l + v.w, v.Y(p.L)); c.setLineDash([]); }
    c.lineWidth = 1.2;
    c.strokeStyle = C.rise; path(c, v, ratio); ratio.forEach(([x, y]) => dot(c, v.X(x), v.Y(Math.min(y, top * 1.5)), 3.2, C.rise));
    c.strokeStyle = C.fall; path(c, v, root); root.forEach(([x, y]) => dot(c, v.X(x), v.Y(y), 3.2, C.fall));
    c.fillStyle = C["ink-faint"]; c.font = "11px 'IBM Plex Sans', sans-serif"; c.textAlign = "left";
    c.fillText("diverges above 1", v.l + 6, v.t + 14); c.fillText("converges below 1", v.l + 6, v.Y(1) + 14);
    c.restore();
    rich($("ratio-note"), `At \\(n = ${K}\\): ratio \\(${ratio[K - 1][1].toFixed(4)}\\), root \\(${root[K - 1][1].toFixed(4)}\\); the limit is \\(L = ${p.Ltex}\\). ${p.verdict}`);
  });
  $("ratio-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-s]"); if (!b) return;
    cur = pre[b.dataset.s];
    $("ratio-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    redraw();
  });
  $("ratio-pre").querySelector("button").setAttribute("aria-pressed", "true");
})();
