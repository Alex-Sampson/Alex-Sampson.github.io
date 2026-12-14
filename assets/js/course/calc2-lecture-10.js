// Calculus II, Lecture 10: Taylor polynomials built one term at a time; their error; the interval of convergence
(() => {
  const { $, C, fit, axes, line, path, view, rich, steps, hot, ease, clamp } = window.Lesson;
  const canvas = $("demo-taylor-canvas"), nIn = $("taylor-n");
  const fact = n => { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; };
  const J0 = x => { let s = 0; for (let n = 0; n < 60; n++) s += (-1) ** n * (x / 2) ** (2 * n) / fact(n) ** 2; return s; };
  // term(n): [sign, TeX of the term's size] for the degree-n term, or null if that coefficient is 0
  const pow = (b, n) => (n === 0 ? "" : n === 1 ? b : `${b}^{${n}}`);
  const pre = {
    exp: { f: Math.exp, b: 0, c: n => 1 / fact(n), box: [-4, 4, -2, 12], step: [1, 2], I: [-Infinity, Infinity], tex: "R = \\infty", name: "e^x",
           term: n => [1, n === 0 ? "1" : n === 1 ? "x" : `\\frac{${pow("x", n)}}{${n}!}`] },
    sin: { f: Math.sin, b: 0, c: n => (n % 2 ? (-1) ** ((n - 1) / 2) / fact(n) : 0), box: [-10, 10, -2.5, 2.5], step: [2, 1], I: [-Infinity, Infinity], tex: "R = \\infty", name: "\\sin x",
           term: n => (n % 2 ? [(-1) ** ((n - 1) / 2), n === 1 ? "x" : `\\frac{${pow("x", n)}}{${n}!}`] : null) },
    cos2: { f: x => Math.cos(Math.SQRT2 * x), b: 0, c: n => (n % 2 ? 0 : (-1) ** (n / 2) * 2 ** (n / 2) / fact(n)), box: [-7, 7, -2.5, 2.5], step: [1, 1], I: [-Infinity, Infinity], tex: "R = \\infty", name: "\\cos(\\sqrt2 x)",
            term: n => (n % 2 ? null : [(-1) ** (n / 2), n === 0 ? "1" : `\\frac{${n === 2 ? "2" : `2^{${n / 2}}`}${pow("x", n)}}{${n}!}`]) },
    geo: { f: x => 1 / (1 - x), b: 0, c: () => 1, box: [-2, 2, -4, 8], step: [0.5, 2], I: [-1, 1], tex: "\\text{interval } (-1, 1)", name: "\\frac{1}{1 - x}",
           term: n => [1, n === 0 ? "1" : pow("x", n)] },
    log: { f: x => -Math.log(4 - x), b: 3, c: n => (n ? 1 / n : 0), box: [1, 5, -3, 3], step: [0.5, 1], I: [2, 4], tex: "\\text{interval } [2, 4)", name: "-\\ln(4 - x)",
           term: n => (n === 0 ? null : [1, n === 1 ? "(x - 3)" : `\\frac{${pow("(x - 3)", n)}}{${n}}`]) },
    bessel: { f: J0, b: 0, c: n => (n % 2 ? 0 : (-1) ** (n / 2) / (2 ** n * fact(n / 2) ** 2)), box: [-14, 14, -1, 1.4], step: [2, 0.5], I: [-Infinity, Infinity], tex: "R = \\infty", name: "J_0(x)",
              term: n => (n % 2 ? null : [(-1) ** (n / 2), n === 0 ? "1" : n === 2 ? "\\frac{x^2}{4}" : `\\frac{${pow("x", n)}}{4^{${n / 2}}(${n / 2}!)^2}`]) },
  };
  let cur = pre.exp;
  const T = (p, N, x) => { let s = 0, u = 1; for (let n = 0; n <= N; n++) { s += p.c(n) * u; u *= x - p.b; } return s; };
  const sample = (fn, a, b, n = 600) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  // break a polyline wherever it leaves the plot vertically, so asymptotes are not joined
  const pieces = (pts, lo, hi) => {
    const out = []; let curp = [];
    pts.forEach(([x, y]) => {
      if (Number.isFinite(y) && y > lo - (hi - lo) && y < hi + (hi - lo)) curp.push([x, y]);
      else if (curp.length) { out.push(curp); curp = []; }
    });
    if (curp.length) out.push(curp);
    return out;
  };
  // T_k as TeX: its nonzero terms, newest in scarlet; long ones keep the first two and the last two
  const polyTex = (p, k, fresh) => {
    const terms = [];
    for (let n = 0; n <= k; n++) { const q = p.term(n); if (q) terms.push([n, ...q]); }
    if (!terms.length) return "0";
    let list = terms.length > 5 ? [...terms.slice(0, 2), null, ...terms.slice(-2)] : terms;
    return list.map((q, i) => {
      if (!q) return " + \\cdots";
      const [n, sg, body] = q, part = n === terms[terms.length - 1][0] && fresh ? hot(body) : body;
      return i === 0 ? (sg < 0 ? `-${part}` : part) : `${sg < 0 ? " - " : " + "}${part}`;
    }).join("");
  };
  const S = steps($("demo-taylor"), { names: ["Add terms", "The error", "Where it works"], dur: [4, 1.8, 1.8], formula: true, redraw: () => redraw() });
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), N = +nIn.value, p = cur, { st, t } = S;
    // stage 1 adds the terms one degree at a time, up to the slider's degree
    const k = st === 0 ? Math.min(N, Math.floor((N + 1) * t)) : N;
    c.clearRect(0, 0, w, h);
    const v = axes(c, [46, 10, w - 60, h - 34], p.box, "x", p.step);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    const [a, b] = p.I, [lo, hi] = [p.box[2], p.box[3]];
    if (st === 2 && Number.isFinite(a)) {
      c.fillStyle = C.accent; c.globalAlpha = 0.11 * ease(t); c.fillRect(v.X(a), v.t, v.X(b) - v.X(a), v.h); c.globalAlpha = 1;
      c.strokeStyle = C.accent; c.lineWidth = 1.2; c.setLineDash([5, 4]);
      [a, b].forEach(x => line(c, v.X(x), v.t, v.X(x), v.t + v.h)); c.setLineDash([]);
    }
    // the error |f - T_N|, shaded between the two graphs
    if (st === 1) {
      c.fillStyle = C.fall; c.globalAlpha = 0.25 * ease(t);
      const xs = sample(x => x, p.box[0], p.box[1], 400);
      for (let i = 0; i + 1 < xs.length; i++) {
        const x0 = xs[i], x1 = xs[i + 1], f0 = p.f(x0), f1 = p.f(x1), t0 = T(p, N, x0), t1 = T(p, N, x1);
        if (![f0, f1, t0, t1].every(Number.isFinite)) continue;
        const cl = y => Math.max(lo - 1, Math.min(hi + 1, y));
        c.beginPath(); c.moveTo(v.X(x0), v.Y(cl(f0))); c.lineTo(v.X(x1), v.Y(cl(f1))); c.lineTo(v.X(x1), v.Y(cl(t1))); c.lineTo(v.X(x0), v.Y(cl(t0))); c.fill();
      }
      c.globalAlpha = 1;
    }
    c.strokeStyle = C.ink; c.lineWidth = 2.4;
    pieces(sample(x => [x, p.f(x)], p.box[0], p.box[1]), lo, hi).forEach(q => path(c, v, q));
    // earlier polynomials stay behind, faint
    if (st === 0) for (let j = Math.max(0, k - 3); j < k; j++) {
      c.strokeStyle = C.rise; c.globalAlpha = 0.18 + 0.1 * (j - k + 3); c.lineWidth = 1.2;
      pieces(sample(x => [x, T(p, j, x)], p.box[0], p.box[1]), lo, hi).forEach(q => path(c, v, q));
      c.globalAlpha = 1;
    }
    c.strokeStyle = C.rise; c.lineWidth = 2.2;
    pieces(sample(x => [x, T(p, k, x)], p.box[0], p.box[1]), lo, hi).forEach(q => path(c, v, q));
    c.restore();
    $("taylor-n-out").textContent = N;
    const probe = p === pre.log ? 3.8 : p === pre.geo ? 0.8 : 1;
    const err = Math.abs(p.f(probe) - T(p, N, probe));
    const E = err < 1e-12 ? "0" : err.toExponential(2).replace("e", "\\times10^{") + "}";
    rich($("taylor-note"), [
      `\\(T_{${k}}\\) (blue) adds one more term of the series for \\(${p.name}\\) (black); the faint curves are the polynomials before it. Each new term bends the polynomial to match one more derivative at \\(x = ${p.b}\\).`,
      `The shaded gap is the error \\(|f(x) - T_{${N}}(x)|\\): tiny near \\(x = ${p.b}\\), larger further out. At \\(x = ${probe}\\) it is \\(${E}\\).`,
      `\\(${p.tex}\\). ` + (Number.isFinite(a) ? "Inside the shaded interval the error shrinks to 0 as \\(N\\) grows; outside it the polynomials peel away from \\(f\\) however large \\(N\\) gets." : "The series converges for every \\(x\\): raise \\(N\\) and the agreement spreads as far out as you like.")
    ][st]);
    S.labels(["one more term each time", "\\(|f - T_N|\\)", Number.isFinite(a) ? "the interval of convergence" : "every \\(x\\): \\(R = \\infty\\)"]);
    S.formula([
      `T_{${k}}(x) = ${polyTex(p, k, true)}`,
      `|${p.name} - T_{${N}}(x)|\\Big|_{x = ${probe}} = ${hot(E)}`,
      `${p.name} = \\sum_{n=0}^{\\infty} c_n ${p.b ? "(x - 3)" : "x"}^n \\qquad ${hot(p.tex)}`
    ][st]);
  });
  nIn.addEventListener("input", () => S.settle());
  $("taylor-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-f]"); if (!b) return;
    cur = pre[b.dataset.f];
    $("taylor-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    S.settle();
  });
  $("taylor-pre").querySelector("button").setAttribute("aria-pressed", "true");
  S.sync();
})();
