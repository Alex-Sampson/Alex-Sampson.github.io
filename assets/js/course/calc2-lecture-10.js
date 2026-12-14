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

// Example 1 as a picture: move x along the line and watch the partial sums of (x - 3)^n / n
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const canvas = $("demo-interval-canvas"), xIn = $("interval-x");
  const N = 60;
  const S = steps($("demo-interval"), {
    names: ["At the center", "Inside", "Past the edge", "The endpoints"], dur: [3, 4, 4, 3.5], formula: true, redraw: () => redraw(),
    drive: { input: xIn, value: (st, t) => [3, 3 + 0.7 * ease(t), 3.7 + 0.45 * ease(t), 2][st].toFixed(2) }
  });
  const sums = x => { const u = x - 3, list = []; let s = 0, p = 1; for (let n = 1; n <= N; n++) { p *= u; s += p / n; list.push([n, s, p / n]); } return list; };
  // "in": converges; "out": diverges; the endpoints are named separately
  const kind = x => (Math.abs(x - 2) < 0.005 ? "left" : Math.abs(x - 4) < 0.005 ? "right" : x > 2 && x < 4 ? "in" : "out");
  const good = k => k === "in" || k === "left";

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), { st, t } = S, x = +xIn.value, k = kind(x), u = x - 3;
    c.clearRect(0, 0, w, h);
    const both = st === 3 && !S.manual;                                 // compare the two endpoints
    const count = S.manual ? N : st === 0 || st === 3 ? Math.max(1, Math.round(N * clamp(t / 0.9))) : N;
    const col = good(k) ? C.rise : C.accent;

    // ---- the number line with the interval [2, 4) ----
    const X = v => 34 + ((v - 1.6) / 2.8) * (w - 68), y = 34;
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.4; line(c, X(1.62), y, X(4.38), y);
    c.strokeStyle = C.rise; c.lineWidth = 7; c.globalAlpha = 0.35; line(c, X(2), y, X(4), y); c.globalAlpha = 1;
    [2, 3, 4].forEach(v => { c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2; line(c, X(v), y - 6, X(v), y + 6); mtext(c, `${v}`, X(v), y + 22, C["ink-soft"], "center", 13); });
    c.lineWidth = 2.2; c.strokeStyle = C.rise;
    c.beginPath(); c.arc(X(2), y, 6, 0, 7); c.fillStyle = C.rise; c.fill();                  // 2 belongs
    c.beginPath(); c.arc(X(4), y, 6, 0, 7); c.fillStyle = C.card; c.fill(); c.stroke();      // 4 does not
    const marks = both ? [[2, C.rise], [4, C.accent]] : [[x, col]];
    marks.forEach(([v, color]) => {
      c.fillStyle = color; c.beginPath(); c.moveTo(X(v), y - 8); c.lineTo(X(v) - 6, y - 18); c.lineTo(X(v) + 6, y - 18); c.fill();
      mtext(c, both ? `x = ${v}` : `x = ${v.toFixed(2)}`, X(v), y - 22, color, "center", 14);
    });

    // ---- partial sums, and below them the terms being added ----
    const top = 92, full = h - top - 30;
    const a = [38, top, w - 50, full * 0.66 - 20], b = [38, top + full * 0.66 + 24, w - 50, full * 0.34 - 24];
    const va = axes(c, a, [0, N + 1, -2, 5], "N", [10, 1]);
    const vb = axes(c, b, [0, N + 1, -1.2, 1.2], "n", [10, 1]);
    mtext(c, "\\text{partial sums } S_N", va.l, va.t - 11, C["ink-soft"], "left", 14);
    mtext(c, "\\text{the terms } (x - 3)^n / n", vb.l, vb.t - 9, C["ink-soft"], "left", 14);
    const series = (v0, color) => {
      const list = sums(v0), lim = v0 >= 1.995 && v0 < 3.995 ? -Math.log(4 - v0) : null;
      c.save(); c.beginPath(); c.rect(va.l, va.t - 4, va.w, va.h + 8); c.clip();
      if (lim !== null) { c.strokeStyle = color; c.lineWidth = 1.3; c.setLineDash([6, 5]); line(c, va.l, va.Y(lim), va.l + va.w, va.Y(lim)); c.setLineDash([]); }
      const pts = list.slice(0, count).map(([n, s]) => [n, Math.max(-9, Math.min(12, s))]);
      c.strokeStyle = color; c.globalAlpha = 0.5; c.lineWidth = 1.2; path(c, va, pts); c.globalAlpha = 1;
      pts.forEach(([n, s]) => dot(c, va.X(n), va.Y(s), 3, color));
      c.restore();
      const gone = list.slice(0, count).find(([, s]) => s > 5 || s < -2);
      if (gone) mtext(c, "\\text{off the chart}", va.X(gone[0]) + 10, va.t + (gone[1] > 0 ? 14 : va.h - 8), color, "left", 13);
      if (lim !== null) mtext(c, both ? "-\\ln 2" : `-\\ln(4 - x) = ${lim.toFixed(3)}`, va.l + va.w - 6, va.Y(lim) + (lim > 3.5 ? 18 : -9), color, "right", 14);
      return list;
    };
    const main = series(x, col);
    if (both) { series(4, C.accent); mtext(c, "\\text{harmonic: still climbing}", va.X(34), va.Y(4.1) - 14, C.accent, "center", 13); }
    c.save(); c.beginPath(); c.rect(vb.l, vb.t - 2, vb.w, vb.h + 4); c.clip();
    c.strokeStyle = col; c.lineWidth = Math.max(2, vb.w / N * 0.5);
    main.slice(0, count).forEach(([n, , term]) => line(c, vb.X(n), vb.Y(0), vb.X(n), vb.Y(Math.max(-3, Math.min(3, term)))));
    c.restore();

    if (main.slice(0, count).some(([, , term]) => Math.abs(term) > 1.2))
      mtext(c, "\\text{off the chart}", vb.l + vb.w - 4, vb.t - 9, col, "right", 13);
    $("interval-x-out").textContent = x.toFixed(2);
    const r = Math.abs(u).toFixed(2);
    const say = {
      in: Math.abs(u) < 0.005 ? "At the center every term is \\(0\\), so the series converges there, whatever the coefficients."
        : `\\(|x - 3| = ${r} \\lt 1\\): the terms shrink like a geometric sequence, and the partial sums settle at \\(${(-Math.log(4 - x)).toFixed(3)}\\).`,
      out: `\\(|x - 3| = ${r} \\gt 1\\): the terms grow instead of tending to \\(0\\), so the series diverges.`,
      right: "At \\(x = 4\\) this is the harmonic series \\(\\sum \\tfrac1n\\): the terms go to \\(0\\), yet the sums climb without bound. It diverges, very slowly.",
      left: "At \\(x = 2\\) this is the alternating harmonic series: the sums close in on \\(-\\ln 2\\). It converges, very slowly."
    };
    rich($("interval-note"), both
      ? "The ratio test gives \\(1\\) at both endpoints, so each needs its own test: \\(x = 2\\) converges and \\(x = 4\\) diverges. The interval of convergence is \\([2, 4)\\)."
      : say[k]);
    S.labels(["\\(x = 3\\)", "\\(|x - 3| \\lt 1\\)", "\\(|x - 3| \\gt 1\\)", "\\(x = 2\\) and \\(x = 4\\)"]);
    const series_ = "\\sum_{n=1}^{\\infty}\\frac{(x - 3)^n}{n}";
    S.formula(both ? `\\text{interval of convergence } ${hot("[2, 4)")}, \\quad R = 1`
      : k === "left" ? `x = 2: \\quad \\sum \\frac{(-1)^n}{n} \\quad ${hot("\\text{converges}")}`
      : k === "right" ? `x = 4: \\quad \\sum \\frac1n \\quad ${hot("\\text{diverges}")}`
      : Math.abs(u) < 0.005 ? `x = 3: \\quad ${series_} = ${hot("0")}`
      : `${series_}: \\quad |x - 3| = ${hot(r)} ${k === "in" ? "\\lt 1 \;\\text{ converges}" : "\\gt 1 \;\\text{ diverges}"}`);
  });
  $("interval-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-x]"); if (!b) return;
    xIn.value = b.dataset.x;
    xIn.dispatchEvent(new Event("input"));
  });
  S.st = 0; S.sync();
})();

// Example 8: the integral of exp(-t^2), built by integrating its series term by term
(() => {
  const { $, C, fit, axes, line, path, dot, view, rich, mtext } = window.Lesson;
  const R = String.raw;
  const canvas = $("demo-gauss-canvas"), nIn = $("gauss-n"), xIn = $("gauss-x"), END = 2.2;
  const term = (k, x) => { let f = 1; for (let i = 2; i <= k; i++) f *= i; return (k % 2 ? -1 : 1) * x ** (2 * k + 1) / (f * (2 * k + 1)); };
  const partial = (N, x) => { let s = 0; for (let k = 0; k < N; k++) s += term(k, x); return s; };
  const exact = x => { const n = 200, h = x / n; let s = 1 + Math.exp(-x * x); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * Math.exp(-((i * h) ** 2)); return s * h / 3; };
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), N = +nIn.value, x = +xIn.value;
    c.clearRect(0, 0, w, h);
    const v = axes(c, [38, 16, w - 52, h - 46], [0, END, 0, 1.4], "x", [0.5, 0.2]);
    const xs = Array.from({ length: 221 }, (_, i) => END * i / 220);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    c.strokeStyle = C.flat; c.lineWidth = 6; c.globalAlpha = 0.45; path(c, v, xs.map(t => [t, exact(t)])); c.globalAlpha = 1;
    c.strokeStyle = C.rise; c.lineWidth = 2.6; path(c, v, xs.map(t => [t, Math.max(-1, Math.min(3, partial(N, t)))]));
    c.restore();
    const s = partial(N, x), F = exact(x), shown = Math.max(0, Math.min(1.4, s));
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.setLineDash([4, 4]); line(c, v.X(x), v.t, v.X(x), v.t + v.h); c.setLineDash([]);
    c.strokeStyle = C.accent; c.lineWidth = 4; line(c, v.X(x), v.Y(F), v.X(x), v.Y(shown));
    dot(c, v.X(x), v.Y(F), 4.5, C.ink); dot(c, v.X(x), v.Y(shown), 5, C.accent);
    mtext(c, R`\int_0^x e^{-t^2}\,dt`, v.X(END) - 6, v.Y(exact(END)) + 30, C["ink-soft"], "right", 15);
    mtext(c, R`${N}\ \text{term${N > 1 ? "s" : ""}}`, v.X(0.12), v.Y(1.28), C.rise, "left", 15);
    $("gauss-n-out").textContent = N; $("gauss-x-out").textContent = x.toFixed(2);
    const next = Math.abs(term(N, x)), shrinking = Math.abs(term(N + 1, x)) <= next;
    const num = q => (Math.abs(q) >= 100 || (Math.abs(q) < 0.0001 && q !== 0) ? q.toExponential(1) : q.toFixed(4));
    rich($("gauss-note"), R`At \(x = ${x.toFixed(2)}\): the series gives \(${num(s)}\), the integral is \(${F.toFixed(4)}\). ` + (shrinking
      ? R`The terms are shrinking, so the error is at most the next term, \(${num(next)}\).`
      : "The terms are still growing here, so the next term does not yet bound the error. Add more."));
  });
  [nIn, xIn].forEach(i => i.addEventListener("input", () => redraw()));
})();
