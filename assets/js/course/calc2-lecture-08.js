// Calculus II, Lecture 8: the integral test (boxes above, boxes below, the squeeze); alternating sums closing in
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const sci = e => { const [m, x] = e.toExponential(2).split("e"); return `${m}\\times 10^{${+x}}`; };

  const nice = span => { const e = 10 ** Math.floor(Math.log10(span / 4)), m = span / 4 / e; return e * (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10); };

  // ======== Figure 1: integral test. Left: the terms as boxes. Right: their total, trapped by two integrals ========
  (() => {
    const canvas = $("demo-int-canvas"), pIn = $("int-p");
    const B = 10, M = 30;
    const S = steps($("demo-int"), { names: ["Boxes above", "Slide them left", "Trapped"], dur: [4, 4, 4], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = +pIn.value, f = x => x ** -p, { st, t } = S;
      c.clearRect(0, 0, w, h);
      const integral = (a, b) => (Math.abs(p - 1) < 1e-9 ? Math.log(b / a) : (b ** (1 - p) - a ** (1 - p)) / (1 - p));
      const sums = [0]; for (let n = 1; n <= M; n++) sums.push(sums[n - 1] + f(n));
      const I = p > 1 + 1e-9 ? 1 / (p - 1) : Infinity;
      const narrow = w < 640;
      const lr = narrow ? [34, 28, w - 46, h * 0.5 - 50] : [38, 30, (w - 38) * 0.5 - 20, h - 64];
      const rr = narrow ? [34, h * 0.5 + 24, w - 46, h * 0.5 - 56] : [lr[0] + lr[2] + 56, 30, w - lr[0] - lr[2] - 68, h - 64];

      // ---- left: the same boxes, first on [n, n + 1], then slid one step left ----
      const v = axes(c, lr, [0, B + 1.3, 0, 1.18], "x", [1, 0.25]);
      mtext(c, "\\text{each box has area }a_n", v.l, v.t - 12, C["ink-soft"], "left", 14);
      const shift = st === 0 ? 0 : st === 1 ? ease(clamp(t / 0.6)) : 1;
      const color = shift < 0.5 ? C.rise : C.accent;
      const boxes = st === 0 ? B * t : B;
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      for (let n = 1; n <= B; n++) {
        const q = clamp(boxes - n + 1); if (q <= 0) break;
        const x0 = n - shift, y = f(n) * ease(q), L = v.X(x0), R = v.X(x0 + 1);
        c.fillStyle = color; c.globalAlpha = 0.2; c.fillRect(L, v.Y(y), R - L, v.Y(0) - v.Y(y));
        // the part by which a box misses the area under the graph: above it, or below it
        const settled = q >= 1 && (st === 0 || shift >= 1) && x0 >= 0.999;
        if (settled) {
          const pts = sample(x => [x, f(x)], x0, x0 + 1, 40);
          c.globalAlpha = 0.55; c.beginPath(); c.moveTo(L, v.Y(y));
          pts.forEach(([x, fx]) => c.lineTo(v.X(x), v.Y(fx))); c.lineTo(R, v.Y(y)); c.closePath(); c.fill();
        }
        c.globalAlpha = 1; c.strokeStyle = color; c.lineWidth = 1.4; c.strokeRect(L, v.Y(y), R - L, v.Y(0) - v.Y(y));
      }
      c.strokeStyle = C.ink; c.lineWidth = 2.4; path(c, v, sample(x => [x, f(x)], 0.7, B + 1.3));
      c.restore();
      for (let n = 1; n <= 3; n++) if (boxes >= n) mtext(c, `a_${n}`, v.X(n - shift + 0.5), v.Y(f(n) * 0.45) + 5, C.ink, "center", 15);
      mtext(c, "f(x) = x^{-p}", v.X(narrow ? 6 : 4.6), v.Y(Math.max(f(narrow ? 6 : 4.6), 0.12)) - 30, C.ink, "left", 15);
      if (st >= 1 && shift >= 1) mtext(c, "\\text{left over}", v.X(0.5), v.Y(1) - 8, C.accent, "center", 13);

      // ---- right: the total area of the boxes against N ----
      const low = N => integral(1, N + 1), up = N => 1 + integral(1, N);
      const ceil = 1 + I, shown = st === 0 ? Math.floor(B * t + 1e-9) : st === 1 ? B : Math.round(B + (M - B) * ease(t));
      const top = Math.min(up(M) * 1.45, isFinite(ceil) ? ceil * 1.2 : Infinity);
      const u = axes(c, rr, [0, M + 1, 0, top], "N", [5, nice(top)]);
      mtext(c, "\\text{their total }S_N = a_1 + \\cdots + a_N", u.l, u.t - 12, C["ink-soft"], "left", 14);
      c.save(); c.beginPath(); c.rect(u.l, u.t, u.w, u.h); c.clip();
      const curve = (fn, last, col) => { if (last < 1) return; c.strokeStyle = col; c.lineWidth = 2.2; path(c, u, sample(N => [N, fn(N)], 1, Math.max(1.001, last), 200)); };
      const upperTo = st === 0 ? 0 : st === 1 ? 1 + (B - 1) * ease(clamp((t - 0.6) / 0.4)) : shown;
      if (st >= 1 && upperTo > 1) {                              // the room left for S_N
        c.fillStyle = C.flat; c.globalAlpha = 0.14; c.beginPath();
        const xs = sample(N => N, 1, upperTo, 120);
        xs.forEach((N, i) => (i ? c.lineTo(u.X(N), u.Y(up(N))) : c.moveTo(u.X(N), u.Y(up(N)))));
        xs.slice().reverse().forEach(N => c.lineTo(u.X(N), u.Y(low(N)))); c.fill(); c.globalAlpha = 1;
      }
      curve(low, shown, C.rise);
      curve(up, upperTo, C.accent);
      if (st === 2 && isFinite(ceil) && ceil <= top) { c.strokeStyle = C.ink; c.lineWidth = 1.4; c.setLineDash([6, 5]); line(c, u.l, u.Y(ceil), u.l + u.w, u.Y(ceil)); c.setLineDash([]); }
      for (let N = 1; N <= shown; N++) dot(c, u.X(N), u.Y(sums[N]), shown > 16 ? 3 : 4, C.ink);
      c.restore();
      if (shown >= 6) mtext(c, "\\int_1^{N+1}\\! f", u.X(Math.min(shown, 24)), u.Y(low(Math.min(shown, 24))) + 30, C.rise, "center", 14);
      if (upperTo >= 6) mtext(c, "a_1 + \\int_1^{N}\\! f", u.X(Math.min(upperTo, 17)), u.Y(up(Math.min(upperTo, 17))) - 22, C.accent, "center", 14);
      if (st === 2) {
        if (isFinite(ceil) && ceil <= top) mtext(c, `\\text{ceiling } ${ceil.toFixed(3)}`, u.l + 8, u.Y(ceil) - 8, C.ink, "left", 14);
        else mtext(c, isFinite(ceil) ? `\\text{ceiling } ${ceil.toFixed(1)}\\ \\uparrow` : "\\text{no ceiling: both integrals grow forever}", u.l + 8, u.t + 16, C.ink, "left", 14);
      }

      $("int-p-out").textContent = p.toFixed(2);
      let sum = 0; for (let n = 1; n < 2000; n++) sum += n ** -p;
      if (p > 1) sum += 2000 ** (1 - p) / (p - 1) + 0.5 * 2000 ** -p;   // Euler–Maclaurin tail
      const P = p.toFixed(2);
      rich($("int-note"), [
        "Can an integral tell us what a sum does? Stand a box of height \\(a_n = f(n)\\) on each \\([n, n + 1]\\). The graph falls, so every box pokes out above it: on the right, the total \\(S_N\\) stays above \\(\\int_1^{N+1} f\\).",
        "Slide the same boxes one step left. Their areas do not change, but now they fit under the graph, all but the first. So \\(S_N\\) also stays below \\(a_1 + \\int_1^{N} f\\).",
        isFinite(I)
          ? `\\(p = ${P} \\gt 1\\): the upper curve levels off, so \\(S_N\\) climbs but cannot pass the ceiling. The series converges (to about \\(${sum.toFixed(3)}\\)). Drag \\(p\\) down to \\(1\\) and watch the ceiling leave.`
          : `\\(p = ${P} \\le 1\\): the lower curve keeps growing and \\(S_N\\) sits above it, so the series diverges. Drag \\(p\\) above \\(1\\) to get a ceiling.`
      ][st]);
      S.labels(["\\(S_N \\ge \\int_1^{N+1} f\\)", "\\(S_N \\le a_1 + \\int_1^{N} f\\)", "the integral decides"]);
      S.formula([
        `S_N \\;\\ge\\; ${hot("\\int_1^{N+1} f(x)\\,dx")}`,
        `S_N \\;\\le\\; ${hot("a_1 + \\int_1^{N} f(x)\\,dx")}`,
        `\\int_1^{N+1} f \\;\\le\\; ${hot("S_N")} \\;\\le\\; a_1 + \\int_1^{N} f`
      ][st]);
    });
    pIn.addEventListener("input", () => S.settle());
    S.st = 0; S.sync();
  })();

  // ======== Figure 2: alternating series, as hops along a number line ========
  (() => {
    const canvas = $("demo-alt-canvas"), nIn = $("alt-n");
    const fact = n => { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; };
    const pre = {
      harm: { b: n => 1 / n, S: Math.LN2, tex: "\\ln 2", bt: "\\tfrac1n", term: k => (k === 1 ? "1" : `\\tfrac{1}{${k}}`), max: 30, back: 6 },
      sq: { b: n => 1 / (n * n), S: Math.PI ** 2 / 12, tex: "\\tfrac{\\pi^2}{12}", bt: "\\tfrac1{n^2}", term: k => (k === 1 ? "1" : `\\tfrac{1}{${k}^2}`), max: 30, back: 6 },
      fact: { b: n => 1 / fact(n), S: 1 - 1 / Math.E, tex: "1 - \\tfrac1e", bt: "\\tfrac1{n!}", term: k => (k === 1 ? "1" : `\\tfrac{1}{${k}!}`), max: 10, back: 2 },
    };
    let cur = pre.harm;
    const S = steps($("demo-alt"), { names: ["Hop", "Bracket", "Error bound"], dur: [6, 3.5, 2], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), n = Math.min(+nIn.value, cur.max), p = cur, { st, t } = S;
      c.clearRect(0, 0, w, h);
      const P = [0]; for (let k = 1; k <= n + 1; k++) P.push(P[k - 1] + (-1) ** (k - 1) * p.b(k));
      const first = Math.max(1, n + 1 - p.back);                   // only the latest hops; earlier ones scroll away
      const ends = P.slice(first - 1);
      let lo = Math.min(...ends, p.S), hi = Math.max(...ends, p.S);
      const pad = (hi - lo) * 0.09; lo -= pad; hi += pad;          // the window closes in as n grows
      const X = x => 18 + ((x - lo) / (hi - lo)) * (w - 36);
      const rows = n + 2 - first, axisY = h - 30, gap = Math.min(46, (h * 0.58 - 20) / 7), rowY = i => 30 + i * gap;
      const bars = n + 1 - first, barTop = 30 + 7 * gap + 6, barGap = Math.max(5, Math.min(13, (axisY - barTop - 58) / Math.max(1, bars)));

      // the number line
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2; line(c, 8, axisY, w - 8, axisY);
      const step = nice(hi - lo) * (w < 560 ? 2 : 1), digits = Math.max(0, Math.min(10, Math.ceil(-Math.log10(step) - 1e-9)));
      c.font = "11px 'IBM Plex Sans', sans-serif"; c.textAlign = "center";
      for (let x = Math.ceil(lo / step) * step; x <= hi; x += step) {
        line(c, X(x), axisY, X(x), axisY + 5); c.fillStyle = C["ink-faint"]; c.fillText((Math.abs(x) < step / 2 ? 0 : x).toFixed(digits), X(x), axisY + 18);
      }
      c.strokeStyle = C.accent; c.lineWidth = 1.5; c.setLineDash([6, 5]); line(c, X(p.S), 12, X(p.S), axisY); c.setLineDash([]);
      mtext(c, `S = ${p.tex}`, X(p.S) + 6, 14, C.accent, "left", 14);

      // the hops: right for a plus, left for a minus
      const upTo = st === 0 ? rows * t : rows;
      for (let i = 0; i < rows; i++) {
        const k = first + i, q = clamp(upTo - i); if (q <= 0) break;
        const from = P[k - 1], to = from + (P[k] - from) * ease(q), y = rowY(i) + gap * 0.55, col = k % 2 ? C.rise : C.fall;
        const next = k === n + 1;                                  // the first term left out
        c.globalAlpha = next && st < 2 ? 0.45 : st === 2 && !next && k !== n ? 0.3 : 1;
        c.strokeStyle = col; c.lineWidth = next && st === 2 ? 4 : 2.6; if (next && st < 2) c.setLineDash([5, 4]);
        line(c, X(from), y, X(to), y); c.setLineDash([]);
        const dir = P[k] > from ? 1 : -1, len = Math.min(8, Math.abs(X(to) - X(from)) * 0.7);
        c.fillStyle = col; c.beginPath(); c.moveTo(X(to), y); c.lineTo(X(to) - dir * len, y - 5); c.lineTo(X(to) - dir * len, y + 5); c.fill();
        if (i < rows - 1 && q >= 1) { c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.setLineDash([2, 3]); line(c, X(P[k]), y, X(P[k]), y + gap); c.setLineDash([]); }
        c.globalAlpha = 1;
        if (q > 0.3) mtext(c, `${k % 2 ? "+" : "-"}${p.term(k)}`, X(from) + dir * 7, y - 9, col, dir > 0 ? "left" : "right", 15);   // by the tail, clear of the line at S
        if (q >= 1) { dot(c, X(P[k]), y, 3.5, C.ink); if (k === n) mtext(c, `S_{${n}}`, X(P[k]) + (dir > 0 ? 9 : -9), y + 6, C.ink, dir > 0 ? "left" : "right", 15); }
      }

      // the brackets: S is between each pair of neighbouring partial sums, and each pair sits inside the last
      if (st >= 1) {
        const count = st === 1 ? bars * t : bars;
        for (let i = 0; i < bars; i++) {
          const k = first + i, q = clamp(count - i); if (q <= 0) break;
          const a = Math.min(P[k], P[k + 1]), b = Math.max(P[k], P[k + 1]), y = barTop + i * barGap;
          c.fillStyle = C.accent; c.globalAlpha = (0.14 + 0.5 * (i / Math.max(1, bars - 1))) * ease(q);
          c.fillRect(X(a), y, Math.max(2, X(b) - X(a)), barGap - 2); c.globalAlpha = 1;
        }
        if (st === 1 && count >= bars) mtext(c, "\\text{nested brackets}", X(Math.min(P[n], P[n + 1])) - 10, barTop + (bars - 1) * barGap + barGap / 2 + 4, C.accent, "right", 14);
      }
      // the error, against the next hop
      if (st === 2) {
        const measure = (a, b, y, col, text) => {
          c.strokeStyle = col; c.lineWidth = 3; line(c, X(a), y, X(b), y);
          c.lineWidth = 1.5; [a, b].forEach(x => line(c, X(x), y - 6, X(x), y + 6));
          const right = (X(a) + X(b)) / 2 < w / 2;
          mtext(c, text, right ? Math.max(X(a), X(b)) + 9 : Math.min(X(a), X(b)) - 9, y + 4, col, right ? "left" : "right", 14);
        };
        const y = barTop + bars * barGap + 14;
        measure(P[n], p.S, y, C.accent, `\\text{error } |S - S_{${n}}|`);
        measure(P[n], P[n] + (P[n + 1] - P[n]) * ease(t), y + 24, C.ink, `\\text{next term } b_{${n + 1}}`);
      }

      $("alt-n-out").textContent = n;
      const err = Math.abs(p.S - P[n]), bn = p.b(n + 1);
      rich($("alt-note"), [
        `Walk along the number line: right by \\(b_1\\), left by \\(b_2\\), right by \\(b_3\\), with \\(b_n = ${p.bt}\\) shrinking to \\(0\\). Each hop crosses \\(S\\) but falls short of where the last one began. Where can you end up?`,
        "Each pair of neighbouring stops has \\(S\\) between them. Because the hops shrink, each bracket sits inside the one before, and their widths go to \\(0\\): they close in on exactly one point.",
        `So stopping at \\(S_{${n}} = ${P[n].toFixed(6)}\\) cannot be off by more than the hop you did not take: \\(${sci(err)} \\le ${sci(bn)}\\). Drag \\(n\\) and the window closes in.`
      ][st]);
      S.labels(["right, left, right", "\\(S\\) stays trapped", "\\(|S - S_n| \\le b_{n+1}\\)"]);
      S.formula([
        `S_n = b_1 - b_2 + b_3 - \\cdots \\pm b_n, \\qquad ${hot(`b_n = ${p.bt} \\searrow 0`)}`,
        `${hot("S \\text{ lies between } S_n \\text{ and } S_{n+1}")}`,
        `|S - S_{${n}}| = ${sci(err)} \\;\\le\\; ${hot(`b_{${n + 1}} = ${sci(bn)}`)}`
      ][st]);
    });
    nIn.addEventListener("input", () => { if (S.st < 2) S.st = 2; S.settle(); });
    $("alt-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-a]"); if (!b) return;
      cur = pre[b.dataset.a];
      nIn.max = cur.max; if (+nIn.value > cur.max) nIn.value = cur.max;
      $("alt-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      S.settle();
    });
    $("alt-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.st = 0; S.sync();
  })();
})();

// "Which test?": the table above as a path of yes/no questions, with examples to try it on
(() => {
  const { $, rich } = window.Lesson;
  // the questions follow the table, except that signs are checked before the two tests that need positive terms
  const Q = [
    { ask: "Do the terms tend to \\(0\\)?", stop: false, test: "Divergence test",
      end: "If the terms do not tend to \\(0\\), the series diverges. Nothing else is needed." },
    { ask: "Is it geometric, \\(\\sum ar^{n-1}\\), or a \\(p\\)-series, \\(\\sum \\frac1{n^p}\\)?", stop: true, test: "Read off the answer",
      end: "Geometric: converges when \\(|r| \\lt 1\\). \\(p\\)-series: converges when \\(p \\gt 1\\)." },
    { ask: "Do the signs alternate, \\(\\sum (-1)^n b_n\\)?", stop: true, test: "Alternating series test",
      end: "If \\(b_n\\) decreases to \\(0\\), it converges. Then run \\(\\sum b_n\\) through the path again to decide whether it converges absolutely." },
    { ask: "Is it a rational or algebraic function of \\(n\\)?", stop: true, test: "(Limit) comparison with a \\(p\\)-series",
      end: "Keep the highest powers on top and bottom to find the \\(p\\)-series to compare with." },
    { ask: "Is it \\(f(n)\\) for a positive, decreasing \\(f\\) that is easy to integrate?", stop: true, test: "Integral test",
      end: "The series and \\(\\int_1^\\infty f\\) converge or diverge together." },
    { ask: "Are there factorials, or a constant power \\(c^n\\) beside powers of \\(n\\)?", stop: true, test: "Ratio test",
      end: "Find \\(\\lim |a_{n+1}/a_n|\\)." },
    { ask: "Is the whole term an \\(n\\)-th power, \\((\\ldots)^n\\)?", stop: true, test: "Root test",
      end: "Find \\(\\lim \\sqrt[n]{|a_n|}\\)." },
  ];
  // at: the question that settles it; hints: what to look at again after a wrong answer
  const ex = {
    frac: { at: 0, end: "\\(\\frac{n}{n + 1} \\to 1 \\ne 0\\), so the series diverges." },
    p: { at: 1, end: "\\(\\sum n^{-3/2}\\) is a \\(p\\)-series with \\(p = \\tfrac32 \\gt 1\\): it converges." },
    rat: { at: 3, end: "Compare with \\(\\frac1{n^2}\\): the ratio of the terms tends to \\(1\\), and \\(\\sum \\frac1{n^2}\\) converges, so this converges." },
    alt: { at: 2, end: "\\(\\frac1{\\sqrt n}\\) decreases to \\(0\\), so it converges. But \\(\\sum \\frac1{\\sqrt n}\\) is a \\(p\\)-series with \\(p = \\tfrac12\\), which diverges: the convergence is conditional." },
    log: { at: 4, end: "With \\(u = \\ln x\\), \\(\\int_2^t \\frac{dx}{x \\ln x} = \\ln(\\ln t) - \\ln(\\ln 2) \\to \\infty\\): it diverges." },
    geo: { at: 5, end: "\\(\\frac{|a_{n+1}|}{|a_n|} = \\tfrac13\\big(1 + \\tfrac1n\\big)^3 \\to \\tfrac13 \\lt 1\\): it converges absolutely." },
    root: { at: 6, end: "\\(\\sqrt[n]{a_n} = \\frac{2n + 3}{3n + 2} \\to \\tfrac23 \\lt 1\\): it converges absolutely." },
  };
  const hints = {
    frac: ["Divide top and bottom by \\(n\\): what is the limit?"],
    p: ["\\(n^{-3/2} \\to 0\\).", "It has the form \\(\\frac1{n^p}\\)."],
    rat: ["The degree on the bottom is larger.", "\\(n^3 + 2\\) is not a single power of \\(n\\), and there is no constant ratio.", "Every term is positive.", "Both top and bottom are polynomials."],
    alt: ["\\(\\frac1{\\sqrt n} \\to 0\\).", "The factor \\((-1)^{n-1}\\) rules out a plain \\(p\\)-series.", "Look at the factor \\((-1)^{n-1}\\)."],
    log: ["\\(n \\ln n \\to \\infty\\), so the terms do tend to \\(0\\).", "The \\(\\ln n\\) means it is not a \\(p\\)-series.", "Every term is positive.", "\\(\\ln n\\) is not a power of \\(n\\).", "\\(\\frac1{x \\ln x}\\) has an easy antiderivative: try \\(u = \\ln x\\)."],
    geo: ["Exponentials outgrow powers.", "The \\(n^3\\) spoils both forms.", "Every term is positive.", "\\(3^n\\) is not algebraic in \\(n\\).", "\\(x^3 3^{-x}\\) takes three rounds of parts: not the easy way.", "There is a \\(3^n\\) beside \\(n^3\\)."],
    root: ["The base tends to \\(\\tfrac23\\), so its \\(n\\)-th power tends to \\(0\\).", "The base changes with \\(n\\), so it is not geometric.", "Every term is positive.", "The exponent is \\(n\\), so it is not algebraic.", "There is no easy antiderivative.", "There are no factorials, and the base is not a constant.", "The whole term is raised to the power \\(n\\)."],
  };
  const list = $("which-list"), pills = $("which-pre");
  let cur = "free", answers = [], note = "";
  const el = (tag, cls, text) => { const e = document.createElement(tag); if (cls) e.className = cls; if (text) rich(e, text); return e; };
  const done = () => {                                             // the index of the question that settled it, or -1
    const i = answers.length - 1;
    return i >= 0 && answers[i] === Q[i].stop ? i : -1;
  };
  function draw() {
    list.textContent = "";
    const end = done(), stuck = end < 0 && answers.length === Q.length;
    for (let i = 0; i < Math.min(Q.length, answers.length + (end < 0 ? 1 : 0)); i++) {
      const li = el("li", i < answers.length ? "past" : "now");
      li.append(el("span", "which-ask", Q[i].ask));
      const row = el("span", "which-btns");
      [true, false].forEach(v => {
        const b = el("button", "", v ? "Yes" : "No");
        b.type = "button";
        b.setAttribute("aria-pressed", String(answers[i] === v));
        b.addEventListener("click", () => choose(i, v));
        row.append(b);
      });
      li.append(row);
      list.append(li);
    }
    const out = $("which-end");
    out.textContent = "";
    if (note) out.append(el("p", "which-hint", note));
    if (end >= 0) {
      out.append(el("p", "which-test", Q[end].test), el("p", "", cur === "free" ? Q[end].end : ex[cur].end));
    } else if (stuck) {
      out.append(el("p", "which-test", "No shape in the table fits"), el("p", "", "Try a direct comparison, or rewrite the term, and start again."));
    }
  }
  function choose(i, v) {
    note = "";
    if (cur !== "free") {
      const right = i === ex[cur].at ? Q[i].stop : !Q[i].stop;
      if (v !== right) { note = "Look again. " + hints[cur][i]; answers.length = i; draw(); return; }
    }
    answers.length = i;
    answers.push(v);
    draw();
  }
  pills.addEventListener("click", e => {
    const b = e.target.closest("button[data-s]"); if (!b) return;
    cur = b.dataset.s; answers = []; note = "";
    pills.querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    draw();
  });
  $("which-reset").addEventListener("click", () => { answers = []; note = ""; draw(); });
  pills.querySelector("button").setAttribute("aria-pressed", "true");
  draw();
})();
