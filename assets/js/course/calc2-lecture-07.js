// Calculus II, Lecture 7: the epsilon–N game; terms and partial sums of a series. Both play in stages.
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const M = 40;

  // ======== Figure 1: epsilon and N ========
  (() => {
    const canvas = $("demo-seq-canvas"), eIn = $("seq-eps");
    const pre = {
      inv: { a: n => 1 / n, L: 0, box: [-1.2, 1.2], tex: "\\tfrac1n" },
      rat: { a: n => (3 + 5 * n * n) / (n + n * n), L: 5, box: [3.6, 6.4], tex: "\\tfrac{3 + 5n^2}{n + n^2}" },
      alt: { a: n => (-1) ** n * 3 * (2 / 3) ** (n - 1), L: 0, box: [-3.3, 3.3], tex: "(-1)^n\\,3\\big(\\tfrac23\\big)^{n-1}" },
      osc: { a: n => (-1) ** n, L: 0, box: [-1.6, 1.6], none: true, tex: "(-1)^n" },
    };
    let cur = pre.inv;
    // epsilon on a log scale from 0.005 to 2
    const epsOf = s => 0.005 * 400 ** s;
    // smallest N with |a_n - L| < eps for every n > N (checked far out; all four tails are eventually monotone)
    const findN = (p, eps) => {
      if (p.none) return eps > 1 ? 0 : null;
      let last = 0;
      for (let n = 1; n <= 200000; n++) if (Math.abs(p.a(n) - p.L) >= eps) last = n;
      return last;
    };
    const S = steps($("demo-seq"), {
      names: ["Pick ε", "Find N", "Shrink ε"], dur: [1.4, 2.2, 4], formula: true, redraw: () => redraw(),
      drive: { input: eIn, value: (st, t) => (st < 2 ? 0.75 : 0.75 - 0.6 * ease(t)).toFixed(3) }
    });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = cur, eps = epsOf(+eIn.value), N = findN(p, eps), { st, t } = S;
      c.clearRect(0, 0, w, h);
      const span = p.box[1] - p.box[0];
      const v = axes(c, [46, 10, w - 60, h - 34], [0, M + 1, p.box[0], p.box[1]], "n", [5, span > 4 ? 1 : span > 2 ? 0.5 : 0.25]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      const band = st === 0 && !S.manual ? ease(t) : 1;
      c.fillStyle = C.accent; c.globalAlpha = 0.12 * band;
      c.fillRect(v.l, v.Y(p.L + eps), v.w, v.Y(p.L - eps) - v.Y(p.L + eps)); c.globalAlpha = band;
      c.strokeStyle = C.accent; c.lineWidth = 1.2; c.setLineDash([5, 4]);
      [p.L + eps, p.L - eps].forEach(y => line(c, v.l, v.Y(y), v.l + v.w, v.Y(y)));
      c.setLineDash([]); c.globalAlpha = 1; c.lineWidth = 1.6; line(c, v.l, v.Y(p.L), v.l + v.w, v.Y(p.L));
      // the line at N slides in from the right until every term past it is inside the band
      const target = N === null ? 0.5 : Math.min(N, M) + 0.5;
      const xN = st === 1 && !S.manual ? M + 0.5 - (M - target + 0.5) * ease(t) : st >= 1 ? target : null;
      if (xN !== null && (N !== null || st === 1)) {
        c.fillStyle = C.rise; c.globalAlpha = 0.06; c.fillRect(v.X(xN), v.t, v.l + v.w - v.X(xN), v.h); c.globalAlpha = 1;
        c.strokeStyle = C.ink; c.lineWidth = 1.4; c.setLineDash([3, 4]); line(c, v.X(xN), v.t, v.X(xN), v.t + v.h); c.setLineDash([]);
        mtext(c, "N", v.X(xN) + 4, v.t + 16, C.ink, "left", 15);
      }
      for (let n = 1; n <= M; n++) {
        const out = Math.abs(p.a(n) - p.L) >= eps;
        const col = st === 0 ? C["ink-soft"] : out ? C.fall : xN !== null && n > xN ? C.rise : C["ink-faint"];
        dot(c, v.X(n), v.Y(p.a(n)), 4, col);
      }
      c.restore();
      $("seq-eps-out").textContent = eps < 0.1 ? eps.toFixed(3) : eps.toFixed(2);
      const E = eps < 0.1 ? eps.toFixed(3) : eps.toFixed(2);
      let msg;
      if (st === 0) msg = `The challenge: a band of half-width \\(\\varepsilon = ${E}\\) around the proposed limit \\(L = ${p.L}\\).`;
      else if (p.none) msg = N === null ? `No band of half-width \\(\\varepsilon = ${E} \\le 1\\) around any \\(L\\) holds both \\(-1\\) and \\(1\\), so no \\(N\\) works: the sequence diverges.` : `With \\(\\varepsilon \\gt 1\\) the band around \\(0\\) holds every term, but the definition needs <em>every</em> \\(\\varepsilon \\gt 0\\). Make \\(\\varepsilon\\) smaller.`;
      else msg = `\\(N = ${N}\\): every term after \\(a_{${N}}\\) is within \\(\\varepsilon\\) of \\(L = ${p.L}\\)${N > M ? " (past the edge of the plot)" : ""}; the red terms are the ones outside the band. ${st === 2 ? "As \\(\\varepsilon\\) shrinks, \\(N\\) grows, but some \\(N\\) always works: that is what \\(a_n \\to L\\) means." : ""}`;
      rich($("seq-note"), msg);
      S.labels(["a band \\(L \\pm \\varepsilon\\)", "past \\(N\\), every term is inside", "smaller \\(\\varepsilon\\), larger \\(N\\)"]);
      const Ntex = N === null ? "\\text{no } N \\text{ works}" : `N = ${N}`;
      S.formula([
        `${hot("\\underbrace{|a_n - L| \\lt \\varepsilon}_{\\text{inside the band}}")}\\qquad \\varepsilon = ${E}`,
        `|a_n - L| \\lt \\varepsilon \\quad ${hot("\\underbrace{\\text{for every } n \\gt N}_{\\text{from some point on}}")}\\qquad ${hot(Ntex)}`,
        p.none ? `\\varepsilon = ${E}:\\quad ${hot(Ntex)} \\quad\\Rightarrow\\quad ${p.tex} \\text{ diverges}` : `\\varepsilon = ${E}:\\ ${hot(Ntex)} \\qquad ${hot(`\\underbrace{\\lim_{n \\to \\infty} ${p.tex} = ${p.L}}_{\\text{every } \\varepsilon \\text{ has an } N}`)}`
      ][st]);
    });
    $("seq-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-s]"); if (!b) return;
      cur = pre[b.dataset.s];
      $("seq-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      S.settle();
    });
    $("seq-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.st = 1; S.sync();
  })();

  // ======== Figure 2: partial sums ========
  (() => {
    const canvas = $("demo-ser-canvas"), rIn = $("ser-r"), rWrap = $("ser-r-wrap");
    const K = 30;
    let kind = "geo";
    const term = (n, r) => (kind === "geo" ? r ** (n - 1) : kind === "tele" ? 1 / (n * (n + 1)) : 1 / n);
    const S = steps($("demo-ser"), { names: ["Terms", "Stack them", "The sum"], dur: [2.4, 4.5, 1.5], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), r = Math.round(+rIn.value * 100) / 100, { st, t } = S;
      c.clearRect(0, 0, w, h);
      const P = []; let s = 0;
      for (let n = 1; n <= K; n++) { s += term(n, r); P.push(s); }
      const sum = kind === "geo" ? (Math.abs(r) < 1 ? 1 / (1 - r) : null) : kind === "tele" ? 1 : null;
      const vals = P.concat([0, 1, sum ?? 0]);
      let lo = Math.min(...vals), hi = Math.max(...vals);
      lo = Math.max(lo, -6); hi = Math.min(hi, 22);
      const pad = (hi - lo) * 0.08 || 1, span = hi - lo;
      const v = axes(c, [46, 10, w - 60, h - 34], [0, K + 1, lo - pad, hi + pad], "n", [5, span > 12 ? 4 : span > 5 ? 1 : 0.5]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      const bw = Math.max(2, (v.X(1) - v.X(0)) * 0.5);
      const bar = (n, y0, y1, col, alpha) => { c.fillStyle = col; c.globalAlpha = alpha; c.fillRect(v.X(n) - bw / 2, Math.min(v.Y(y0), v.Y(y1)), bw, Math.abs(v.Y(y1) - v.Y(y0))); c.globalAlpha = 1; };
      // 1 · the terms, one after another
      const shownTerms = st === 0 ? K * t : K;
      for (let n = 1; n <= K; n++) {
        const q = clamp(shownTerms - n + 1);
        if (q > 0) bar(n, 0, term(n, r) * ease(q), C["ink-faint"], st === 0 ? 0.6 : 0.3);
      }
      // 2 · each term stacked on the sum before it: the partial sums
      const upTo = st === 1 ? K * t : st === 2 ? K : 0;
      let last = 0, count = 0;
      for (let n = 1; n <= K; n++) {
        const q = clamp(upTo - n + 1);
        if (q <= 0) break;
        const base = n > 1 ? P[n - 2] : 0;
        bar(n, base, base + term(n, r) * ease(q), C.rise, 0.45);
        if (q >= 1) { dot(c, v.X(n), v.Y(P[n - 1]), 3.5, C.rise); last = P[n - 1]; count = n; }
        if (n > 1 && q >= 1) { c.strokeStyle = C.rise; c.lineWidth = 1; c.globalAlpha = 0.6; line(c, v.X(n - 1), v.Y(P[n - 2]), v.X(n), v.Y(base)); c.globalAlpha = 1; }
      }
      // 3 · the sum, if there is one
      if (st === 2 && sum !== null) {
        c.globalAlpha = ease(t); c.strokeStyle = C.accent; c.lineWidth = 1.8; c.setLineDash([6, 5]);
        line(c, v.l, v.Y(sum), v.l + v.w, v.Y(sum)); c.setLineDash([]); c.globalAlpha = 1;
      }
      c.restore();
      $("ser-r-out").textContent = r.toFixed(2);
      rWrap.hidden = kind !== "geo";
      const an = kind === "geo" ? `${r}^{n-1}` : kind === "tele" ? "\\tfrac{1}{n(n+1)}" : "\\tfrac1n";
      let verdict;
      if (kind === "geo") verdict = Math.abs(r) < 1
        ? `\\(r = ${r}\\): \\(S_{30} = ${P[K - 1].toFixed(5)}\\), and the sum is \\(\\tfrac{1}{1 - r} = ${sum.toFixed(5)}\\).`
        : r === -1 ? "\\(r = -1\\): the partial sums alternate \\(1, 0, 1, 0, \\ldots\\) and never settle: divergent."
        : "\\(|r| \\ge 1\\): the terms do not go to \\(0\\), so the series diverges.";
      else if (kind === "tele") verdict = `\\(S_{30} = 1 - \\tfrac{1}{31} = ${P[K - 1].toFixed(5)}\\), approaching the sum \\(1\\).`;
      else verdict = `The terms go to \\(0\\), but \\(S_{30} = ${P[K - 1].toFixed(4)}\\) keeps growing, roughly like \\(\\ln n\\): \\(S_{10^6} \\approx 14.39\\). The series diverges.`;
      rich($("ser-note"), [
        `The terms \\(a_n = ${an}\\), one after another (grey bars).`,
        `Stack each term on top of the total so far. The top of the stack after \\(n\\) terms is the partial sum \\(S_n\\)${count ? `: \\(S_{${count}} = ${last.toFixed(4)}\\)` : ""}.`,
        verdict
      ][st]);
      S.labels(["the terms \\(a_n\\)", "partial sums \\(S_n\\)", "the limit of \\(S_n\\)"]);
      const tail = sum !== null ? `= ${kind === "tele" ? "1" : `\\tfrac{1}{1 - r} = ${sum.toFixed(4)}`}` : "\\text{ does not exist: divergent}";
      S.formula([
        `${hot(`\\underbrace{a_n = ${an}}_{\\text{the terms}}`)}`,
        `${hot(`\\underbrace{S_n = a_1 + a_2 + \\cdots + a_n}_{\\text{stacked}}`)}${count ? `\\qquad S_{${count}} = ${last.toFixed(4)}` : ""}`,
        `\\sum_{n=1}^{\\infty} a_n = ${hot(`\\underbrace{\\lim_{n \\to \\infty} S_n}_{\\text{the sum}} ${tail}`)}`
      ][st]);
    });
    rIn.addEventListener("input", () => S.settle());
    $("ser-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-s]"); if (!b) return;
      kind = b.dataset.s;
      $("ser-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      S.settle();
    });
    $("ser-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.st = 2; S.sync();
  })();
})();

// Example 4 as a picture: 1 + 1/2 + 1/4 + ... fills a 2-by-1 rectangle
(() => {
  const { $, C, fit, line, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const canvas = $("demo-square-canvas"), nIn = $("square-n");
  const M = 12;
  const S = steps($("demo-square"), {
    names: ["The first term", "Keep halving", "What is missing", "Why it is 2"], dur: [1.6, 4, 3, 2], formula: true, redraw: () => redraw(),
    drive: { input: nIn, value: (st, t) => [1, 1 + Math.floor(6 * clamp(t / 0.95)), 7 + Math.round(5 * ease(t)), M][st] }
  });
  // piece 1 is the left square; after that, take half of what is left, across its longer side
  const pieces = [[0, 0, 1, 1]];
  for (let k = 1, R = [1, 0, 1, 1]; k < M; k++) {
    const [x, y, w, h] = R, wide = w >= h;
    pieces.push(wide ? [x, y, w / 2, h] : [x, y + h / 2, w, h / 2]);
    R = wide ? [x + w / 2, y, w / 2, h] : [x, y, w, h / 2];
  }
  const size = k => (k === 1 ? "1" : `\\tfrac{1}{${2 ** (k - 1)}}`);

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), n = +nIn.value, { st } = S;
    c.clearRect(0, 0, w, h);
    const u = Math.min((w - 24) / 2, h - 118);                        // the side of one unit square
    const ox = (w - 2 * u) / 2, oy = 8;
    const X = x => ox + x * u, Y = y => oy + (1 - y) * u;
    const copy = st === 3;
    pieces.slice(0, n).forEach(([x, y, pw, ph], i) => {
      const last = i === n - 1 && st < 3 && n > 1;
      c.fillStyle = last || (copy && i > 0) ? C.accent : C.rise;
      c.globalAlpha = copy && i > 0 ? 0.18 + (i % 2) * 0.14 : last ? 0.4 : 0.2 + (i % 2) * 0.16;
      c.fillRect(X(x), Y(y + ph), pw * u, ph * u); c.globalAlpha = 1;
      c.strokeStyle = C.card; c.lineWidth = 1.5; c.strokeRect(X(x), Y(y + ph), pw * u, ph * u);
      if (Math.min(pw, ph) * u > 26) mtext(c, size(i + 1), X(x + pw / 2), Y(y + ph / 2) + 6, C.ink, "center", Math.max(13, Math.min(26, ph * u / 5)));
    });
    c.strokeStyle = C.ink; c.lineWidth = 1.8; c.strokeRect(X(0), Y(1), 2 * u, u);
    c.setLineDash([5, 5]); c.lineWidth = 1; line(c, X(1), Y(0), X(1), Y(1)); c.setLineDash([]);
    if (st === 2 && n > 1) {                                           // the empty corner is as big as the last piece
      const [x, y, pw, ph] = pieces[n - 1];
      const g = pw < ph ? [x + pw, y, pw, ph] : [x, y - ph, pw, ph];
      c.strokeStyle = C.accent; c.lineWidth = 2; c.setLineDash([4, 3]); c.strokeRect(X(g[0]), Y(g[1] + g[3]), g[2] * u, g[3] * u); c.setLineDash([]);
    }

    // the same pieces laid end to end on a line, closing in on 2
    const ly = oy + u + 54;
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2; line(c, X(0), ly, X(2), ly);
    [0, 1, 2].forEach(v => { line(c, X(v), ly - 6, X(v), ly + 6); mtext(c, `${v}`, X(v), ly + 24, C["ink-soft"], "center", 13); });
    let s = 0;
    for (let k = 1; k <= n; k++) {
      const len = 2 ** -(k - 1);
      c.strokeStyle = k === n && st < 3 && n > 1 ? C.accent : C.rise; c.lineWidth = 9; c.globalAlpha = k % 2 ? 0.75 : 0.4; c.lineCap = "butt";
      line(c, X(s), ly, X(s + len), ly); c.globalAlpha = 1; s += len;
    }
    mtext(c, `S_{${n}}`, X(s), ly - 12, C.ink, s > 1.9 ? "right" : "center", 15);

    $("square-n-out").textContent = n;
    rich($("square-note"), [
      "Start with one unit square: the first term. The outline has room for exactly one more.",
      `Each new piece is half of the one before. After \\(${n}\\) term${n > 1 ? "s" : ""}, the total is \\(S_{${n}} = ${s.toFixed(n > 7 ? 4 : n - 1)}\\).`,
      `The empty corner is exactly as big as the last piece, \\(${size(n)}\\). So \\(S_{${n}} = 2 - ${size(n)}\\), and the gap shrinks to \\(0\\) without ever closing.`,
      "Every term after the first is half of the term before it. So all of them together are half of the whole sum: \\(S - 1 = \\tfrac12 S\\), which gives \\(S = 2\\). This is the step \\(S - rS = a\\) in the formula."
    ][st]);
    S.labels(["\\(a = 1\\)", "\\(r = \\tfrac12\\)", "\\(2 - S_n\\)", "\\(S - rS = a\\)"]);
    S.formula([
      `\\sum_{n=0}^{\\infty}\\frac{1}{2^n} = ${hot("1")} + \\tfrac12 + \\tfrac14 + \\tfrac18 + \\cdots`,
      `S_{${n}} = \\sum_{k=0}^{${n - 1}}\\Big(\\tfrac12\\Big)^k = ${hot(String(+s.toFixed(4)))}`,
      `S_{${n}} = 2 - ${hot(size(n))} \\;\\longrightarrow\\; 2`,
      `S = 1 + \\tfrac12 S \\quad\\Longrightarrow\\quad S = \\frac{1}{1 - \\tfrac12} = ${hot("2")}`
    ][st]);
  });
  S.st = 0; S.sync();
})();

// Telescoping: each term is a long bar minus a shorter one, and the shorter one is the next term's long bar
(() => {
  const { $, C, fit, line, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const canvas = $("demo-tele-canvas"), N = 5;
  const f = k => (k === 1 ? "1" : `\\tfrac{1}{${k}}`);
  const S = steps($("demo-tele"), { names: ["Split", "Cancel", "Slide together", "Limit"], dur: [3, 5, 3, 5], formula: true, redraw: () => redraw() });

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), { st, t } = S;
    c.clearRect(0, 0, w, h);
    const left = w < 480 ? 64 : 92, right = w - 18, X = x => left + x * (right - left);
    const axisY = h - 34, sumY = axisY - 40, top = 18, row = (sumY - 46 - top) / N, bar = Math.min(16, row * 0.34);
    const box = (a, b, y, height, col, alpha) => { c.globalAlpha = alpha; c.fillStyle = col; c.fillRect(X(a), y, X(b) - X(a), height); c.globalAlpha = 1; };
    const dashed = (a, b, y, height, col) => { c.strokeStyle = col; c.lineWidth = 1; c.setLineDash([3, 3]); c.strokeRect(X(a), y, X(b) - X(a), height); c.setLineDash([]); };

    const shown = st === 0 ? Math.min(N, Math.floor(t * (N + 0.6)) + (t >= 1 ? N : 0)) : N;
    const cancelled = st === 0 ? 0 : st === 1 ? Math.min(N - 1, Math.floor(t * N)) : N - 1;    // pairs struck out
    for (let k = 1; k <= shown; k++) {
      const y = top + (k - 1) * row + row / 2 - bar, dim = st === 3 ? 0.35 : 1;
      mtext(c, `${f(k)} - ${f(k + 1)}`, left - 10, y + bar + 5, C["ink-soft"], "right", 14);
      const plusGone = k > 1 && k - 1 <= cancelled, minusGone = k < N && k <= cancelled;
      if (plusGone) dashed(0, 1 / k, y, bar, C["ink-faint"]); else box(0, 1 / k, y, bar, C.rise, 0.75 * dim);
      if (minusGone) dashed(0, 1 / (k + 1), y + bar, bar, C["ink-faint"]); else box(0, 1 / (k + 1), y + bar, bar, C.accent, 0.75 * dim);
      mtext(c, `+${f(k)}`, X(1 / k) - 4, y + bar - 3, plusGone ? C["ink-faint"] : dim < 1 ? C.ink : C.card, "right", 12);
    }
    // the pair being struck out: equal lengths, one added and one taken away
    if (st === 1 && t < 1 && cancelled < N - 1) {
      const k = cancelled + 1, y = top + (k - 1) * row + row / 2;
      c.strokeStyle = C.ink; c.lineWidth = 2; c.strokeRect(X(0), y, X(1 / (k + 1)) - X(0), bar);
      c.strokeRect(X(0), y + row - bar, X(1 / (k + 1)) - X(0), bar);
      line(c, X(1 / (k + 1)), y + bar, X(1 / (k + 1)), y + row - bar);
    }

    // the sum, on the line from 0 to 1: the pieces each term leaves behind sit side by side
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2; line(c, X(0), axisY, X(1), axisY);
    [[0, "0"], [1 / 2, "\\tfrac12"], [1, "1"]].forEach(([v, s]) => { line(c, X(v), axisY - 5, X(v), axisY + 5); mtext(c, s, X(v), axisY + 24, C["ink-soft"], "center", 13); });
    let m = N;
    if (st === 2) {
      const e = ease(t);
      for (let k = 1; k <= N; k++) {
        const from = top + (k - 1) * row + row / 2 - bar, y = from + (sumY - from) * e;
        box(1 / (k + 1), 1 / k, y, bar * 2 - 4, C.rise, k % 2 ? 0.8 : 0.5);
      }
    }
    if (st === 3) {
      m = Math.round(N * Math.pow(60 / N, ease(t)));
      for (let k = 1; k <= m; k++) box(1 / (k + 1), 1 / k, sumY, bar * 2 - 4, C.rise, k % 2 ? 0.8 : 0.5);
    }
    if (st >= 2 && (st === 3 || t > 0.9)) {
      dashed(0, 1 / (m + 1), sumY, bar * 2 - 4, C.accent);
      mtext(c, `\\text{missing } \\tfrac{1}{${m + 1}}`, X(1 / (m + 1) / 2), sumY - 8, C.accent, "center", 13);
      mtext(c, `S_{${m}} = 1 - \\tfrac{1}{${m + 1}}`, X(0.66), sumY - 8, C.ink, "center", 14);
    }

    rich($("tele-note"), [
      "Each term is a difference of two lengths: add the blue bar, take away the red one.",
      "The red bar of one term is as long as the blue bar of the next, so the two cancel. Only the first blue bar and the last red bar survive.",
      `What survives is \\(1 - \\tfrac{1}{${N + 1}}\\). The pieces left by the separate terms fit side by side from \\(\\tfrac{1}{${N + 1}}\\) to \\(1\\).`,
      `With more terms the pieces keep filling leftward. The missing part, \\(\\tfrac{1}{${m + 1}}\\), goes to \\(0\\), so the series adds to \\(1\\).`
    ][st]);
    S.labels(["\\(\\tfrac1k - \\tfrac{1}{k+1}\\)", "neighbors", "\\(1 - \\tfrac{1}{n+1}\\)", "\\(n \\to \\infty\\)"]);
    const x = (k, gone) => (gone ? `\\cancel{${f(k)}}` : f(k));
    const sum = j => Array.from({ length: N }, (_, i) => {
      const k = i + 1;
      return `\\big(${x(k, k > 1 && k - 1 <= j)} - ${x(k + 1, k < N && k <= j)}\\big)`;
    }).join("+");
    S.formula([
      `S_{${N}} = ${sum(0)}`,
      `S_{${N}} = ${sum(cancelled)}`,
      `S_{${N}} = ${hot("1")} - ${hot(f(N + 1))} = \\tfrac{${N}}{${N + 1}}`,
      `\\sum_{n=1}^{\\infty}\\frac{1}{n(n+1)} = \\lim_{n\\to\\infty}\\Big(1 - \\frac{1}{n+1}\\Big) = ${hot("1")}`
    ][st]);
  });
  S.st = 0; S.sync();
})();
