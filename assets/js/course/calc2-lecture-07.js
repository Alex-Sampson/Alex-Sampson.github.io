// Calculus II, Lecture 7: the epsilon–N game; terms and partial sums of a series. Both play in stages.
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp } = window.Lesson;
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
        c.font = "italic 15px 'Source Serif 4', serif"; c.fillStyle = C.ink; c.textAlign = "left"; c.fillText("N", v.X(xN) + 4, v.t + 16);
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
