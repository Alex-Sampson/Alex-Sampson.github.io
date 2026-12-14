// Calculus II, Lecture 9: why the ratio and root tests work: a geometric sequence caps the terms
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const canvas = $("demo-ratio-canvas"), rIn = $("ratio-r");
  const K = 30;
  // log|a_n|, computed in logs so that n^n and n! do not overflow
  const lgam = n => { let s = 0; for (let i = 2; i <= n; i++) s += Math.log(i); return s; };
  const pre = {
    cube: { la: n => 3 * Math.log(n) - n * Math.log(3), L: 1 / 3, Ltex: "\\tfrac13", an: "\\tfrac{n^3}{3^n}", r: [0.38, 0.95, 0.67], top: 3 },
    nn: { la: n => n * Math.log(n) - lgam(n), L: Math.E, Ltex: "e", an: "\\tfrac{n^n}{n!}", r: [1.05, 2.6, 1.8], top: 3.2 },
    sin: { la: n => Math.log(1 + Math.sin(n)) - n * Math.log(10), L: 0.1, Ltex: "\\tfrac1{10}", an: "\\tfrac{1 + \\sin n}{10^n}", r: [0.11, 0.5, 0.15], top: 0.6, root: true },
    p2: { la: n => -2 * Math.log(n), L: 1, Ltex: "1", an: "\\tfrac1{n^2}", r: [0.7, 0.9, 0.8], top: 1.3 },
    p1: { la: n => -Math.log(n), L: 1, Ltex: "1", an: "\\tfrac1n", r: [0.7, 0.9, 0.8], top: 1.3 },
  };
  let cur = pre.cube;
  const S = steps($("demo-ratio"), { names: ["Watch them settle", "Pick r", "Compare the terms", "Conclude"], dur: [4, 2, 3, 1.6], formula: true, redraw: () => redraw() });
  const setR = () => { [rIn.min, rIn.max] = cur.r; rIn.value = cur.r[2]; };
  const num = v => (v !== 0 && (Math.abs(v) < 0.001 || Math.abs(v) >= 1e4) ? `${v.toExponential(2).split("e")[0]}\\times 10^{${+v.toExponential(2).split("e")[1]}}` : v.toFixed(3));

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), p = cur, { st, t } = S, r = +rIn.value;
    c.clearRect(0, 0, w, h);
    const kind = p.L < 1 ? "cap" : p.L > 1 ? "floor" : "none";
    // what the test watches: the ratios, or (when they never settle) the n-th roots
    const q = []; for (let n = 1; n <= K; n++) q.push(p.root ? Math.exp(p.la(n) / n) : Math.exp(p.la(n + 1) - p.la(n)));
    // from N on the sequence stays on the good side of r (or, when L = 1, first gets past it)
    let N = 1;
    if (kind === "cap") { for (let n = 1; n <= K; n++) if (q[n - 1] > r) N = n + 1; }
    else if (kind === "floor") { for (let n = 1; n <= K; n++) if (q[n - 1] < r) N = n + 1; }
    else { N = q.findIndex(v => v > r) + 1; }
    // the geometric sequence, in logs: r^n for the root test, |a_N| r^(n - N) for the ratio test
    const lg = n => (p.root ? n * Math.log(r) : p.la(N) + (n - N) * Math.log(r));

    const narrow = w < 640;
    const lr = narrow ? [34, 30, w - 46, h * 0.42 - 44] : [38, 30, (w - 38) * 0.42, h - 64];
    const rr = narrow ? [44, h * 0.42 + 30, w - 56, h * 0.58 - 66] : [lr[0] + lr[2] + 66, 30, w - lr[0] - lr[2] - 78, h - 64];

    // ---- left: the ratios (or roots) ----
    const v = axes(c, lr, [0, K + 1, 0, p.top], "n", [5, p.top > 2 ? 0.5 : p.top < 1 ? 0.1 : 0.25]);
    mtext(c, p.root ? "\\text{roots } \\sqrt[n]{|a_n|}" : "\\text{ratios } |a_{n+1}/a_n|", v.l, v.t - 13, C["ink-soft"], "left", 14);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    c.strokeStyle = C.ink; c.lineWidth = 1.3; line(c, v.l, v.Y(1), v.l + v.w, v.Y(1));
    if (p.L !== 1) { c.strokeStyle = C["ink-faint"]; c.setLineDash([3, 5]); line(c, v.l, v.Y(p.L), v.l + v.w, v.Y(p.L)); c.setLineDash([]); }
    if (st >= 1) {
      const e = st === 1 ? ease(t) : 1;
      c.fillStyle = C.accent; c.globalAlpha = 0.07; c.fillRect(v.X(N), v.t, (v.l + v.w - v.X(N)) * e, v.h); c.globalAlpha = 1;
      c.strokeStyle = C.accent; c.lineWidth = 2.2; line(c, v.l, v.Y(r), v.l + v.w * e, v.Y(r));
      c.lineWidth = 1.2; c.setLineDash([4, 4]); line(c, v.X(N), v.t, v.X(N), v.t + v.h); c.setLineDash([]);
    }
    const shown = st === 0 ? Math.floor(1 + (K - 1) * t) : K;
    for (let n = 1; n <= shown; n++) dot(c, v.X(n), v.Y(Math.min(q[n - 1], p.top * 0.98)), 3.2, st === 0 || n >= N ? C.rise : C.flat);
    c.restore();
    mtext(c, "1", v.l + v.w - 4, v.Y(1) - 7, C.ink, "right", 13);
    if (st >= 1) {
      mtext(c, "r", v.l + 10, v.Y(r) - 8, C.accent, "left", 15);
      mtext(c, `N = ${N}`, v.X(N) + 5, v.t + 12, C.accent, "left", 13);
    }

    // ---- right: the terms themselves, on a log scale, where a geometric sequence is a straight line ----
    const E = []; for (let n = 1; n <= K; n++) E.push(p.la(n) / Math.LN10);
    const shownE = E.filter(e => e > -40);
    let lo = Math.min(...shownE), hi = Math.max(...shownE, st >= 2 ? lg(1) / Math.LN10 : -99);
    hi = Math.ceil(hi + 0.5); lo = Math.floor(lo - 0.5);
    const every = Math.max(1, Math.ceil((hi - lo) / 8));
    const u = axes(c, rr, [0, K + 1, lo, hi], "n", [5, 1e9]);
    c.clearRect(u.l - 34, u.t - 6, 32, u.h + 12);                  // axes() labels 0 here; powers of ten go in instead
    for (let e = Math.ceil(lo / every) * every; e <= hi; e += every) {
      c.strokeStyle = C.grid; c.lineWidth = 1; line(c, u.l, u.Y(e), u.l + u.w, u.Y(e));
      mtext(c, `10^{${e}}`, u.l - 7, u.Y(e) + 4, C["ink-faint"], "right", 12);
    }
    mtext(c, `\\text{terms } a_n = ${p.an} \\text{ (log scale)}`, u.l, u.t - 13, C["ink-soft"], "left", 14);
    c.save(); c.beginPath(); c.rect(u.l, u.t - 4, u.w, u.h + 8); c.clip();
    if (st >= 2) {
      const e = st === 2 ? ease(t) : 1, end = N + (K + 1 - N) * e;
      if (kind !== "none") {                                        // the side of the geometric line the terms are held to
        c.fillStyle = C.accent; c.globalAlpha = 0.07; c.beginPath();
        c.moveTo(u.X(N), u.Y(lg(N) / Math.LN10)); c.lineTo(u.X(end), u.Y(lg(end) / Math.LN10));
        const edge = kind === "cap" ? u.t + u.h : u.t;              // under a cap, or over a floor
        c.lineTo(u.X(end), edge); c.lineTo(u.X(N), edge); c.fill(); c.globalAlpha = 1;
      }
      c.strokeStyle = C.accent; c.lineWidth = 2.4; line(c, u.X(N), u.Y(lg(N) / Math.LN10), u.X(end), u.Y(lg(end) / Math.LN10));
    }
    for (let n = 1; n <= shown; n++) {
      const broken = kind === "none" && st >= 2 && n > N;           // L = 1: the terms climb over the geometric line
      dot(c, u.X(n), u.Y(Math.max(E[n - 1], lo)), 3.4, broken ? C.fall : st >= 1 && n < N ? C.flat : C.rise);
    }
    c.restore();
    if (st >= 2) {
      const mid = Math.min(K - 4, Math.max(N + 6, 16));
      mtext(c, p.root ? "r^n" : `a_{${N}}\\, r^{\\,n - ${N}}`, u.X(mid), u.Y(clamp((lg(mid) / Math.LN10 - lo) / (hi - lo)) * (hi - lo) + lo) + (kind === "floor" ? 26 : kind === "none" ? 24 : -12), C.accent, "center", 15);
    }

    $("ratio-r-out").textContent = r.toFixed(3);
    const what = p.root ? "roots \\(\\sqrt[n]{|a_n|}\\)" : "ratios \\(|a_{n+1}/a_n|\\)";
    const tail = p.root ? Math.pow(r, N) / (1 - r) : Math.exp(p.la(N)) / (1 - r);
    rich($("ratio-note"), [
      p.root ? `The ratios of \\(${p.an}\\) jump around and never settle, so watch the \\(n\\)-th roots instead: they head for \\(L = ${p.Ltex}\\).`
             : `Each term of \\(${p.an}\\), divided by the one before. The ratios head for \\(L = ${p.Ltex}\\). What does that say about the terms?`,
      kind === "cap" ? `\\(L \\lt 1\\) leaves room: pick \\(r\\) between \\(L\\) and \\(1\\). From \\(N = ${N}\\) on, all the ${what} are at most \\(r\\).`
        : kind === "floor" ? `\\(L \\gt 1\\) leaves room below: pick \\(r\\) between \\(1\\) and \\(L\\). From \\(N = ${N}\\) on, all the ${what} are at least \\(r\\).`
        : `\\(L = 1\\) leaves no room between \\(L\\) and \\(1\\). Try any \\(r \\lt 1\\): from \\(N = ${N}\\) on, the ratios are bigger than \\(r\\).`,
      kind === "cap" ? (p.root ? "So each term is at most \\(r^n\\): from there on they live under a geometric sequence." : "So each term is at most \\(r\\) times the one before: from there on they live under a geometric sequence.")
        : kind === "floor" ? "So each term is at least \\(r\\) times the one before: the terms are pushed up by a growing geometric sequence."
        : "So the terms shrink more slowly than the geometric sequence, and climb above it. It cannot hold them down.",
      kind === "cap" ? `A geometric series with \\(r \\lt 1\\) converges, so this tail does too: \\(\\sum_{n \\ge ${N}} |a_n| \\le ${num(Math.ceil(tail * 1000 - 1e-9) / 1000)}\\). The series converges absolutely. Drag \\(r\\): a smaller \\(r\\) is tighter, but you wait longer for it.`
        : kind === "floor" ? "The terms grow without bound instead of tending to \\(0\\), so the series diverges."
        : `No geometric sequence decides it. \\(\\sum \\tfrac1n\\) diverges and \\(\\sum \\tfrac1{n^2}\\) converges, and both have \\(L = 1\\): the test says nothing.`
    ][st]);
    S.labels([p.root ? "\\(\\sqrt[n]{|a_n|} \\to L\\)" : "\\(|a_{n+1}/a_n| \\to L\\)", kind === "floor" ? "\\(1 \\lt r \\lt L\\)" : kind === "cap" ? "\\(L \\lt r \\lt 1\\)" : "\\(r \\lt 1 = L\\)", "a geometric sequence", kind === "cap" ? "converges" : kind === "floor" ? "diverges" : "no verdict"]);
    const Q = p.root ? "\\sqrt[n]{|a_n|}" : "\\Big|\\frac{a_{n+1}}{a_n}\\Big|";
    S.formula([
      `${Q} \\to L = ${p.Ltex}`,
      kind === "cap" ? `${Q} \\le ${hot(`r = ${r.toFixed(3)}`)} \\lt 1 \\quad (n \\ge ${N})` : kind === "floor" ? `${Q} \\ge ${hot(`r = ${r.toFixed(3)}`)} \\gt 1 \\quad (n \\ge ${N})` : `${Q} \\gt ${hot(`r = ${r.toFixed(3)}`)} \\quad (n \\ge ${N})`,
      p.root ? `|a_n| \\le ${hot("r^n")}` : `|a_n| ${kind === "cap" ? "\\le" : "\\ge"} ${hot(`|a_{${N}}|\\, r^{\\,n - ${N}}`)}`,
      kind === "cap" ? `\\sum_{n \\ge ${N}} |a_n| \\le ${hot(p.root ? `\\frac{r^{${N}}}{1 - r}` : `\\frac{|a_{${N}}|}{1 - r}`)} \\lt \\infty` : kind === "floor" ? `|a_n| \\to \\infty: \\quad ${hot("\\text{diverges}")}` : `L = 1: \\quad ${hot("\\text{no verdict}")}`
    ][st]);
  });
  rIn.addEventListener("input", () => { if (S.st < 1) S.st = 3; S.settle(); });
  $("ratio-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-s]"); if (!b) return;
    cur = pre[b.dataset.s]; setR();
    $("ratio-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    S.run = null; S.manual = false; S.st = 0; S.t = 1; S.sync();
  });
  $("ratio-pre").querySelector('[data-s="cube"]').setAttribute("aria-pressed", "true");
  setR();
  S.st = 0; S.sync();
})();

// The comparison tests: two series term by term, the ratio of their terms, and their partial sums
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const canvas = $("demo-compare-canvas");
  const M = 24, K = 60;                                  // bars shown; partial sums shown
  const pre = {
    sq: { a: n => 1 / (n * n + 1), b: n => 1 / (n * n), A: "\\tfrac1{n^2 + 1}", B: "\\tfrac1{n^2}", c: 1, conv: true,
          direct: "a_n \\le b_n \\text{ and } \\sum b_n \\text{ converges}", says: true },
    har: { a: n => n / (n * n + 4), b: n => 1 / n, A: "\\tfrac{n}{n^2 + 4}", B: "\\tfrac1n", c: 1, conv: false,
           direct: "a_n \\le b_n \\text{ but } \\sum b_n \\text{ diverges}", says: false },
    log: { a: n => Math.log(n) / n, b: n => 1 / n, A: "\\tfrac{\\ln n}{n}", B: "\\tfrac1n", c: Infinity, conv: false,
           direct: "a_n \\ge b_n \\ (n \\ge 3) \\text{ and } \\sum b_n \\text{ diverges}", says: true },
    zero: { a: n => 1 / (n * n), b: n => 1 / n, A: "\\tfrac1{n^2}", B: "\\tfrac1n", c: 0, conv: true,
            direct: "a_n \\le b_n \\text{ but } \\sum b_n \\text{ diverges}", says: false },
  };
  let cur = pre.sq;
  const S = steps($("demo-compare"), { names: ["The terms", "Compare directly", "Take the ratio", "Add them up"], dur: [3, 2, 3.4, 3.6], formula: true, redraw: () => redraw() });

  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), p = cur, { st, t } = S, e = ease(t);
    c.clearRect(0, 0, w, h);
    const narrow = w < 640;
    const top = [38, 30, w - 50, narrow ? h * 0.34 - 40 : h * 0.48 - 40];
    const lower = narrow ? h * 0.34 + 34 : h * 0.48 + 42;    // clear of the tick labels above
    const each = narrow ? (h - lower - 24) / 2 : h - lower - 28;
    const rr = [38, lower, narrow ? w - 50 : w * 0.5 - 52, narrow ? each - 26 : each];
    const sr = narrow ? [38, lower + each + 24, w - 50, each - 26] : [w * 0.5 + 24, lower, w * 0.5 - 36, each];

    // ---- the terms, side by side ----
    const v = axes(c, top, [0.2, M + 0.8, 0, 1.05], "n", [narrow ? 4 : 2, 0.25]);
    mtext(c, `\\text{terms: } a_n = ${p.A} \\text{ (filled)}, \\quad b_n = ${p.B} \\text{ (outlined)}`, v.l, v.t - 13, C["ink-soft"], "left", 14);
    const bw = v.w / (M + 0.6) * 0.38, grown = st === 0 ? M * t : M;
    for (let n = 1; n <= M; n++) {
      const q = clamp(grown - n + 1); if (q <= 0) break;
      const x = v.X(n), a = p.a(n) * q, b = p.b(n) * q;
      c.fillStyle = C.rise; c.globalAlpha = 0.75; c.fillRect(x - bw, v.Y(a), bw, v.Y(0) - v.Y(a)); c.globalAlpha = 1;
      c.strokeStyle = C.accent; c.lineWidth = 1.3; c.strokeRect(x, v.Y(b), bw, v.Y(0) - v.Y(b));
      if (st === 1 && p.a(n) !== p.b(n)) {                 // the gap the direct test looks at
        const hi = Math.max(p.a(n), p.b(n)), lo = Math.min(p.a(n), p.b(n));
        c.fillStyle = p.a(n) > p.b(n) ? C.rise : C.accent; c.globalAlpha = 0.28 * e;
        c.fillRect(x - bw, v.Y(hi), 2 * bw, v.Y(lo) - v.Y(hi)); c.globalAlpha = 1;
      }
    }

    // ---- the ratio a_n / b_n ----
    const ratio = n => p.a(n) / p.b(n);
    const rtop = p.c === Infinity ? 4 : p.c === 0 ? 1.2 : 2;
    const u = axes(c, rr, [0, M + 1, 0, rtop], "n", [5, rtop > 2 ? 1 : 0.5]);
    mtext(c, "\\text{ratio } a_n / b_n", u.l, u.t - 11, st >= 2 ? C.ink : C["ink-faint"], "left", 14);
    if (st >= 2) {
      const count = st === 2 ? Math.floor(1 + (M - 1) * clamp(t / 0.6)) : M;
      const fade = st === 2 ? clamp((t - 0.6) / 0.4) : 1;
      c.save(); c.beginPath(); c.rect(u.l, u.t - 4, u.w, u.h + 8); c.clip();
      if (p.c === 1) {                                     // from N on the ratio stays between c/2 and 3c/2
        let N = 1; for (let n = 1; n <= M; n++) if (ratio(n) < 0.5 || ratio(n) > 1.5) N = n + 1;
        c.fillStyle = C.fall; c.globalAlpha = 0.13 * fade; c.fillRect(u.X(N), u.Y(1.5), u.l + u.w - u.X(N), u.Y(0.5) - u.Y(1.5)); c.globalAlpha = 1;
        c.strokeStyle = C.ink; c.lineWidth = 1.4; c.setLineDash([6, 5]); line(c, u.l, u.Y(1), u.l + u.w, u.Y(1)); c.setLineDash([]);
        if (fade > 0.5) {
          mtext(c, "c = 1", u.l + u.w - 6, u.Y(1) - 8, C.ink, "right", 13);
          mtext(c, "3c/2", u.l + u.w - 6, u.Y(1.5) - 7, C["ink-soft"], "right", 12);
          mtext(c, "c/2", u.l + u.w - 6, u.Y(0.5) + 17, C["ink-soft"], "right", 12);
        }
      }
      for (let n = 1; n <= count; n++) dot(c, u.X(n), u.Y(Math.min(ratio(n), rtop * 1.2)), 3.2, p.c === 1 ? C.rise : C.flat);
      c.restore();
      if (fade > 0.5 && p.c !== 1) mtext(c, p.c === 0 ? "\\to 0" : "\\to \\infty", u.X(M * 0.6), p.c === 0 ? u.Y(0.2) : u.t + 16, C.ink, "center", 15);
    }

    // ---- partial sums of both ----
    const A = [], B = []; let sa = 0, sb = 0;
    for (let n = 1; n <= K; n++) { sa += p.a(n); sb += p.b(n); A.push([n, sa]); B.push([n, sb]); }
    const stop = Math.ceil(Math.max(sa, sb) * 1.15), y = stop > 6 ? 2 : stop > 2 ? 1 : 0.5;
    const s = axes(c, sr, [0, K + 1, 0, stop], "N", [10, y]);
    mtext(c, "\\text{partial sums}", s.l, s.t - 11, st >= 3 ? C.ink : C["ink-faint"], "left", 14);
    if (st === 3) {
      const count = Math.max(2, Math.floor(K * e));
      c.save(); c.beginPath(); c.rect(s.l, s.t - 4, s.w, s.h + 8); c.clip();
      c.lineWidth = 2.4; c.strokeStyle = C.rise; path(c, s, A.slice(0, count));
      c.strokeStyle = C.accent; path(c, s, B.slice(0, count)); c.restore();
      if (t > 0.6) {
        const i = Math.round(K * 0.55), above = A[i][1] > B[i][1];
        mtext(c, "\\sum a_n", s.X(i), s.Y(A[i][1]) + (above ? -9 : 20), C.rise, "center", 14);
        mtext(c, "\\sum b_n", s.X(i), s.Y(B[i][1]) + (above ? 20 : -9), C.accent, "center", 14);
      }
    }

    const fate = p.conv ? "converges" : "diverges";
    rich($("compare-note"), [
      `Two series with positive terms. The behaviour of \\(\\sum b_n\\) is known (a \\(p\\)-series); what about \\(\\sum a_n\\)?`,
      p.says ? `The direct test applies: the inequality points the right way, so \\(\\sum a_n\\) ${fate}.`
             : `The inequality points the wrong way: being smaller than a divergent series says nothing. The direct test is stuck.`,
      p.c === 1 ? `\\(a_n / b_n \\to 1\\). So from some point on \\(\\tfrac12 b_n \\le a_n \\le \\tfrac32 b_n\\), and the direct test works in both directions: both series share one fate.`
        : p.c === 0 ? `\\(a_n / b_n \\to 0\\): the test needs \\(0 \\lt c \\lt \\infty\\). The terms of \\(\\sum a_n\\) are eventually far smaller, and that says nothing when \\(\\sum b_n\\) diverges.`
        : `\\(a_n / b_n \\to \\infty\\): the limit comparison test needs \\(0 \\lt c \\lt \\infty\\), so it does not apply here. The direct test already settled it.`,
      p === pre.sq ? "Both partial sums level off: both series converge."
        : p === pre.zero ? "Only \\(\\sum a_n\\) levels off. With \\(c = 0\\) the two series can behave differently: here one converges and the other diverges."
        : p === pre.har ? "Both partial sums keep climbing, at the same eventual rate: both series diverge."
        : "Both keep climbing, \\(\\sum a_n\\) faster: both series diverge."
    ][st]);
    S.labels(["\\(a_n\\) and \\(b_n\\)", "which is bigger?", "\\(\\lim a_n / b_n = c\\)", "what the sums do"]);
    S.formula([
      `a_n = ${p.A}, \\qquad b_n = ${p.B}`,
      `${p.direct}: \\quad ${hot(p.says ? `\\sum a_n \\text{ ${fate}}` : "\\text{no conclusion}")}`,
      `\\lim_{n\\to\\infty}\\frac{a_n}{b_n} = ${hot(p.c === Infinity ? "\\infty" : String(p.c))} \\quad ${p.c === 1 ? "\\text{: same fate}" : "\\text{: test does not apply}"}`,
      `\\sum ${p.A} \\quad ${hot(`\\text{${fate}}`)}`
    ][st]);
  });
  $("compare-pre").addEventListener("click", e => {
    const b = e.target.closest("button[data-s]"); if (!b) return;
    cur = pre[b.dataset.s];
    $("compare-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
    S.settle();
  });
  $("compare-pre").querySelector("button").setAttribute("aria-pressed", "true");
  S.st = 0; S.sync();
})();

// Absolute against conditional convergence: the signed partial sums beside the sums of the sizes
(() => {
  const { $, C, fit, axes, line, path, dot, view, rich, mtext } = window.Lesson;
  const R = String.raw;
  const canvas = $("demo-cond-canvas"), nIn = $("cond-n"), pills = $("cond-pre"), MAX = 60;
  const pre = {
    harm: { b: n => 1 / n, tex: R`\tfrac1n`, note: R`The signed sums settle at \(\ln 2 \approx 0.693\), but the sizes add up like the harmonic series, without bound: conditionally convergent.` },
    square: { b: n => 1 / (n * n), tex: R`\tfrac{1}{n^2}`, note: R`Even with every sign positive the total stays below \(\tfrac{\pi^2}{6} \approx 1.645\): absolutely convergent.` },
    ex4: { b: n => n / (n * n + 4), tex: R`\tfrac{n}{n^2 + 4}`, note: R`Example 4: the signed sums settle, while the sizes behave like \(\sum\tfrac1n\) and keep growing: conditionally convergent.` },
  };
  let cur = "harm";
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), N = +nIn.value, p = pre[cur];
    c.clearRect(0, 0, w, h);
    const v = axes(c, [34, 16, w - 48, h - 46], [0, MAX, 0, 5], "n", [10, 1]);
    const signed = [], size = [];
    let s = 0, a = 0;
    for (let n = 1; n <= N; n++) { s += (n % 2 ? 1 : -1) * p.b(n); a += p.b(n); signed.push([n, s]); size.push([n, a]); }
    const draw = (pts, col) => { c.strokeStyle = col; c.lineWidth = 2; path(c, v, pts); pts.forEach(([x, y]) => { c.fillStyle = col; c.beginPath(); c.arc(v.X(x), v.Y(y), 2.4, 0, 7); c.fill(); }); dot(c, v.X(N), v.Y(pts[N - 1][1]), 5, col); };
    draw(size, C.accent); draw(signed, C.rise);
    mtext(c, R`\textstyle\sum |a_n| = ${a.toFixed(3)}`, v.X(Math.max(N, 14)) - 4, v.Y(a) - 12, C.accent, "right", 14);
    mtext(c, R`\textstyle\sum a_n = ${s.toFixed(3)}`, v.X(Math.max(N, 14)) - 4, s < 0.6 ? v.Y(Math.max(s, 0.3)) - 14 : v.Y(s) + 24, C.rise, "right", 14);
    $("cond-n-out").textContent = N;
    rich($("cond-note"), R`\(a_n = (-1)^{n-1}${p.tex}\). ` + p.note);
  });
  nIn.addEventListener("input", () => redraw());
  pills.addEventListener("click", e => {
    const b = e.target.closest("button[data-s]"); if (!b) return;
    cur = b.dataset.s; pills.querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b)); redraw();
  });
})();
