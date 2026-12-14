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
