// Calculus II, Lecture 7: the epsilon–N game; terms and partial sums of a series
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich } = window.Lesson;
  const M = 40;

  // ======== Figure 1: epsilon and N ========
  (() => {
    const canvas = $("demo-seq-canvas"), eIn = $("seq-eps");
    const pre = {
      inv: { a: n => 1 / n, L: 0, box: [-1.2, 1.2] },
      rat: { a: n => (3 + 5 * n * n) / (n + n * n), L: 5, box: [3.6, 6.4] },
      alt: { a: n => (-1) ** n * 3 * (2 / 3) ** (n - 1), L: 0, box: [-3.3, 3.3] },
      osc: { a: n => (-1) ** n, L: 0, box: [-1.6, 1.6], none: true },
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
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = cur, eps = epsOf(+eIn.value), N = findN(p, eps);
      c.clearRect(0, 0, w, h);
      const span = p.box[1] - p.box[0];
      const v = axes(c, [46, 10, w - 60, h - 34], [0, M + 1, p.box[0], p.box[1]], "n", [5, span > 4 ? 1 : span > 2 ? 0.5 : 0.25]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.fillStyle = C.accent; c.globalAlpha = 0.12;
      c.fillRect(v.l, v.Y(p.L + eps), v.w, v.Y(p.L - eps) - v.Y(p.L + eps)); c.globalAlpha = 1;
      c.strokeStyle = C.accent; c.lineWidth = 1.2; c.setLineDash([5, 4]);
      [p.L + eps, p.L - eps].forEach(y => line(c, v.l, v.Y(y), v.l + v.w, v.Y(y)));
      c.setLineDash([]); c.lineWidth = 1.6; line(c, v.l, v.Y(p.L), v.l + v.w, v.Y(p.L));
      if (N !== null && N <= M) {
        c.strokeStyle = C.ink; c.lineWidth = 1.2; c.setLineDash([3, 4]); line(c, v.X(N + 0.5), v.t, v.X(N + 0.5), v.t + v.h); c.setLineDash([]);
      }
      for (let n = 1; n <= M; n++) dot(c, v.X(n), v.Y(p.a(n)), 4, N !== null && n > N ? C.rise : C["ink-faint"]);
      c.restore();
      $("seq-eps-out").textContent = eps < 0.1 ? eps.toFixed(3) : eps.toFixed(2);
      let msg;
      if (p.none) msg = N === null ? `No band of half-width \\(\\varepsilon = ${eps.toFixed(3)} \\le 1\\) around any \\(L\\) holds both \\(-1\\) and \\(1\\), so no \\(N\\) works: the sequence diverges.` : `With \\(\\varepsilon \\gt 1\\) the band around \\(0\\) holds every term, but the definition needs <em>every</em> \\(\\varepsilon \\gt 0\\). Make \\(\\varepsilon\\) smaller.`;
      else msg = `\\(N = ${N}\\): every term after \\(a_{${N}}\\) is within \\(\\varepsilon\\) of \\(L = ${p.L}\\)${N > M ? " (past the edge of the plot)" : ""}. Shrink \\(\\varepsilon\\) and \\(N\\) grows, but some \\(N\\) always works.`;
      rich($("seq-note"), msg);
    });
    eIn.addEventListener("input", redraw);
    $("seq-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-s]"); if (!b) return;
      cur = pre[b.dataset.s];
      $("seq-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    $("seq-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();

  // ======== Figure 2: partial sums ========
  (() => {
    const canvas = $("demo-ser-canvas"), rIn = $("ser-r"), rWrap = $("ser-r-wrap");
    const K = 30;
    let kind = "geo";
    const term = (n, r) => (kind === "geo" ? r ** (n - 1) : kind === "tele" ? 1 / (n * (n + 1)) : 1 / n);
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), r = Math.round(+rIn.value * 100) / 100;
      c.clearRect(0, 0, w, h);
      const S = []; let s = 0;
      for (let n = 1; n <= K; n++) { s += term(n, r); S.push(s); }
      const sum = kind === "geo" ? (Math.abs(r) < 1 ? 1 / (1 - r) : null) : kind === "tele" ? 1 : null;
      const vals = S.concat([0, 1, sum ?? 0]);
      let lo = Math.min(...vals), hi = Math.max(...vals);
      lo = Math.max(lo, -6); hi = Math.min(hi, 22);
      const pad = (hi - lo) * 0.08 || 1;
      const span = hi - lo;
      const v = axes(c, [46, 10, w - 60, h - 34], [0, K + 1, lo - pad, hi + pad], "n", [5, span > 12 ? 4 : span > 5 ? 1 : 0.5]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      const bw = Math.max(2, (v.X(1) - v.X(0)) * 0.5);
      for (let n = 1; n <= K; n++) {
        const a = term(n, r);
        c.fillStyle = C["ink-faint"]; c.globalAlpha = 0.55;
        c.fillRect(v.X(n) - bw / 2, Math.min(v.Y(0), v.Y(a)), bw, Math.abs(v.Y(a) - v.Y(0))); c.globalAlpha = 1;
      }
      if (sum !== null) { c.strokeStyle = C.accent; c.lineWidth = 1.6; c.setLineDash([6, 5]); line(c, v.l, v.Y(sum), v.l + v.w, v.Y(sum)); c.setLineDash([]); }
      c.strokeStyle = C.rise; c.lineWidth = 1.4; path(c, v, S.map((y, i) => [i + 1, y]));
      S.forEach((y, i) => dot(c, v.X(i + 1), v.Y(y), 3.5, C.rise));
      c.restore();
      $("ser-r-out").textContent = r.toFixed(2);
      rWrap.hidden = kind !== "geo";
      const last = S[K - 1];
      let msg;
      if (kind === "geo") msg = Math.abs(r) < 1
        ? `\\(r = ${r}\\): \\(S_{30} = ${last.toFixed(5)}\\), and the sum is \\(\\tfrac{1}{1 - r} = ${sum.toFixed(5)}\\).`
        : r === -1 ? `\\(r = -1\\): the partial sums alternate \\(1, 0, 1, 0, \\ldots\\) and never settle: divergent.`
        : `\\(|r| \\ge 1\\): the terms do not go to \\(0\\), so the series diverges.`;
      else if (kind === "tele") msg = `\\(S_{30} = 1 - \\tfrac{1}{31} = ${last.toFixed(5)}\\), approaching the sum \\(1\\).`;
      else msg = `The terms go to \\(0\\), but \\(S_{30} = ${last.toFixed(4)}\\) keeps growing, roughly like \\(\\ln n\\): \\(S_{10^6} \\approx 14.39\\). The series diverges.`;
      rich($("ser-note"), msg);
    });
    rIn.addEventListener("input", redraw);
    $("ser-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-s]"); if (!b) return;
      kind = b.dataset.s;
      $("ser-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    $("ser-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();
})();
