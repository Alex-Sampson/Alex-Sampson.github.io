// Calculus II, Lecture 8: the integral test picture; alternating partial sums and the error bound
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));

  // ======== Figure 1: integral test ========
  (() => {
    const canvas = $("demo-int-canvas"), pIn = $("int-p");
    const X = 12;
    let side = "up";
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = +pIn.value, f = x => x ** -p;
      c.clearRect(0, 0, w, h);
      const v = axes(c, [46, 10, w - 60, h - 34], [0, X + 0.5, 0, 1.15], "x", [1, 0.25]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      for (let n = 1; n <= X; n++) {
        const x0 = side === "up" ? n : n - 1;
        if (x0 + 1 > X + 0.5) continue;
        const y = f(n);
        c.fillStyle = C.rise; c.globalAlpha = 0.25; c.fillRect(v.X(x0), v.Y(y), v.X(x0 + 1) - v.X(x0), v.Y(0) - v.Y(y)); c.globalAlpha = 1;
        c.strokeStyle = C.rise; c.lineWidth = 1; c.strokeRect(v.X(x0), v.Y(y), v.X(x0 + 1) - v.X(x0), v.Y(0) - v.Y(y));
      }
      c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, sample(x => [x, f(x)], 0.87, X + 0.5));
      c.strokeStyle = C["ink-faint"]; c.setLineDash([3, 4]); line(c, v.X(1), v.t, v.X(1), v.Y(0)); c.setLineDash([]);
      c.restore();
      $("int-p-out").textContent = p.toFixed(2);
      const I = Math.abs(p - 1) < 1e-9 ? Infinity : p > 1 ? 1 / (p - 1) : Infinity;
      let S = 0; for (let n = 1; n < 2000; n++) S += n ** -p;
      if (p > 1) S += 2000 ** (1 - p) / (p - 1) + 0.5 * 2000 ** -p; // Euler–Maclaurin tail
      const msg = side === "up"
        ? `Each box on \\([n, n + 1]\\) has height \\(f(n)\\) and lies above the graph, so \\(S_N \\ge \\int_1^{N+1}f\\). `
        : `Each box on \\([n - 1, n]\\) has height \\(f(n)\\) and lies under the graph, so \\(S_N - a_1 \\le \\int_1^{N}f\\) (the first box, on \\([0, 1]\\), is left over). `;
      rich($("int-note"), msg + (isFinite(I)
        ? `\\(p = ${p.toFixed(2)} \\gt 1\\): \\(\\int_1^\\infty x^{-p}\\,dx = ${I.toFixed(3)}\\), so \\(\\sum n^{-p}\\) converges, to a value between \\(${I.toFixed(3)}\\) and \\(${(I + 1).toFixed(3)}\\) (it is \\(\\approx ${S.toFixed(3)}\\)).`
        : `\\(p = ${p.toFixed(2)} \\le 1\\): the integral diverges, so the boxes above it add up to infinity too.`));
    });
    pIn.addEventListener("input", redraw);
    $("int-side").addEventListener("click", e => {
      const b = e.target.closest("button[data-s]"); if (!b) return;
      side = b.dataset.s;
      $("int-side").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
  })();

  // ======== Figure 2: alternating series ========
  (() => {
    const canvas = $("demo-alt-canvas"), nIn = $("alt-n");
    const fact = n => { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; };
    const pre = {
      harm: { b: n => 1 / n, S: Math.LN2, tex: "\\ln 2" },
      sq: { b: n => 1 / (n * n), S: Math.PI ** 2 / 12, tex: "\\tfrac{\\pi^2}{12}" },
      fact: { b: n => 1 / fact(n), S: 1 - 1 / Math.E, tex: "1 - \\tfrac1e" },
    };
    let cur = pre.harm;
    const K = 30;
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), n = +nIn.value, p = cur;
      c.clearRect(0, 0, w, h);
      const S = []; let s = 0;
      for (let k = 1; k <= K; k++) { s += (-1) ** (k - 1) * p.b(k); S.push(s); }
      const v = axes(c, [46, 10, w - 60, h - 34], [0, K + 1, Math.min(0, p.S - 0.6), 1.1], "n", [5, 0.25]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      c.strokeStyle = C.accent; c.lineWidth = 1.6; c.setLineDash([6, 5]); line(c, v.l, v.Y(p.S), v.l + v.w, v.Y(p.S)); c.setLineDash([]);
      c.strokeStyle = C.rise; c.lineWidth = 1.3; path(c, v, S.slice(0, n).map((y, i) => [i + 1, y]));
      S.forEach((y, i) => dot(c, v.X(i + 1), v.Y(y), 3.5, i < n ? C.rise : C["ink-faint"]));
      const bn = p.b(n + 1), Sn = S[n - 1];
      c.strokeStyle = C.fall; c.lineWidth = 2;
      line(c, v.X(n), v.Y(Sn - bn), v.X(n), v.Y(Sn + bn));
      [Sn - bn, Sn + bn].forEach(y => line(c, v.X(n) - 6, v.Y(y), v.X(n) + 6, v.Y(y)));
      c.restore();
      $("alt-n-out").textContent = n;
      const err = Math.abs(p.S - Sn);
      rich($("alt-note"), `\\(S_{${n}} = ${Sn.toFixed(6)}\\); the sum is \\(${p.tex} \\approx ${p.S.toFixed(6)}\\). True error \\(${err.toExponential(2).replace("e", "\\times10^{") + "}"}\\) \\(\\le b_{${n + 1}} = ${bn.toExponential(2).replace("e", "\\times10^{") + "}"}\\).`);
    });
    nIn.addEventListener("input", redraw);
    $("alt-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-a]"); if (!b) return;
      cur = pre[b.dataset.a];
      $("alt-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    $("alt-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();
})();
