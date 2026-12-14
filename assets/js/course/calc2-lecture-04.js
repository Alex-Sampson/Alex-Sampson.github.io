// Calculus II, Lecture 4: improper integrals as limits of areas; vertical versus horizontal strips
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const sample = (fn, a, b, n = 300) => Array.from({ length: n }, (_, i) => fn(a + (b - a) * i / (n - 1)));
  const simpson = (f, a, b, n = 400) => {
    if (b === a) return 0;
    const hh = (b - a) / n; let s = f(a) + f(b);
    for (let i = 1; i < n; i++) s += f(a + i * hh) * (i % 2 ? 4 : 2);
    return s * hh / 3;
  };
  const fill = (c, v, pts, color, alpha = 0.22) => {
    c.fillStyle = color; c.globalAlpha = alpha; c.beginPath();
    pts.forEach(([x, y], i) => (i ? c.lineTo(v.X(x), v.Y(y)) : c.moveTo(v.X(x), v.Y(y))));
    c.closePath(); c.fill(); c.globalAlpha = 1;
  };

  // ======== Figure 1: improper integrals ========
  // Left: the region, always in the same window, cut off at t. Right: its area against t, one gridline
  // per factor of 10 (the p-integrals), so "levels off" and "keeps climbing" can be told apart.
  (() => {
    const canvas = $("demo-imp-canvas"), sIn = $("imp-t"), pIn = $("imp-p");
    const fmt = q => (Math.abs(q) >= 1000 ? q.toFixed(0) : Math.abs(q) >= 1 ? q.toFixed(3) : q === 0 ? "0" : q.toPrecision(3));
    const near = (a, b) => Math.abs(a - b) < 1e-9;
    const fx = p => (near(p, 1) ? "\\tfrac1x" : near(p, 0.5) ? "\\tfrac{1}{\\sqrt x}" : `\\tfrac{1}{x^{${+p.toFixed(2)}}}`);

    // the power x^-p, out to infinity (type 1) or in to the asymptote at 0 (type 2)
    const power = (type, p) => {
      const one = near(p, 1), q = +(1 - p).toFixed(2), m = +(p - 1).toFixed(2);
      const conv = type === 1 ? p > 1 && !one : p < 1 && !one;
      const L = conv ? 1 / Math.abs(1 - p) : Infinity;
      const area = type === 1
        ? t => (one ? Math.log(t) : (t ** (1 - p) - 1) / (1 - p))
        : t => (one ? -Math.log(t) : (1 - t ** (1 - p)) / (1 - p));
      let form;
      if (one) form = type === 1 ? "\\ln t" : "-\\ln t";
      else if (type === 1) form = p > 1 ? (near(p, 2) ? "1 - \\tfrac1t" : `\\tfrac{1 - t^{-${m}}}{${m}}`) : `\\tfrac{t^{${q}} - 1}{${q}}`;
      else form = p < 1 ? (near(p, 0.5) ? "2 - 2\\sqrt t" : `\\tfrac{1 - t^{${q}}}{${q}}`) : (near(p, 2) ? "\\tfrac1t - 1" : `\\tfrac{t^{-${m}} - 1}{${m}}`);
      return {
        type, p, area, limit: L, f: x => x ** -p,
        t: s => 10 ** (type === 1 ? 3 * s : -4 * s), at: t => (type === 1 ? Math.log10(t) / 3 : -Math.log10(t) / 4),
        imp: type === 1 ? `\\int_1^\\infty ${fx(p)}\\,dx` : `\\int_0^1 ${fx(p)}\\,dx`,
        tex: type === 1 ? `\\int_1^t ${fx(p)}\\,dx = ${form}` : `\\int_t^1 ${fx(p)}\\,dx = ${form}`,
        lim: `\\lim_{t \\to ${type === 1 ? "\\infty" : "0^+"}} \\big(${form}\\big)`,
        val: conv ? (near(L, Math.round(L)) ? String(Math.round(L)) : fmt(L)) : "\\infty"
      };
    };
    const gauss = {
      type: 1, gauss: true, f: x => Math.exp(-x * x), g: x => Math.exp(-x), t: s => 4 * s, at: t => t / 4,
      area: t => simpson(x => Math.exp(-x * x), 0, t), limit: Math.sqrt(Math.PI) / 2,
      imp: "\\int_0^\\infty e^{-x^2}\\,dx", tex: "\\int_0^t e^{-x^2}\\,dx",
      val: "\\tfrac{\\sqrt\\pi}{2} \\approx 0.8862"
    };
    const pre = { inv: [1, 1], inv2: [1, 2], root: [2, 0.5], inv2b: [2, 2] };
    let cur = power(1, 1);

    const S = steps($("demo-imp"), {
      names: ["Cut it off", "Push t", "The limit"], dur: [2, 6, 1.6], formula: true, redraw: () => redraw(),
      drive: { input: sIn, value: (st, q) => (st === 0 ? 0.3 * ease(q) : st === 1 ? 0.3 + 0.7 * ease(q) : 1).toFixed(3) }
    });
    const press = () => {
      $("imp-pre").querySelectorAll("button").forEach(b => {
        const k = b.dataset.f, on = k === "gauss" ? !!cur.gauss : !cur.gauss && pre[k][0] === cur.type && near(pre[k][1], cur.p);
        b.setAttribute("aria-pressed", on);
      });
      $("imp-p-wrap").style.display = cur.gauss ? "none" : "";
    };
    const note = (x, y, text, color, align = "left", c) => {
      c.font = "13px 'IBM Plex Sans', sans-serif"; c.fillStyle = color; c.textAlign = align; c.fillText(text, x, y);
    };
    const tnote = (x, y, src, color, align, c) => mtext(c, src, x, y, color, align, 14);
    const nice = span => { const e = 10 ** Math.floor(Math.log10(span / 4)), m = span / 4 / e; return e * (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10); };

    const redraw = view(canvas, () => {
      const { st } = S, p = cur, s = +sIn.value, t = p.t(s), A = p.area(t), fin = isFinite(p.limit);
      const { c, w, h } = fit(canvas);
      c.clearRect(0, 0, w, h);
      const narrow = w < 560, pw = narrow ? w - 62 : (w - 40) / 2 - 62, ph = narrow ? h / 2 - 64 : h - 66;
      const leftBox = [40, 24, pw, ph], rightBox = narrow ? [40, h / 2 + 24, pw, ph] : [(w - 40) / 2 + 78, 24, pw, ph];

      // ---- left: the region, in a window that never rescales ----
      const X1 = p.type === 2 ? 1.15 : p.gauss ? 4.2 : 8, Y1 = p.type === 2 ? 6 : p.gauss ? 1.1 : 1.2;
      const v = axes(c, leftBox, [0, X1, 0, Y1], "x", [p.type === 2 ? 0.25 : 1, p.type === 2 ? 1 : 0.25]);
      tnote(v.l, v.t - 9, "\\text{the region, cut off at }t", C["ink-soft"], "left", c);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      const [lo, hi] = p.type === 1 ? [p.gauss ? 0 : 1, Math.min(t, X1)] : [t, 1];
      if (hi > lo) fill(c, v, [[lo, 0], ...sample(x => [x, Math.min(p.f(x), Y1 * 2)], lo, hi, 600), [hi, 0]], C.rise, 0.32);
      if (p.gauss) { c.strokeStyle = C["ink-soft"]; c.setLineDash([5, 4]); c.lineWidth = 1.6; path(c, v, sample(x => [x, p.g(x)], 0, X1)); c.setLineDash([]); }
      else if (!near(p.p, 1)) { c.strokeStyle = C["ink-faint"]; c.setLineDash([3, 5]); c.lineWidth = 1.3; path(c, v, sample(x => [x, 1 / x], p.type === 1 ? 0.5 : 0.1, X1)); c.setLineDash([]); }
      c.strokeStyle = C.ink; c.lineWidth = 2.4;
      path(c, v, sample(x => [x, p.f(x)], p.gauss ? 0 : p.type === 1 ? 0.45 : 0.004, X1, 900).filter(([, y]) => y < Y1 * 1.6));
      if (t <= X1) { c.strokeStyle = C.accent; c.lineWidth = 1.6; c.setLineDash([4, 4]); line(c, v.X(t), v.t, v.X(t), v.t + v.h); c.setLineDash([]); }
      c.restore();
      // names on the curves
      if (p.gauss) { tnote(v.X(1.55), v.Y(p.g(1.55)) - 8, "e^{-x}", C["ink-soft"], "left", c); tnote(v.X(0.62), v.Y(0.76), "e^{-x^2}", C.ink, "left", c); }
      else if (!near(p.p, 1)) tnote(v.X(p.type === 1 ? 4.6 : 0.82), v.Y(1 / (p.type === 1 ? 4.6 : 0.82)) + (p.type === 1 ? (p.p > 1 ? -8 : 18) : (p.p > 1 ? 18 : -8)), "\\tfrac1x", C["ink-faint"], "left", c);
      if (t <= X1) tnote(Math.min(v.l + v.w - 4, Math.max(v.l + 4, v.X(t))), v.t + v.h + 30, "t", C.accent, "center", c);
      else tnote(v.l + v.w - 4, v.t + v.h * 0.55, `\\text{still shading: }t = \\text{${fmt(t)}}\\ \\to`, C.accent, "right", c);
      if (p.type === 2 && p.f(t) > Y1) note(v.X(0.06) + 6, v.t + 16, "↑ goes on up", C.accent, "left", c);
      const areaText = `area ${fmt(A)}`;
      note(v.l + v.w - 8, v.t + 20, areaText, C.accent, "right", c);

      // ---- right: the area against t ----
      const end = p.area(p.t(1)), top = fin ? p.limit * 1.25 : Math.min(end * 1.15, 40), sy = nice(top);
      const u1 = p.gauss ? 4 : p.type === 1 ? 3 : 4;
      const u = axes(c, rightBox, [1e-9, u1, 0, top], "", [99, sy]);
      c.textAlign = "center"; c.fillStyle = C["ink-faint"]; c.font = "11px 'IBM Plex Sans', sans-serif";
      for (let k = 0; k <= u1; k++) {
        c.strokeStyle = C.grid; c.lineWidth = 1; line(c, u.X(k), u.t, u.X(k), u.t + u.h);
        c.fillText(p.gauss ? String(k) : p.type === 1 ? String(10 ** k) : String(+(10 ** -k).toFixed(4)), u.X(k), u.t + u.h + 15);
      }
      tnote(u.l, u.t - 9, "\\text{its area, as }t\\text{ moves}", C["ink-soft"], "left", c);
      tnote(u.l + u.w / 2, u.t + u.h + 32, p.gauss ? "t" : p.type === 1 ? "t\\quad\\text{(each gridline }\\times 10\\text{)}" : "t \\to 0\\quad\\text{(each gridline }\\div 10\\text{)}", C["ink-soft"], "center", c);
      c.save(); c.beginPath(); c.rect(u.l - 8, u.t, u.w + 16, u.h + 6); c.clip();
      if (fin && p.limit <= top) {
        c.strokeStyle = st === 2 ? C.accent : C.flat; c.setLineDash([5, 5]); c.lineWidth = st === 2 ? 2.2 : 1.5;
        line(c, u.l, u.Y(p.limit), u.l + u.w, u.Y(p.limit)); c.setLineDash([]);
        note(u.l + 6, u.Y(p.limit) - 7, `ceiling ${fmt(p.limit)}`, st === 2 ? C.accent : C["ink-faint"], "left", c);
      }
      const U = q => (p.gauss ? 4 * q : u1 * q);
      c.strokeStyle = C.accent; c.lineWidth = 2.4; path(c, u, sample(r => [U(r), Math.min(p.area(p.t(r)), top * 2)], 0, Math.max(s, 1e-4), 300));
      if (!p.gauss) {                                       // the area at each factor of 10 reached so far
        for (let k = 1; k <= u1; k++) {
          const tk = p.type === 1 ? 10 ** k : 10 ** -k;
          if (p.at(tk) > s + 1e-6) break;
          const y = p.area(tk);
          if (y > top) continue;
          dot(c, u.X(k), u.Y(y), 4, C.ink);
          note(u.X(k) - 7, u.Y(y) - 7, fmt(y), C.ink, "right", c);
        }
      }
      if (A <= top) dot(c, u.X(U(s)), u.Y(A), 5.5, C.accent);
      else note(u.X(U(s)) - 8, u.t + 18, "↑ off the chart", C.accent, "right", c);
      c.restore();

      $("imp-t-out").textContent = fmt(t);
      if (!p.gauss) { pIn.value = p.p; $("imp-p-out").textContent = p.p.toFixed(2); }

      // what each factor of 10 adds, compared with the one before
      const r = p.gauss ? 0 : 10 ** (p.type === 1 ? 1 - p.p : p.p - 1);
      const trend = p.gauss ? "" : near(p.p, 1)
        ? `Each factor of 10 adds the same amount, \\(\\ln 10 \\approx 2.303\\), so no ceiling can hold the area.`
        : r < 1 ? `Each factor of 10 adds only \\(${fmt(r)}\\) times what the one before added, so the total stays under a ceiling.`
        : `Each factor of 10 adds \\(${fmt(r)}\\) times what the one before added, so the area runs away.`;
      const why = p.gauss ? " There is no formula for this area, but on \\([1, \\infty)\\) the curve stays under \\(e^{-x}\\) (dashed), whose area there is finite. So the area has a ceiling (comparison)." : "";
      rich($("imp-note"), [
        `Can a region that never ends have a finite area? Start with a piece that does end: cut it off at \\(t\\). At \\(t = ${fmt(t)}\\) the area is \\(${fmt(A)}\\).`,
        `Now ${p.type === 1 ? "push \\(t\\) out" : "push \\(t\\) toward 0"} and watch the area on the second graph. ${trend}${why}`,
        fin ? `The area approaches a finite limit, so the integral converges: \\(${p.imp} = ${p.val}\\).${p.gauss ? why : p.type === 1 && p.p < 1.3 ? " It gets there very slowly." : ""}`
            : `The area grows without bound, so the integral diverges.${near(p.p, 1) ? " Slowly, but it never stops." : ""}`
      ][st]);
      S.labels(["a region that ends", p.type === 1 ? "\\(t \\to \\infty\\)" : "\\(t \\to 0^+\\)", fin ? "converges" : "diverges"]);
      S.formula([
        p.tex,
        `${p.tex}\\,\\Big|_{t = ${fmt(t)}} = ${hot(fmt(A))}`,
        p.gauss
          ? `${p.imp} = \\lim_{t \\to \\infty}${p.tex} ${hot(`= ${p.val}`)}`
          : `${p.imp} = ${hot(`\\underbrace{${p.lim}}_{\\text{the limit}}`)} ${hot(`= ${p.val}`)}`
      ][st]);
    });

    const choose = next => { cur = next; press(); S.settle(); };
    $("imp-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-f]"); if (!b) return;
      choose(b.dataset.f === "gauss" ? gauss : power(...pre[b.dataset.f]));
    });
    pIn.addEventListener("input", () => { if (!cur.gauss) { cur = power(cur.type, +pIn.value); press(); S.run = null; S.sync(); } });
    press();
    S.st = 0; S.sync();
  })();

  // ======== Figure 2: vertical versus horizontal strips, swept across the region ========
  (() => {
    const canvas = $("demo-slice-canvas"), sIn = $("slice-s");
    const P = y => 3 - y * y / 4;
    const lowY = x => -Math.sqrt(Math.max(0, 12 - 4 * x)), topY = x => (x <= 2 ? x : Math.sqrt(Math.max(0, 12 - 4 * x)));
    // area swept so far by each kind of strip, from the left or bottom edge up to the strip
    const sweptH = y => simpson(u => P(u) - u, -6, y);
    const sweptV = x => simpson(u => topY(u) - lowY(u), -6, Math.min(x, 2)) + (x > 2 ? simpson(u => 2 * Math.sqrt(12 - 4 * u), 2, x) : 0);
    let manual = false, seen = "";
    const S = steps($("demo-slice"), { names: ["Horizontal strips", "Vertical, x ≤ 2", "Vertical, x ≥ 2"], dur: [3.2, 3.2, 2], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { st, t } = S, key = `${st}:${t}`;
      if (key !== seen) { manual = false; seen = key; }
      if (!manual) sIn.value = (0.01 + 0.98 * ease(t)).toFixed(3);
      const { c, w, h } = fit(canvas), s = +sIn.value;
      c.clearRect(0, 0, w, h);
      const pw = w - 60, ph = h - 34, k = Math.min(pw / 11.5, ph / 10.5);
      const v = axes(c, [46, 10, pw, ph], [-7.5, -7.5 + pw / k, -7, -7 + ph / k], "x", [1, 1]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      fill(c, v, [...sample(y => [y, y], -6, 2, 2), ...sample(y => [P(y), y], 2, -6, 200)], C["ink-soft"], 0.12);
      let pos, A, note;
      if (st === 0) {
        // the part already swept, from y = -6 up to the strip
        const y = -6 + 8 * s, x0 = y, x1 = P(y);
        fill(c, v, [...sample(u => [u, u], -6, y, 2), ...sample(u => [P(u), u], y, -6, 120)], C.rise, 0.28);
        c.strokeStyle = C.accent; c.lineWidth = 3; line(c, v.X(x0), v.Y(y), v.X(x1), v.Y(y));
        dot(c, v.X(x0), v.Y(y), 4, C.rise); dot(c, v.X(x1), v.Y(y), 4, C.fall);
        pos = `y = ${y.toFixed(2)}`; A = sweptH(y);
        note = `Every horizontal strip runs from the line \\(x = y\\) on the left to the parabola \\(x = 3 - \\tfrac{y^2}{4}\\) on the right, all the way from \\(y = -6\\) to \\(y = 2\\): one formula, one integral. At \\(${pos}\\) its length is \\(${(x1 - x0).toFixed(3)}\\); area swept so far \\(${A.toFixed(3)}\\).`;
      } else {
        const x = st === 1 ? -6 + 8 * s : 2 + s, y0 = lowY(x), y1 = topY(x);
        const xs = sample(u => u, -6, x, 160);
        fill(c, v, [...xs.map(u => [u, lowY(u)]), ...xs.reverse().map(u => [u, topY(u)])], C.rise, 0.28);
        c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; c.setLineDash([3, 4]); line(c, v.X(2), v.t, v.X(2), v.t + v.h); c.setLineDash([]);
        c.strokeStyle = C.accent; c.lineWidth = 3; line(c, v.X(x), v.Y(y0), v.X(x), v.Y(y1));
        dot(c, v.X(x), v.Y(y0), 4, C.fall); dot(c, v.X(x), v.Y(y1), 4, x <= 2 ? C.rise : C.fall);
        pos = `x = ${x.toFixed(2)}`; A = sweptV(x);
        note = st === 1
          ? `A vertical strip at \\(${pos}\\) runs from the lower half of the parabola, \\(y = -\\sqrt{12 - 4x}\\), up to the line \\(y = x\\): length \\(${(y1 - y0).toFixed(3)}\\). Area swept so far \\(${A.toFixed(3)}\\).`
          : `Past \\(x = 2\\) the line is gone: the strip at \\(${pos}\\) runs between the two halves \\(y = \\pm\\sqrt{12 - 4x}\\), a different formula, so a second integral. Area swept so far \\(${A.toFixed(3)}\\)${x > 2.99 ? ": the same \\(\\tfrac{64}{3}\\) either way, but with more work" : ""}.`;
      }
      c.restore();
      c.lineWidth = 2.2; c.strokeStyle = C.fall; c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      path(c, v, sample(y => [P(y), y], -8, 4, 300));
      c.strokeStyle = C.rise; path(c, v, sample(x => [x, x], -8, 5, 2)); c.restore();
      $("slice-s-out").textContent = s.toFixed(2);
      rich($("slice-note"), note);
      S.labels(["one integral in \\(y\\)", "first integral in \\(x\\)", "second integral in \\(x\\)"]);
      S.formula([
        `A = \\int_{-6}^{2} \\Big(${hot("\\underbrace{3 - \\tfrac{y^2}{4}}_{\\text{right}}")} - ${hot("\\underbrace{y}_{\\text{left}}")}\\Big)\\,dy = \\tfrac{64}{3}`,
        `A = ${hot("\\underbrace{\\int_{-6}^{2} \\big(x + \\sqrt{12 - 4x}\\big)\\,dx}_{\\text{line to lower half}}")} + \\int_{2}^{3} 2\\sqrt{12 - 4x}\\,dx`,
        `A = \\underbrace{\\int_{-6}^{2} \\big(x + \\sqrt{12 - 4x}\\big)\\,dx}_{56/3} + ${hot("\\underbrace{\\int_{2}^{3} 2\\sqrt{12 - 4x}\\,dx}_{\\text{between the halves}}")} = \\tfrac{64}{3}`
      ][st]);
    });
    sIn.addEventListener("input", () => { manual = true; S.run = null; redraw(); });
    S.sync();
  })();
})();
