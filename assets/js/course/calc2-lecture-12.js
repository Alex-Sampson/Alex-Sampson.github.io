// Calculus II, Lecture 12: a polar point built in stages; from the graph of r(theta) to the polar curve
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich, steps, hot, ease, clamp, mtext } = window.Lesson;
  const PI = Math.PI;
  const fracPi = q => { // q in units of pi -> a tidy TeX string
    const dens = [1, 2, 3, 4, 6, 12];
    for (const d of dens) { const n = Math.round(q * d); if (Math.abs(n / d - q) < 0.006) { if (n === 0) return "0"; const g = (a, b) => (b ? g(b, a % b) : a), k = g(Math.abs(n), d), N = n / k, D = d / k; const num = N === 1 ? "\\pi" : N === -1 ? "-\\pi" : `${N}\\pi`; return D === 1 ? num : `\\tfrac{${num}}{${D}}`; } }
    return (q * PI).toFixed(2);
  };
  // shared polar grid
  const grid = (c, ox, oy, R, rings) => {
    c.strokeStyle = C.grid; c.lineWidth = 1;
    for (let i = 1; i <= rings; i++) { c.beginPath(); c.arc(ox, oy, R * i / rings, 0, 2 * PI); c.stroke(); }
    for (let k = 0; k < 12; k++) { const a = k * PI / 6; line(c, ox, oy, ox + R * Math.cos(a), oy - R * Math.sin(a)); }
    c.strokeStyle = C["ink-faint"]; line(c, ox - R, oy, ox + R, oy); line(c, ox, oy - R, ox, oy + R);
  };
  const serif = px => `italic ${px}px 'Source Serif 4', serif`;
  const f2 = q => (Math.abs(q) < 0.005 ? 0 : q).toFixed(2);   // no "-0.00"

  // ======== Figure 1: a point: turn through theta, then go out r ========
  (() => {
    const canvas = $("demo-pt-canvas"), rIn = $("pt-r"), tIn = $("pt-th");
    const S = steps($("demo-pt"), { names: ["Turn θ", "Go out r", "Other names"], dur: [1.6, 1.4, 2.6], formula: true, redraw: () => redraw() });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), r = +rIn.value, q = +tIn.value, { st, t } = S;
      c.clearRect(0, 0, w, h);
      const R = Math.min(w, h) / 2 - 18, ox = w / 2, oy = h / 2, s = R / 8;
      grid(c, ox, oy, R, 8);
      c.fillStyle = C["ink-faint"]; c.font = "11px 'IBM Plex Sans', sans-serif"; c.textAlign = "center";
      [2, 4, 6, 8].forEach(k => c.fillText(k, ox + k * s, oy + 13));
      const th = q * PI * (st === 0 ? ease(t) : 1);
      // 1 · the ray at theta (solid), its opposite (dashed), and the angle
      c.strokeStyle = C.accent; c.lineWidth = 2;
      line(c, ox, oy, ox + R * Math.cos(th), oy - R * Math.sin(th));
      c.setLineDash([4, 5]); c.lineWidth = 1.2; line(c, ox, oy, ox - R * Math.cos(th), oy + R * Math.sin(th)); c.setLineDash([]);
      c.lineWidth = 1.5; c.beginPath(); c.arc(ox, oy, 22, 0, -th, true); c.stroke();
      c.font = serif(15); c.fillStyle = C.accent; c.textAlign = "left";
      mtext(c, "\\theta", ox + 28 * Math.cos(th / 2) + 2, oy - 28 * Math.sin(th / 2) + 5, C.accent, "left", 15);
      // 2 · go out a signed distance r along the ray
      if (st >= 1) {
        const rr = r * (st === 1 ? ease(t) : 1), px = ox + rr * s * Math.cos(th), py = oy - rr * s * Math.sin(th);
        c.strokeStyle = C.rise; c.lineWidth = 3; line(c, ox, oy, px, py);
        dot(c, px, py, 6, C.rise);
        // 3 · the same point under other names: the opposite ray with -r, and one more full turn
        if (st === 2 && Math.abs(r) > 1e-9) {
          const a = ease(clamp(t / 0.5)), b = ease(clamp((t - 0.5) / 0.5));
          c.globalAlpha = a; c.strokeStyle = C.fall; c.lineWidth = 1.6;
          c.beginPath(); c.arc(ox, oy, 34, 0, -(th + PI * a), true); c.stroke();
          c.globalAlpha = b; c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.4; c.setLineDash([2, 4]);
          c.beginPath(); for (let i = 0; i <= 120; i++) { const u = (th + 2 * PI) * i / 120, rad = 44 + 10 * i / 120; i ? c.lineTo(ox + rad * Math.cos(u), oy - rad * Math.sin(u)) : c.moveTo(ox + rad, oy); } c.stroke();
          c.setLineDash([]); c.globalAlpha = 1;
        }
      }
      $("pt-r-out").textContent = r.toFixed(1); $("pt-th-out").textContent = (q).toFixed(2) + "π";
      const x = r * Math.cos(q * PI), y = r * Math.sin(q * PI);
      const T = fracPi(q), T2 = fracPi(q + 1), T3 = fracPi(q + 2), Rr = r.toFixed(1), Rn = (-r).toFixed(1);
      rich($("pt-note"), [
        `First turn from the positive \\(x\\)-axis through the angle \\(\\theta = ${T}\\) (counterclockwise). The dashed ray points the opposite way.`,
        `Then go a distance \\(|r|\\) along the ray: forward if \\(r \\gt 0\\), backward along the dashed ray if \\(r \\lt 0\\). \\((r, \\theta) = (${Rr}, ${T})\\) is the Cartesian point \\((${f2(x)}, ${f2(y)})\\).${r < 0 ? " Here \\(r \\lt 0\\), so the point is on the dashed ray." : ""}`,
        Math.abs(r) < 1e-9 ? "With \\(r = 0\\) the point is the origin, whatever \\(\\theta\\) is: every \\((0, \\theta)\\) names it."
          : `The same point has other names. Turning half a turn more (red arc) flips the ray, so going backward instead: \\((${Rn}, ${T2})\\). Turning a full turn more (dotted) lands on the same ray: \\((${Rr}, ${T3})\\).`
      ][st]);
      S.labels(["the ray at angle \\(\\theta\\)", "distance \\(r\\) along it", "\\((-r, \\theta + \\pi)\\), \\((r, \\theta + 2\\pi)\\)"]);
      S.formula([
        `${hot(`\\underbrace{\\theta = ${T}}_{\\text{turn}}`)}`,
        `(r, \\theta) = (${hot(`\\underbrace{${Rr}}_{\\text{go out}}`)}, ${T}) \\quad\\longrightarrow\\quad (x, y) = (r\\cos\\theta, r\\sin\\theta) = (${f2(x)}, ${f2(y)})`,
        `(${Rr}, ${T}) = ${hot(`(${Rn}, ${T2})`)} = ${hot(`(${Rr}, ${T3})`)}`
      ][st]);
    });
    [rIn, tIn].forEach(el => el.addEventListener("input", () => { if (S.st < 1) S.st = 1; S.settle(); }));
    $("pt-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-p]"); if (!b) return;
      const [r, q] = b.dataset.p.split(",").map(Number);
      rIn.value = r; tIn.value = q;
      $("pt-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      S.settle();
    });
    S.st = 1; S.sync();
  })();

  // ======== Figure 2: polar curves ========
  (() => {
    const canvas = $("demo-polar-canvas"), sIn = $("polar-th");
    const pre = {
      circ: { f: t => -2 * Math.sin(t), M: 2.4, tex: "-2\\sin\\theta" },
      rose: { f: t => 4 * Math.sin(3 * t), M: 4.4, tex: "4\\sin3\\theta" },
      card: { f: t => 1 + Math.cos(t), M: 2.2, tex: "1 + \\cos\\theta" },
      lima: { f: t => 1 + 2 * Math.cos(t), M: 3.3, tex: "1 + 2\\cos\\theta" },
    };
    let cur = pre.circ;
    // stage 1 reads r off its graph; stage 2 traces the polar curve at the same time
    const S = steps($("demo-polar"), {
      names: ["Graph r(θ)", "Trace the curve"], dur: [6, 9], formula: true, redraw: () => redraw(),
      drive: { input: sIn, value: (st, t) => t.toFixed(3) }
    });
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = cur, s = +sIn.value, th = 2 * PI * s, r = p.f(th), { st } = S;
      c.clearRect(0, 0, w, h);
      const half = w / 2;
      // left: r against theta
      const v = axes(c, [40, 10, half - 50, h - 34], [0, 2 * PI, -p.M, p.M], "θ", [PI / 2, p.M > 3 ? 1 : 0.5]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      const N = 600, pts = Array.from({ length: N }, (_, i) => { const t = 2 * PI * i / (N - 1); return [t, p.f(t)]; });
      c.lineWidth = 1.4; c.strokeStyle = C["ink-faint"]; path(c, v, pts);
      c.lineWidth = 2.4;
      for (let i = 1; i < N && pts[i][0] <= th; i++) { c.strokeStyle = pts[i][1] >= 0 ? C.rise : C.fall; line(c, v.X(pts[i - 1][0]), v.Y(pts[i - 1][1]), v.X(pts[i][0]), v.Y(pts[i][1])); }
      c.strokeStyle = C.accent; c.lineWidth = 1.2; c.setLineDash([4, 4]); line(c, v.X(th), v.t, v.X(th), v.t + v.h); c.setLineDash([]);
      c.strokeStyle = r >= 0 ? C.rise : C.fall; c.lineWidth = 3; line(c, v.X(th), v.Y(0), v.X(th), v.Y(r));
      dot(c, v.X(th), v.Y(r), 5, r >= 0 ? C.rise : C.fall);
      c.restore();
      // right: the polar picture (in the first stage, only the ray and the current radius)
      const R = Math.min(half - 30, h - 30) / 2, ox = half + half / 2, oy = h / 2, k = R / p.M;
      grid(c, ox, oy, R, Math.round(p.M));
      if (st === 1) {
        c.lineWidth = 1.4; c.strokeStyle = C["ink-faint"];
        path(c, { X: x => ox + k * x, Y: y => oy - k * y }, pts.map(([t, rr]) => [rr * Math.cos(t), rr * Math.sin(t)]));
        c.lineWidth = 2.6;
        for (let i = 1; i < N && pts[i][0] <= th; i++) {
          const [t0, r0] = pts[i - 1], [t1, r1] = pts[i];
          c.strokeStyle = r1 >= 0 ? C.rise : C.fall;
          line(c, ox + k * r0 * Math.cos(t0), oy - k * r0 * Math.sin(t0), ox + k * r1 * Math.cos(t1), oy - k * r1 * Math.sin(t1));
        }
      }
      c.strokeStyle = C.accent; c.lineWidth = 1.6; line(c, ox, oy, ox + R * Math.cos(th), oy - R * Math.sin(th));
      if (r < 0) { c.setLineDash([4, 5]); c.lineWidth = 1.2; line(c, ox, oy, ox - R * Math.cos(th), oy + R * Math.sin(th)); c.setLineDash([]); }
      c.strokeStyle = r >= 0 ? C.rise : C.fall; c.lineWidth = 3;
      line(c, ox, oy, ox + k * r * Math.cos(th), oy - k * r * Math.sin(th));
      dot(c, ox + k * r * Math.cos(th), oy - k * r * Math.sin(th), 6, r >= 0 ? C.rise : C.fall);
      $("polar-th-out").textContent = (th / PI).toFixed(2) + "π";
      const neg = r < -1e-9 ? " It is negative, so it is laid off along the opposite ray (dashed)." : "";
      rich($("polar-note"), [
        `Read \\(r = ${p.tex}\\) off its ordinary graph (left): at \\(\\theta = ${(th / PI).toFixed(2)}\\pi\\) the height is \\(r = ${r.toFixed(2)}\\). On the right, that same length is laid along the ray at angle \\(\\theta\\).${neg}`,
        `Each height on the left becomes a distance along the turning ray on the right; together they trace the polar curve. At \\(\\theta = ${(th / PI).toFixed(2)}\\pi\\), \\(r = ${r.toFixed(2)}\\).${neg}`
      ][st]);
      S.labels(["the height \\(r\\) at each \\(\\theta\\)", "\\((r\\cos\\theta, r\\sin\\theta)\\)"]);
      S.formula([
        `${hot(`\\underbrace{r = ${p.tex}}_{\\text{height on the left}}`)} = ${r.toFixed(2)}`,
        `(x, y) = ${hot("\\underbrace{(r\\cos\\theta,\\ r\\sin\\theta)}_{\\text{along the ray}}")} = (${f2(r * Math.cos(th))}, ${f2(r * Math.sin(th))})`
      ][st]);
    });
    $("polar-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-c]"); if (!b) return;
      cur = pre[b.dataset.c];
      $("polar-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      S.settle();
    });
    $("polar-pre").querySelector("button").setAttribute("aria-pressed", "true");
    S.st = 1; S.t = 0.3; S.sync();
  })();
})();

// Why arctan(y/x) alone is not the polar angle
(() => {
  const { $, C, fit, line, dot, view, rich, mtext } = window.Lesson;
  const R = String.raw, PI = Math.PI;
  const canvas = $("demo-atan-canvas"), aIn = $("atan-a"), pills = $("atan-pre");
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), deg = +aIn.value, a = deg * PI / 180;
    c.clearRect(0, 0, w, h);
    const u = Math.min(w / 5.6, h / 5.4), ox = w / 2, oy = h / 2;
    const X = x => ox + x * u, Y = y => oy - y * u;
    const x = 2 * Math.cos(a), y = 2 * Math.sin(a), upright = Math.abs(x) < 1e-6;
    const at = upright ? (y > 0 ? PI / 2 : -PI / 2) : Math.atan(y / x), wrong = x < -1e-6;
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2; line(c, X(-2.5), Y(0), X(2.5), Y(0)); line(c, X(0), Y(-2.5), X(0), Y(2.5));
    c.strokeStyle = C.grid; c.beginPath(); c.arc(ox, oy, 2 * u, 0, 2 * PI); c.stroke();
    [["\\text{I}", 1.9, 1.9], ["\\text{II}", -1.9, 1.9], ["\\text{III}", -1.9, -1.9], ["\\text{IV}", 1.9, -1.9]]
      .forEach(([s, px, py]) => mtext(c, s, X(px), Y(py) + 5, C["ink-faint"], "center", 14));
    const arc = (to, rad, col) => {                       // an angle measured from the positive x-axis
      c.strokeStyle = col; c.lineWidth = 2.2; c.beginPath(); c.arc(ox, oy, rad * u, 0, -to, to > 0); c.stroke();
    };
    // the point and its true angle
    c.strokeStyle = C.rise; c.lineWidth = 2.6; line(c, ox, oy, X(x), Y(y));
    arc(a, 0.62, C.rise);
    c.setLineDash([5, 4]); c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.2; line(c, X(x), Y(y), X(x), Y(0)); c.setLineDash([]);
    // where arctan points
    if (!upright) {
      c.strokeStyle = C.accent; c.lineWidth = 2; c.setLineDash([7, 5]); line(c, ox, oy, X(2 * Math.cos(at)), Y(2 * Math.sin(at))); c.setLineDash([]);
      arc(at, 0.4, C.accent);
      if (wrong) dot(c, X(2 * Math.cos(at)), Y(2 * Math.sin(at)), 5, C.accent);
    }
    dot(c, X(x), Y(y), 6, C.rise);
    mtext(c, "(x, y)", X(x * 1.18), Y(y * 1.18) + 5, C.ink, "center", 15);
    if (wrong) mtext(c, "(-x, -y)", X(-x * 1.18), Y(-y * 1.18) + 5, C.accent, "center", 14);
    $("atan-a-out").textContent = `${deg}°`;
    const deg2 = r => (r * 180 / PI).toFixed(0);
    rich($("atan-note"), upright
      ? R`Here \(x = 0\), so \(\tfrac yx\) is undefined. Read the angle from the picture: \(\theta = ${y > 0 ? R`\tfrac\pi2` : R`-\tfrac\pi2`}\).`
      : R`\(x = ${x.toFixed(2)},\ y = ${y.toFixed(2)},\ \tfrac yx = ${(y / x).toFixed(2)}\). ` + (wrong
        ? R`\(\arctan\tfrac yx = ${deg2(at)}^\circ\) points at the opposite point, which has the same \(\tfrac yx\). Add \(180^\circ\): \(\theta = ${deg2(at + PI)}^\circ\).`
        : R`\(\arctan\tfrac yx = ${deg2(at)}^\circ\) points at \((x, y)\), so it is an angle for this point.`));
  });
  aIn.addEventListener("input", () => { pills.querySelectorAll("button").forEach(b => b.setAttribute("aria-pressed", "false")); redraw(); });
  pills.addEventListener("click", e => {
    const b = e.target.closest("button[data-a]"); if (!b) return;
    aIn.value = b.dataset.a; pills.querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b)); redraw();
  });
})();

// Roses r = 4 sin(nθ): n petals for odd n, 2n for even n
(() => {
  const { $, C, fit, line, dot, view, rich, steps, hot, ease, mtext } = window.Lesson;
  const R = String.raw, PI = Math.PI;
  const canvas = $("demo-rose-canvas"), qIn = $("rose-q"), nIn = $("rose-n");
  const S = steps($("demo-rose"), { names: ["First half", "Second half"], dur: [7, 7], formula: true, redraw: () => redraw(),
    drive: { input: qIn, value: (st, t) => PI * (st + t) } });
  const redraw = view(canvas, () => {
    const { c, w, h } = fit(canvas), q = +qIn.value, n = +nIn.value, odd = n % 2 === 1, st = q > PI + 1e-6 ? 1 : 0;
    c.clearRect(0, 0, w, h);
    const u = Math.min(w, h) / 9.4, ox = w / 2, oy = h / 2;
    const P = (a, r = 4 * Math.sin(n * a)) => [ox + r * Math.cos(a) * u, oy - r * Math.sin(a) * u];
    c.strokeStyle = C.grid; c.lineWidth = 1;
    [1, 2, 3, 4].forEach(r => { c.beginPath(); c.arc(ox, oy, r * u, 0, 2 * PI); c.stroke(); });
    line(c, ox - 4.3 * u, oy, ox + 4.3 * u, oy); line(c, ox, oy - 4.3 * u, ox, oy + 4.3 * u);
    const steps_ = Math.ceil(q * 60) + 1;
    for (let i = 0; i < steps_; i++) {                     // colour by the sign of r
      const a0 = q * i / steps_, a1 = q * (i + 1) / steps_, neg = Math.sin(n * (a0 + a1) / 2) < 0;
      c.strokeStyle = neg ? C.accent : C.rise; c.lineWidth = a0 >= PI && odd ? 1.6 : 3;
      line(c, ...P(a0), ...P(a1));
    }
    const r = 4 * Math.sin(n * q);
    c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.2; c.setLineDash([3, 4]); line(c, ox, oy, ...P(q, 4.3)); c.setLineDash([]);
    c.strokeStyle = r < 0 ? C.accent : C.rise; c.lineWidth = 2; line(c, ox, oy, ...P(q));
    dot(c, ...P(q), 6, r < 0 ? C.accent : C.rise);
    mtext(c, R`\theta`, P(q, 4.6)[0], P(q, 4.6)[1] + 5, C["ink-soft"], "center", 15);
    $("rose-n-out").textContent = n; $("rose-q-out").textContent = q.toFixed(2);
    rich($("rose-note"), R`\(r = ${(Math.abs(r) < 0.005 ? 0 : r).toFixed(2)}\)${r < -0.005 ? R`, negative: the point is on the opposite side from the dashed ray.` : "."} ` + (odd
      ? R`\(n = ${n}\) is odd: \(${n}\) petal${n > 1 ? "s" : ""}. ${st ? "The second half retraces the first." : R`They are complete at \(\theta = \pi\).`}`
      : R`\(n = ${n}\) is even: \(${2 * n}\) petals, \(${n}\) from each half of the interval.`));
    S.labels([odd ? R`all \(${n}\) petals` : R`\(${n}\) petals`, odd ? "traced again" : R`\(${n}\) more`]);
    S.formula(R`r = 4\sin ${n === 1 ? "" : n}\theta: \qquad ${hot(String(odd ? n : 2 * n))}\ \text{petal${n === 1 ? "" : "s"}}`);
  });
  nIn.addEventListener("input", () => redraw());
  S.st = 0; S.sync();
})();
