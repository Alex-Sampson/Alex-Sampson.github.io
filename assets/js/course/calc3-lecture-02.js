// Lecture 2 (MATH 283): dot product, cross product, and lines in space
(() => {
  const { $, C, fit, view } = window.Lesson;
  const S = window.Space;
  const fmt = v => (Math.abs(v - Math.round(v)) < 1e-9 ? String(Math.round(v)) : v.toFixed(2));
  const dot = (p, q) => p.reduce((s, x, i) => s + x * q[i], 0);
  const len = p => Math.hypot(...p);
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

  // ---- Figure 1: the angle between v = <2, 1, -1> and u = <1, x, 0> ----
  {
    const canvas = $("demo-dot-canvas"), input = $("dot-x");
    const v = [2, 1, -1];
    const draw = () => {
      const x = +input.value;
      $("dot-x-out").textContent = x.toFixed(3);
      const u = [1, x, 0];
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const E = 4;
      const sc = S.scene(w, h, E);
      S.axes(c, sc, C["ink-faint"]);
      S.arrow(c, sc, [0, 0, 0], v, C.ink, "v");
      S.arrow(c, sc, [0, 0, 0], u, C.accent, "u");
      const cos = dot(u, v) / (len(u) * len(v));
      const deg = Math.acos(Math.max(-1, Math.min(1, cos))) * 180 / Math.PI;
      $("dot-note").textContent = `u · v = ${fmt(dot(u, v))} · ‖u‖‖v‖ = ${(len(u) * len(v)).toFixed(3)} · θ = ${deg.toFixed(1)}°`;
    };
    const invalidate = view(canvas, draw);
    input.addEventListener("input", invalidate);
    document.querySelectorAll("#demo-dot [data-x]").forEach(b => b.addEventListener("click", () => {
      input.value = b.dataset.x; invalidate();
    }));
  }

  // ---- Figure 2: the cross product, drawn at unit length for its direction ----
  {
    const canvas = $("demo-cross-canvas"), ids = ["cr-a1", "cr-a2", "cr-a3", "cr-b1", "cr-b2", "cr-b3"];
    const draw = () => {
      const v = ids.map(i => +$(i).value);
      ids.forEach(i => ($(i + "-out").textContent = fmt(+$(i).value)));
      const a = v.slice(0, 3), b = v.slice(3), n = cross(a, b), size = len(n);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const E = Math.max(4, ...a.map(Math.abs), ...b.map(Math.abs)) + 1;
      const sc = S.scene(w, h, E);
      S.axes(c, sc, C["ink-faint"]);
      const O = [0, 0, 0], s = a.map((x, k) => x + b[k]);
      c.beginPath();
      [O, a, s, b].forEach((p, i) => { const [X, Y] = sc.P(...p); if (i) c.lineTo(X, Y); else c.moveTo(X, Y); });
      c.closePath(); c.fillStyle = "rgba(127, 29, 45, 0.08)"; c.fill();
      S.arrow(c, sc, O, a, C.accent, "a");
      S.arrow(c, sc, O, b, C.rise, "b");
      if (size > 1e-9) {
        const unit = n.map(x => (2.5 * x) / size);
        S.arrow(c, sc, O, unit, C.ink, "a × b");
      }
      const angle = len(a) && len(b) ? Math.acos(Math.max(-1, Math.min(1, dot(a, b) / (len(a) * len(b))))) * 180 / Math.PI : NaN;
      $("cr-note").textContent = `a × b = ⟨${n.map(fmt).join(", ")}⟩ · area of parallelogram ‖a × b‖ = ${size.toFixed(2)}` +
        (isNaN(angle) ? "" : ` · angle ${angle.toFixed(1)}°`);
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
    document.querySelectorAll("#demo-cross [data-cr]").forEach(b => b.addEventListener("click", () => {
      b.dataset.cr.split(",").forEach((x, i) => ($(ids[i]).value = x));
      invalidate();
    }));
  }

  // ---- Figure 3: a line through P0 with direction d, and the point at parameter t ----
  {
    const canvas = $("demo-line-canvas"), ids = ["ln-x", "ln-y", "ln-z", "ln-a", "ln-b", "ln-c", "ln-t"];
    const draw = () => {
      const v = ids.map(i => +$(i).value);
      ids.forEach(i => ($(i + "-out").textContent = fmt(+$(i).value)));
      const [x0, y0, z0, a, b, c0, t] = v;
      const P0 = [x0, y0, z0], d = [a, b, c0];
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 6);
      S.axes(c, sc, C["ink-faint"]);
      const pts = Array.from({ length: 81 }, (_, i) => { const s = -3 + 6 * i / 80; return P0.map((p, k) => p + s * d[k]); });
      if (len(d) > 0) {
        S.polyline(c, sc, pts, C.ink, 2);
        const pt = P0.map((p, k) => p + t * d[k]);
        S.dot(c, sc, pt, 6, C.accent);
        $("ln-note").textContent = `x = ${fmt(x0)} ${a < 0 ? "−" : "+"} ${fmt(Math.abs(a))}t · y = ${fmt(y0)} ${b < 0 ? "−" : "+"} ${fmt(Math.abs(b))}t · z = ${fmt(z0)} ${c0 < 0 ? "−" : "+"} ${fmt(Math.abs(c0))}t`;
      } else {
        $("ln-note").textContent = "the direction vector must not be zero";
      }
      S.dot(c, sc, P0, 4.5, C.flat);
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }
})();
