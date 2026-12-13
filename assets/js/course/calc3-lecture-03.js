// Lecture 3 (MATH 283): lines, planes, vector-valued functions, and arc length
(() => {
  const { $, C, fit, view } = window.Lesson;
  const S = window.Space;
  const fmt = v => (Math.abs(v - Math.round(v)) < 1e-9 ? String(Math.round(v)) : v.toFixed(2));
  const dot = (p, q) => p.reduce((s, x, i) => s + x * q[i], 0);
  const len = p => Math.hypot(...p);
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const scl = (k, p) => p.map(x => k * x);
  const add = (p, q) => p.map((x, i) => x + q[i]);
  const vec = p => `⟨${p.map(fmt).join(", ")}⟩`;
  const sign = v => (v < 0 ? "−" : "+");

  // ---- Figure 1: the segment from r0 to r1, with the point at parameter t ----
  {
    const ids = ["sg-x0", "sg-y0", "sg-z0", "sg-x1", "sg-y1", "sg-z1", "sg-t"];
    const canvas = $("demo-seg-canvas");
    const draw = () => {
      const v = ids.map(i => +$(i).value);
      ids.forEach(i => ($(i + "-out").textContent = fmt(+$(i).value)));
      const r0 = v.slice(0, 3), r1 = v.slice(3, 6), t = v[6];
      const d = r1.map((x, k) => x - r0[k]);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 9);
      S.axes(c, sc, C["ink-faint"]);
      const at = s => r0.map((p, k) => p + s * d[k]);
      S.polyline(c, sc, Array.from({ length: 81 }, (_, i) => at(-1 + 3 * i / 80)), C["ink-faint"], 1.2, [5, 4]);
      S.polyline(c, sc, Array.from({ length: 41 }, (_, i) => at(i / 40)), C.ink, 2.2);
      S.dot(c, sc, at(t), 6, C.accent);
      S.dot(c, sc, r0, 4.5, C.flat);
      S.dot(c, sc, r1, 4.5, C.flat);
      $("sg-note").textContent = `r(t) = ${vec(r0)} + t${vec(d)} · r(${fmt(t)}) = ${vec(at(t))}`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }

  // ---- Figure 2: a plane from its normal and a point, drawn as a patch ----
  {
    const ids = ["pl-a", "pl-b", "pl-c", "pl-x0", "pl-y0", "pl-z0"];
    const canvas = $("demo-plane-canvas");
    const draw = () => {
      const v = ids.map(i => +$(i).value);
      ids.forEach(i => ($(i + "-out").textContent = fmt(+$(i).value)));
      const n = v.slice(0, 3), p0 = v.slice(3);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 6);
      S.axes(c, sc, C["ink-faint"]);
      const nl = len(n);
      if (nl < 1e-9) { $("pl-note").textContent = "the normal vector must not be zero"; return; }
      const nh = scl(1 / nl, n);
      const helper = Math.abs(nh[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
      const u = scl(1 / len(cross(nh, helper)), cross(nh, helper));
      const u2 = cross(nh, u);
      const R = 3;
      const corner = (s, t) => add(p0, add(scl(s * R, u), scl(t * R, u2)));
      const quad = [corner(-1, -1), corner(1, -1), corner(1, 1), corner(-1, 1)];
      c.beginPath();
      quad.forEach((p, i) => { const [X, Y] = sc.P(...p); if (i) c.lineTo(X, Y); else c.moveTo(X, Y); });
      c.closePath();
      c.fillStyle = "rgba(127, 29, 45, 0.12)"; c.fill();
      c.strokeStyle = C.accent; c.lineWidth = 1.4; c.stroke();
      S.arrow(c, sc, p0, add(p0, scl(2, nh)), C.ink, "n");
      S.dot(c, sc, p0, 4.5, C.flat);
      $("pl-note").textContent = `n · (r − r₀) = 0 with n = ${vec(n)}, r₀ = ${vec(p0)} · ` +
        `${fmt(n[0])}x ${sign(n[1])} ${fmt(Math.abs(n[1]))}y ${sign(n[2])} ${fmt(Math.abs(n[2]))}z = ${fmt(dot(n, p0))}`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }

  // ---- Figure 3: a curve r(t) = <t², 3t, t³ − t> with the tangent line at t ----
  {
    const canvas = $("demo-curve-canvas"), input = $("cv-t");
    const r = t => [t * t, 3 * t, t ** 3 - t];
    const rp = t => [2 * t, 3, 3 * t * t - 1];
    const draw = () => {
      const t = +input.value;
      $("cv-t-out").textContent = t.toFixed(2);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 8);
      S.axes(c, sc, C["ink-faint"]);
      const pts = Array.from({ length: 241 }, (_, i) => r(-2 + 4.5 * i / 240));
      S.polyline(c, sc, pts, C.ink, 2);
      const p = r(t), d = rp(t), L = len(d);
      const u = scl(3 / L, d);
      S.polyline(c, sc, [add(p, scl(-1, u)), add(p, u)], C.accent, 2);
      S.dot(c, sc, p, 6, C.flat);
      $("cv-note").textContent = `r(${t.toFixed(2)}) = ${vec(p)} · r′(${t.toFixed(2)}) = ${vec(d)}`;
    };
    const invalidate = view(canvas, draw);
    input.addEventListener("input", invalidate);
    document.querySelectorAll("#demo-curve [data-t]").forEach(b => b.addEventListener("click", () => {
      input.value = b.dataset.t; invalidate();
    }));
  }

  // ---- Figure 4: arc length along r(t) = <e^{2t} cos 2t, 2, e^{2t} sin 2t> ----
  {
    const canvas = $("demo-arc-canvas"), input = $("ar-t");
    const r = t => [Math.exp(2 * t) * Math.cos(2 * t), 2, Math.exp(2 * t) * Math.sin(2 * t)];
    // Speed by Simpson's rule, to compare with the closed form √2 (e^{2t} − 1)
    const speed = t => 2 * Math.SQRT2 * Math.exp(2 * t);
    const numeric = t => {
      if (t <= 0) return 0;
      const n = 200, hh = t / n; let s = speed(0) + speed(t);
      for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * speed(i * hh);
      return s * hh / 3;
    };
    const draw = () => {
      const t = +input.value;
      $("ar-t-out").textContent = t.toFixed(2);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 8);
      S.axes(c, sc, C["ink-faint"]);
      S.polyline(c, sc, Array.from({ length: 201 }, (_, i) => r(i / 200)), C.ink, 2);
      S.dot(c, sc, r(0), 4.5, C.flat);
      S.dot(c, sc, r(t), 6, C.accent);
      const closed = Math.SQRT2 * (Math.exp(2 * t) - 1);
      $("ar-note").textContent = `s(t) = √2(e^{2t} − 1) = ${closed.toFixed(3)} · numerical ∫‖r′‖ = ${numeric(t).toFixed(3)}`;
    };
    const invalidate = view(canvas, draw);
    input.addEventListener("input", invalidate);
  }
})();
