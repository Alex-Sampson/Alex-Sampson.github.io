// Lecture 1 (MATH 283): points, spheres, and vector addition in space
(() => {
  const { $, C, fit, view } = window.Lesson;
  const S = window.Space;
  const fmt = v => (Math.abs(v - Math.round(v)) < 1e-9 ? String(Math.round(v)) : v.toFixed(2));

  // ---- Figure 1: a point and its distances to the coordinate planes ----
  {
    const canvas = $("demo-point-canvas"), ids = ["pt-x", "pt-y", "pt-z"];
    const draw = () => {
      const [x, y, z] = ids.map(i => +$(i).value);
      ids.forEach(i => ($(i + "-out").textContent = fmt(+$(i).value)));
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 4.5);
      S.axes(c, sc, C["ink-faint"]);
      // drop lines to the three coordinate planes
      S.seg(c, sc, [x, y, z], [x, y, 0], C.flat, 1.2, [4, 4]);
      S.seg(c, sc, [x, y, z], [0, y, z], C.flat, 1.2, [4, 4]);
      S.seg(c, sc, [x, y, z], [x, 0, z], C.flat, 1.2, [4, 4]);
      S.dot(c, sc, [x, y, z], 6, C.accent);
      c.font = "12px 'IBM Plex Sans', sans-serif"; c.fillStyle = C.ink; c.textAlign = "left";
      const [X, Y] = sc.P(x, y, z);
      c.fillText(`(${fmt(x)}, ${fmt(y)}, ${fmt(z)})`, X + 9, Y - 8);
      $("pt-note").textContent = `distance to xy-plane |z| = ${fmt(Math.abs(z))} · yz-plane |x| = ${fmt(Math.abs(x))} · xz-plane |y| = ${fmt(Math.abs(y))}`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }

  // ---- Figure 2: a sphere, from three great circles ----
  {
    const canvas = $("demo-sphere-canvas"), ids = ["sp-a", "sp-b", "sp-c", "sp-r"];
    const draw = () => {
      const [a, b, c0, r] = ids.map(i => +$(i).value);
      ids.forEach(i => ($(i + "-out").textContent = fmt(+$(i).value)));
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 5);
      S.axes(c, sc, C["ink-faint"]);
      const ctr = [a, b, c0];
      const E1 = [1, 0, 0], E2 = [0, 1, 0], E3 = [0, 0, 1];
      S.polyline(c, sc, S.circle(ctr, r, E1, E2), C.ink, 1.6);
      S.polyline(c, sc, S.circle(ctr, r, E1, E3), C.ink, 1.6);
      S.polyline(c, sc, S.circle(ctr, r, E2, E3), C.ink, 1.6);
      S.dot(c, sc, ctr, 6, C.accent);
      const nearest = Math.min(Math.abs(a), Math.abs(b), Math.abs(c0));
      $("sp-note").textContent = `(x − ${fmt(a)})² + (y − ${fmt(b)})² + (z − ${fmt(c0)})² = ${fmt(r * r)} · nearest coordinate plane is ${fmt(nearest)} away`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }

  // ---- Figure 3: vectors a and b, b placed at the tip of a ----
  {
    const canvas = $("demo-sum-canvas"), ids = ["vs-a1", "vs-a2", "vs-a3", "vs-b1", "vs-b2", "vs-b3"];
    const draw = () => {
      const v = ids.map(i => +$(i).value);
      ids.forEach(i => ($(i + "-out").textContent = fmt(+$(i).value)));
      const a = v.slice(0, 3), b = v.slice(3), s = a.map((x, k) => x + b[k]);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const E = Math.max(4, ...a.map(Math.abs), ...b.map(Math.abs), ...s.map(Math.abs)) + 0.5;
      const sc = S.scene(w, h, E);
      S.axes(c, sc, C["ink-faint"]);
      const O = [0, 0, 0];
      // parallelogram spanned by a and b
      c.beginPath();
      [O, a, s, b].forEach((p, i) => { const [X, Y] = sc.P(...p); if (i) c.lineTo(X, Y); else c.moveTo(X, Y); });
      c.closePath(); c.fillStyle = "rgba(127, 29, 45, 0.08)"; c.fill();
      S.arrow(c, sc, O, a, C.accent, "a");
      S.arrow(c, sc, a, s, C.rise, "b");
      S.arrow(c, sc, O, s, C.ink, "a + b");
      const len = u => Math.hypot(...u);
      $("vs-note").textContent = `‖a‖ = ${len(a).toFixed(2)} · ‖b‖ = ${len(b).toFixed(2)} · a + b = ⟨${s.map(fmt).join(", ")}⟩, ‖a + b‖ = ${len(s).toFixed(2)}`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }
})();
