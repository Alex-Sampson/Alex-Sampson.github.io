// Lecture 8 (MATH 283): parametrized surfaces, using the torus of Example 1
(() => {
  const { $, C, fit, view } = window.Lesson;
  const S = window.Space;
  const fmt = v => v.toFixed(2);

  {
    const ids = ["to-th", "to-a", "to-b"];
    const canvas = $("demo-torus-canvas");
    const draw = () => {
      const th = +$("to-th").value, a = +$("to-a").value, b = +$("to-b").value;
      $("to-th-out").textContent = fmt(th);
      $("to-a-out").textContent = fmt(a);
      $("to-b-out").textContent = fmt(b);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const E = a + b + 0.6;
      const sc = S.scene(w, h, E);
      S.axes(c, sc, C["ink-faint"]);
      // Wireframe: circles at several values of θ, and meridians at several φ
      for (let k = 0; k < 12; k++) {
        const t = 2 * Math.PI * k / 12;
        S.polyline(c, sc, S.circle([0, 0, b * Math.sin(t)], a + b * Math.cos(t), [Math.cos(0), Math.sin(0), 0], [0, 1, 0], 120), C["ink-faint"], 0.8);
      }
      for (let k = 0; k < 8; k++) {
        const ph = 2 * Math.PI * k / 8;
        const meridian = Array.from({ length: 81 }, (_, i) => {
          const t = 2 * Math.PI * i / 80;
          const R = a + b * Math.cos(t);
          return [R * Math.cos(ph), R * Math.sin(ph), b * Math.sin(t)];
        });
        S.polyline(c, sc, meridian, C["ink-faint"], 0.8);
      }
      // The circle at parameter θ, in the plane through the z-axis at φ = 0, drawn in colour
      const R = a + b * Math.cos(th), z = b * Math.sin(th);
      S.polyline(c, sc, S.circle([0, 0, z], R, [1, 0, 0], [0, 1, 0], 160), C.accent, 2.4);
      S.dot(c, sc, [R, 0, z], 5, C.accent);
      $("to-note").textContent = `r(θ, φ) = ⟨(a + b cos θ) cos φ, (a + b cos θ) sin φ, b sin θ⟩ · at θ: radius ${fmt(R)}, height ${fmt(z)}`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }
})();
