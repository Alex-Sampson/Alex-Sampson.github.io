// Lecture 9 (MATH 283): the lower hemisphere of radius 2 and its boundary circle
(() => {
  const { $, C, fit, view } = window.Lesson;
  const S = window.Space;

  const canvas = $("demo-hemi-canvas"), input = $("hm-th");
  const a = 2;
  const draw = () => {
    const th = +input.value;
    $("hm-th-out").textContent = th.toFixed(2);
    const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
    const sc = S.scene(w, h, 2.8);
    S.axes(c, sc, C["ink-faint"]);
    // Latitude circles on the lower hemisphere, and meridians
    for (let k = 1; k <= 4; k++) {
      const ph = Math.PI / 2 + k * (Math.PI / 2) / 5;
      S.polyline(c, sc, S.circle([0, 0, a * Math.cos(ph)], a * Math.sin(ph), [1, 0, 0], [0, 1, 0], 120), C["ink-faint"], 0.9);
    }
    for (let k = 0; k < 8; k++) {
      const t = 2 * Math.PI * k / 8;
      S.polyline(c, sc, Array.from({ length: 41 }, (_, i) => {
        const ph = Math.PI / 2 + Math.PI / 2 * i / 40;
        return [a * Math.sin(ph) * Math.cos(t), a * Math.sin(ph) * Math.sin(t), a * Math.cos(ph)];
      }), C["ink-faint"], 0.9);
    }
    // Boundary circle, traversed clockwise when viewed from above
    const bd = Array.from({ length: 161 }, (_, i) => { const t = 2 * Math.PI * i / 160; return [a * Math.cos(t), -a * Math.sin(t), 0]; });
    S.polyline(c, sc, bd, C.accent, 2.4);
    // The point r(θ) and the direction of travel there
    const p = [a * Math.cos(th), -a * Math.sin(th), 0];
    const d = [-Math.sin(th), -Math.cos(th), 0];
    S.arrow(c, sc, p, [p[0] + 0.9 * d[0], p[1] + 0.9 * d[1], 0], C.accent, "");
    S.dot(c, sc, p, 6, C.flat);
    // The downward normal at the top of the hemisphere (0, 0, -2)
    S.arrow(c, sc, [0, 0, 0], [0, 0, -2.6], C.ink, "n (down)", 1.6);
    $("hm-note").textContent = `r(θ) = ⟨${(a * Math.cos(th)).toFixed(2)}, ${(-a * Math.sin(th)).toFixed(2)}, 0⟩ · clockwise from above`;
  };
  const invalidate = view(canvas, draw);
  input.addEventListener("input", invalidate);
})();
