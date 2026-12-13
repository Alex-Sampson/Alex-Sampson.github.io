// Lecture 7 (MATH 283): cylindrical and spherical coordinates
(() => {
  const { $, C, fit, view } = window.Lesson;
  const S = window.Space;
  const fmt = v => v.toFixed(2);

  // ---- Figure 1: cylindrical coordinates (r, θ, z) ----
  {
    const ids = ["cy-r", "cy-th", "cy-z"];
    const canvas = $("demo-cyl-canvas");
    const draw = () => {
      const r = +$("cy-r").value, th = +$("cy-th").value, z = +$("cy-z").value;
      $("cy-r-out").textContent = fmt(r);
      $("cy-th-out").textContent = fmt(th);
      $("cy-z-out").textContent = fmt(z);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 3);
      S.axes(c, sc, C["ink-faint"]);
      // The circle of radius r at height z, and the horizontal radius from the axis to the point
      const circ = S.circle([0, 0, z], r, [1, 0, 0], [0, 1, 0], 120);
      S.polyline(c, sc, circ, C["ink-faint"], 1.4, [4, 3]);
      const p = [r * Math.cos(th), r * Math.sin(th), z];
      S.seg(c, sc, [0, 0, z], p, C.ink, 1.6, [5, 4]);
      S.seg(c, sc, [0, 0, 0], [p[0], p[1], 0], C.ink, 1.6);
      S.seg(c, sc, [p[0], p[1], 0], p, C.ink, 1.4, [3, 3]);
      // The angle θ, drawn as an arc in the xy-plane
      const arc = Array.from({ length: 40 }, (_, i) => { const t = th * i / 39; return [0.4 * Math.cos(t), 0.4 * Math.sin(t), 0]; });
      S.polyline(c, sc, arc, C.flat, 1.8);
      S.dot(c, sc, p, 6, C.accent);
      $("cy-note").textContent = `x = r cos θ = ${fmt(p[0])} · y = r sin θ = ${fmt(p[1])} · z = ${fmt(z)} · dV = r dz dr dθ`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }

  // ---- Figure 2: spherical coordinates (ρ, θ, φ) ----
  {
    const ids = ["sp-rho", "sp-th", "sp-ph"];
    const canvas = $("demo-sph-canvas");
    const draw = () => {
      const rho = +$("sp-rho").value, th = +$("sp-th").value, ph = +$("sp-ph").value;
      $("sp-rho-out").textContent = fmt(rho);
      $("sp-th-out").textContent = fmt(th);
      $("sp-ph-out").textContent = fmt(ph);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const sc = S.scene(w, h, 2.6);
      S.axes(c, sc, C["ink-faint"]);
      // The sphere of radius ρ, as its equator and a meridian
      const eq = S.circle([0, 0, 0], rho, [1, 0, 0], [0, 1, 0], 120);
      S.polyline(c, sc, eq, C["ink-faint"], 1.1, [4, 3]);
      // The cone φ = const, as a circle at height ρ cos φ
      const coneR = rho * Math.sin(ph), coneZ = rho * Math.cos(ph);
      S.polyline(c, sc, S.circle([0, 0, coneZ], coneR, [1, 0, 0], [0, 1, 0], 120), C.flat, 1.4);
      const p = [rho * Math.sin(ph) * Math.cos(th), rho * Math.sin(ph) * Math.sin(th), rho * Math.cos(ph)];
      S.seg(c, sc, [0, 0, 0], p, C.ink, 1.6);
      S.seg(c, sc, [0, 0, 0], [0, 0, rho], C["ink-faint"], 1, [3, 3]);
      S.seg(c, sc, [p[0], p[1], 0], p, C["ink-faint"], 1, [3, 3]);
      // The angle φ from the z-axis, and θ in the xy-plane
      const arcPhi = Array.from({ length: 30 }, (_, i) => { const t = ph * i / 29; return [0, 0.5 * Math.sin(t), 0.5 * Math.cos(t)]; });
      S.polyline(c, sc, arcPhi, C.flat, 1.4);
      const arcTh = Array.from({ length: 40 }, (_, i) => { const t = th * i / 39; return [0.5 * Math.cos(t), 0.5 * Math.sin(t), 0]; });
      S.polyline(c, sc, arcTh, C.rise, 1.6);
      S.dot(c, sc, p, 6, C.accent);
      $("sp-note").textContent = `x = ${fmt(p[0])} · y = ${fmt(p[1])} · z = ${fmt(p[2])} · dV = ρ² sin φ dρ dθ dφ`;
    };
    const invalidate = view(canvas, draw);
    ids.forEach(i => $(i).addEventListener("input", invalidate));
  }
})();
