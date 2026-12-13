// Lecture 4 (MATH 283): level sets and limits along paths, in the plane
(() => {
  const { $, C, fit, view } = window.Lesson;
  const fmt = v => (Math.abs(v - Math.round(v)) < 1e-9 ? String(Math.round(v)) : v.toFixed(2));
  const R = 4.5; // the plane shown is [-R, R] by [-R, R]

  // Map plane coordinates to canvas pixels, centred and with equal scales
  function plane(c, w, h) {
    const s = Math.min(w, h) / (2 * R);
    const P = (x, y) => [w / 2 + s * x, h / 2 - s * y];
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.1;
    c.beginPath(); c.moveTo(0, h / 2); c.lineTo(w, h / 2); c.moveTo(w / 2, 0); c.lineTo(w / 2, h); c.stroke();
    c.font = "italic 14px 'IBM Plex Sans', sans-serif"; c.fillStyle = C["ink-faint"];
    c.fillText("x", w - 14, h / 2 - 6); c.fillText("y", w / 2 + 6, 14);
    return P;
  }

  // Trace a curve given by points in the plane, as a polyline on the canvas
  function trace(c, P, pts, style, width, dash = []) {
    c.beginPath();
    let started = false;
    pts.forEach(p => {
      if (!p) { started = false; return; }
      const [X, Y] = P(...p);
      if (started) c.lineTo(X, Y); else { c.moveTo(X, Y); started = true; }
    });
    c.strokeStyle = style; c.lineWidth = width; c.setLineDash(dash); c.stroke(); c.setLineDash([]);
  }

  // ---- Figure 1: level sets x² − y² = k, drawn as y = ±√(x² − k) over the visible x range ----
  {
    const canvas = $("demo-level-canvas"), input = $("lv-k");
    const levelPts = k => {
      const pts = [];
      for (const sg of [1, -1]) {
        for (let i = 0; i <= 500; i++) {
          const x = -R + 2 * R * i / 500, q = x * x - k;
          if (q < 0 || Math.abs(Math.sqrt(q)) > R) { pts.push(null); continue; }
          pts.push([x, sg * Math.sqrt(q)]);
        }
        pts.push(null);
      }
      return pts;
    };
    const draw = () => {
      const k = +input.value;
      $("lv-k-out").textContent = k.toFixed(1);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const P = plane(c, w, h);
      for (let j = -3; j <= 3; j++) if (j !== Math.round(k)) trace(c, P, levelPts(j), C["ink-faint"], 1);
      trace(c, P, levelPts(k), C.accent, 2.6);
      const shape = k === 0 ? "two crossing lines y = ±x" : k > 0 ? "hyperbolas opening left and right" : "hyperbolas opening up and down";
      $("lv-note").textContent = `x² − y² = ${k.toFixed(1)}: ${shape}`;
    };
    const invalidate = view(canvas, draw);
    input.addEventListener("input", invalidate);
    document.querySelectorAll("#demo-level [data-k]").forEach(b => b.addEventListener("click", () => {
      input.value = b.dataset.k; invalidate();
    }));
  }

  // ---- Figure 2: the line y = mx and the value of xy/(x² + y²) along it ----
  {
    const canvas = $("demo-path-canvas"), input = $("pa-m");
    const draw = () => {
      const m = +input.value;
      $("pa-m-out").textContent = m.toFixed(2);
      const { c, w, h } = fit(canvas); c.clearRect(0, 0, w, h);
      const P = plane(c, w, h);
      const pts = [];
      for (let i = 0; i <= 200; i++) {
        const x = -R + 2 * R * i / 200, y = m * x;
        pts.push(Math.abs(y) > R ? null : [x, y]);
      }
      trace(c, P, pts, C.accent, 2.4);
      const [ox, oy] = P(0, 0);
      c.beginPath(); c.arc(ox, oy, 4.5, 0, 7); c.fillStyle = C.flat; c.fill();
      // Mark a point on the line, at x = 2, if it fits the plot
      if (Math.abs(2 * m) <= R) {
        const [X, Y] = P(2, 2 * m);
        c.beginPath(); c.arc(X, Y, 5, 0, 7); c.fillStyle = C.accent; c.fill();
      }
      const value = m / (1 + m * m);
      $("pa-note").textContent = `along y = ${fmt(m)}x: f = ${fmt(m)}/(1 + ${fmt(m * m)}) = ${value.toFixed(3)}`;
    };
    const invalidate = view(canvas, draw);
    input.addEventListener("input", invalidate);
  }
})();
