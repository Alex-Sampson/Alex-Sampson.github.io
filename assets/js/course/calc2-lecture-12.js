// Calculus II, Lecture 12: polar points; from the graph of r(theta) to the polar curve
(() => {
  const { $, C, reduced, fit, axes, line, dot, path, register, view, rich } = window.Lesson;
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

  // ======== Figure 1: a point ========
  (() => {
    const canvas = $("demo-pt-canvas"), rIn = $("pt-r"), tIn = $("pt-th");
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), r = +rIn.value, q = +tIn.value, th = q * PI;
      c.clearRect(0, 0, w, h);
      const R = Math.min(w, h) / 2 - 18, ox = w / 2, oy = h / 2, s = R / 8;
      grid(c, ox, oy, R, 8);
      c.fillStyle = C["ink-faint"]; c.font = "11px 'IBM Plex Sans', sans-serif"; c.textAlign = "center";
      [2, 4, 6, 8].forEach(k => c.fillText(k, ox + k * s, oy + 13));
      // the ray at theta (solid) and its opposite (dashed)
      c.strokeStyle = C.accent; c.lineWidth = 2;
      line(c, ox, oy, ox + R * Math.cos(th), oy - R * Math.sin(th));
      c.setLineDash([4, 5]); c.lineWidth = 1.2; line(c, ox, oy, ox - R * Math.cos(th), oy + R * Math.sin(th)); c.setLineDash([]);
      // angle arc
      c.strokeStyle = C.accent; c.lineWidth = 1.5; c.beginPath(); c.arc(ox, oy, 22, 0, -th, true); c.stroke();
      const px = ox + r * s * Math.cos(th), py = oy - r * s * Math.sin(th);
      c.strokeStyle = C.rise; c.lineWidth = 3; line(c, ox, oy, px, py);
      dot(c, px, py, 6, C.rise);
      $("pt-r-out").textContent = r.toFixed(1); $("pt-th-out").textContent = (th / PI).toFixed(2) + "π";
      const x = r * Math.cos(th), y = r * Math.sin(th);
      const T = fracPi(q), T2 = fracPi(((q + 1) % 2 + 2) % 2), T3 = fracPi(q + 2);
      rich($("pt-note"), `\\((r, \\theta) = (${r.toFixed(1)}, ${T})\\) is the Cartesian point \\((${x.toFixed(2)}, ${y.toFixed(2)})\\). ` +
        (Math.abs(r) < 1e-9 ? "With \\(r = 0\\) it is the origin, whatever \\(\\theta\\) is." : `Also \\((${(-r).toFixed(1)}, ${T2})\\) and \\((${r.toFixed(1)}, ${T3})\\).${r < 0 ? " Since \\(r \\lt 0\\), the point is on the dashed ray, opposite \\(\\theta\\)." : ""}`));
    });
    [rIn, tIn].forEach(el => el.addEventListener("input", redraw));
    $("pt-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-p]"); if (!b) return;
      const [r, q] = b.dataset.p.split(",").map(Number);
      rIn.value = r; tIn.value = q;
      $("pt-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
  })();

  // ======== Figure 2: polar curves ========
  (() => {
    const canvas = $("demo-polar-canvas"), sIn = $("polar-th"), play = $("polar-play");
    const pre = {
      circ: { f: t => -2 * Math.sin(t), M: 2.4, tex: "-2\\sin\\theta" },
      rose: { f: t => 4 * Math.sin(3 * t), M: 4.4, tex: "4\\sin3\\theta" },
      card: { f: t => 1 + Math.cos(t), M: 2.2, tex: "1 + \\cos\\theta" },
      lima: { f: t => 1 + 2 * Math.cos(t), M: 3.3, tex: "1 + 2\\cos\\theta" },
    };
    let cur = pre.circ, playing = false;
    const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Play"; };
    const redraw = view(canvas, () => {
      const { c, w, h } = fit(canvas), p = cur, s = +sIn.value, th = 2 * PI * s, r = p.f(th);
      c.clearRect(0, 0, w, h);
      const half = w / 2;
      // left: r against theta
      const v = axes(c, [40, 10, half - 50, h - 34], [0, 2 * PI, -p.M, p.M], "θ", [PI / 2, p.M > 3 ? 1 : 0.5]);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
      const N = 600, pts = Array.from({ length: N }, (_, i) => { const t = 2 * PI * i / (N - 1); return [t, p.f(t)]; });
      c.lineWidth = 1.4; c.strokeStyle = C["ink-faint"]; path(c, v, pts);
      // colour the traced part by sign
      c.lineWidth = 2.4;
      for (let i = 1; i < N && pts[i][0] <= th; i++) { c.strokeStyle = pts[i][1] >= 0 ? C.rise : C.fall; line(c, v.X(pts[i - 1][0]), v.Y(pts[i - 1][1]), v.X(pts[i][0]), v.Y(pts[i][1])); }
      c.strokeStyle = C.accent; c.lineWidth = 1.2; c.setLineDash([4, 4]); line(c, v.X(th), v.t, v.X(th), v.t + v.h); c.setLineDash([]);
      dot(c, v.X(th), v.Y(r), 5, r >= 0 ? C.rise : C.fall);
      c.restore();
      // right: the polar picture
      const R = Math.min(half - 30, h - 30) / 2, ox = half + half / 2, oy = h / 2, k = R / p.M;
      grid(c, ox, oy, R, Math.round(p.M));
      c.lineWidth = 1.4; c.strokeStyle = C["ink-faint"];
      path(c, { X: x => ox + k * x, Y: y => oy - k * y }, pts.map(([t, rr]) => [rr * Math.cos(t), rr * Math.sin(t)]));
      c.lineWidth = 2.6;
      for (let i = 1; i < N && pts[i][0] <= th; i++) {
        const [t0, r0] = pts[i - 1], [t1, r1] = pts[i];
        c.strokeStyle = r1 >= 0 ? C.rise : C.fall;
        line(c, ox + k * r0 * Math.cos(t0), oy - k * r0 * Math.sin(t0), ox + k * r1 * Math.cos(t1), oy - k * r1 * Math.sin(t1));
      }
      c.strokeStyle = C.accent; c.lineWidth = 1.6; line(c, ox, oy, ox + R * Math.cos(th), oy - R * Math.sin(th));
      if (r < 0) { c.setLineDash([4, 5]); c.lineWidth = 1.2; line(c, ox, oy, ox - R * Math.cos(th), oy + R * Math.sin(th)); c.setLineDash([]); }
      dot(c, ox + k * r * Math.cos(th), oy - k * r * Math.sin(th), 6, r >= 0 ? C.rise : C.fall);
      $("polar-th-out").textContent = (th / PI).toFixed(2) + "π";
      rich($("polar-note"), `\\(r = ${p.tex}\\): at \\(\\theta = ${(th / PI).toFixed(2)}\\pi\\), \\(r = ${r.toFixed(2)}\\)` +
        (r < -1e-9 ? ", negative, so the point is plotted on the opposite ray (dashed)." : "."));
    });
    sIn.addEventListener("input", () => { set(false); redraw(); });
    $("polar-pre").addEventListener("click", e => {
      const b = e.target.closest("button[data-c]"); if (!b) return;
      cur = pre[b.dataset.c];
      $("polar-pre").querySelectorAll("button").forEach(x => x.setAttribute("aria-pressed", x === b));
      redraw();
    });
    play.addEventListener("click", () => {
      if (reduced) { sIn.value = 1; redraw(); return; }
      if (!playing && +sIn.value >= 0.999) sIn.value = 0;
      set(!playing);
    });
    register(canvas, dt => {
      if (!playing) return;
      const s = Math.min(1, +sIn.value + dt / 10); sIn.value = s;
      if (s >= 1) set(false);
      redraw();
    });
    $("polar-pre").querySelector("button").setAttribute("aria-pressed", "true");
  })();
})();
