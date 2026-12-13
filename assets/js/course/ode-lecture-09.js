// Lecture 9: turning a vector x until A x lines up with it
(() => {
  const { $, C, reduced, fit, line, dot, register, view, rich } = window.Lesson;
  const canvas = $("demo-eigen-canvas"), thIn = $("eigen-th"), play = $("eigen-play");
  let M = [-1, 2, 2, -1], playing = false, ang = +thIn.value;
  const set = on => { playing = on; play.textContent = on ? "❚❚ Pause" : "▶ Turn"; };
  const mul = ([a, b, c, d], [x, y]) => [a * x + b * y, c * x + d * y];
  const eig = ([a, b, c, d]) => {               // real eigenpairs of a 2x2 matrix
    const tr = a + d, det = a * d - b * c, disc = tr * tr / 4 - det;
    if (disc < -1e-12) return { complex: [tr / 2, Math.sqrt(-disc)] };
    const out = [];
    for (const s of disc < 1e-12 ? [1] : [1, -1]) {
      const l = tr / 2 + s * Math.sqrt(Math.max(0, disc));
      let v = Math.abs(b) > 1e-9 ? [b, l - a] : Math.abs(c) > 1e-9 ? [l - d, c] : (s > 0 ? [1, 0] : [0, 1]);
      const n = Math.hypot(...v); out.push({ l, v: [v[0] / n, v[1] / n] });
    }
    return { real: out };
  };
  const flow = (p, T) => {                       // RK4 path of y' = M y through p, t in [-T, T]
    const run = dir => { const h = dir * T / 200, pts = []; let q = p.slice();
      for (let i = 0; i <= 200; i++) { pts.push(q); const f = z => mul(M, z), k1 = f(q), k2 = f([q[0] + h / 2 * k1[0], q[1] + h / 2 * k1[1]]),
        k3 = f([q[0] + h / 2 * k2[0], q[1] + h / 2 * k2[1]]), k4 = f([q[0] + h * k3[0], q[1] + h * k3[1]]);
        q = [q[0] + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]), q[1] + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])];
        if (Math.hypot(...q) > 20) break; }
      return pts; };
    return run(-1).reverse().concat(run(1).slice(1));
  };
  const arrow = (c, x0, y0, x1, y1, col, wid) => {
    const a = Math.atan2(y1 - y0, x1 - x0), L = Math.hypot(x1 - x0, y1 - y0), hd = Math.min(12, L * 0.4);
    c.strokeStyle = c.fillStyle = col; c.lineWidth = wid; line(c, x0, y0, x1 - Math.cos(a) * hd * 0.6, y1 - Math.sin(a) * hd * 0.6);
    c.beginPath(); c.moveTo(x1, y1); c.lineTo(x1 - hd * Math.cos(a - 0.4), y1 - hd * Math.sin(a - 0.4)); c.lineTo(x1 - hd * Math.cos(a + 0.4), y1 - hd * Math.sin(a + 0.4)); c.fill();
  };

  const redraw = view(canvas, () => {
    const th = ang * Math.PI / 180, x = [Math.cos(th), Math.sin(th)], Ax = mul(M, x);
    const { c, w, h } = fit(canvas);
    c.clearRect(0, 0, w, h);
    const R = 3.4, s = Math.min(w, h) / (2 * R), cx = w / 2, cy = h / 2, P = ([u, v]) => [cx + u * s, cy - v * s];
    c.strokeStyle = C.grid; c.lineWidth = 1;
    for (let k = -Math.floor(w / 2 / s); k <= w / 2 / s; k++) line(c, cx + k * s, 0, cx + k * s, h);
    for (let k = -3; k <= 3; k++) line(c, 0, cy + k * s, w, cy + k * s);
    c.strokeStyle = C["ink-faint"]; line(c, 0, cy, w, cy); line(c, cx, 0, cx, h);
    c.setLineDash([4, 6]); c.beginPath(); c.arc(cx, cy, s, 0, 7); c.stroke(); c.setLineDash([]);
    const E = eig(M);
    if (E.real) for (const { v } of E.real) { c.strokeStyle = C.flat; c.lineWidth = 1.5; c.setLineDash([8, 6]); line(c, ...P([-9 * v[0], -9 * v[1]]), ...P([9 * v[0], 9 * v[1]])); c.setLineDash([]); }
    // solution through x
    const pts = flow(x, 2.5);
    c.strokeStyle = C.rise; c.lineWidth = 2.2; c.beginPath(); pts.forEach((p, i) => { const [u, v] = P(p); i ? c.lineTo(u, v) : c.moveTo(u, v); }); c.stroke();
    arrow(c, cx, cy, ...P(Ax), C.accent, 3);
    arrow(c, cx, cy, ...P(x), C.ink, 3);
    dot(c, ...P(x), 5, C.ink);
    $("eigen-th-out").textContent = ang.toFixed(1) + "°";
    const cross = x[0] * Ax[1] - x[1] * Ax[0], lam = x[0] * Ax[0] + x[1] * Ax[1];
    const m = M.map(q => q.toString());
    const Atex = `A = \\begin{pmatrix} ${m[0]} & ${m[1]} \\\\ ${m[2]} & ${m[3]} \\end{pmatrix}`;
    let note;
    if (E.complex) note = `\\(${Atex}\\): eigenvalues \\(${E.complex[0]} \\pm ${E.complex[1]}i\\), so \\(A\\mathbf{x}\\) is never parallel to \\(\\mathbf{x}\\) and every solution turns`;
    else if (Math.abs(cross) < 0.03) note = `\\(${Atex}\\): \\(A\\mathbf{x} = ${lam.toFixed(2)}\\,\\mathbf{x}\\). An eigenvector! The solution stays on this line, ${lam > 0 ? "moving out" : "moving in"} like \\(e^{${{ "1": "", "-1": "-" }[lam.toFixed(0)] ?? lam.toFixed(0)}t}\\)`;
    else note = `\\(${Atex}\\): \\(A\\mathbf{x}\\) points off the line of \\(\\mathbf{x}\\), so the solution bends away`;
    rich($("eigen-note"), note);
  });
  thIn.addEventListener("input", () => { ang = +thIn.value; set(false); redraw(); });
  canvas.closest("figure").querySelectorAll("[data-m]").forEach(b => b.addEventListener("click", e => { M = e.target.closest("button").dataset.m.split(",").map(Number); redraw(); }));
  play.addEventListener("click", () => set(!playing && !reduced));
  register(canvas, dt => {
    if (!playing) return;
    const th = ang, E = eig(M);
    let speed = 18;                              // slow down near an eigen-direction so the reader sees it
    if (E.real) for (const { v } of E.real) { let d = Math.abs(((Math.atan2(v[1], v[0]) * 180 / Math.PI - th) % 180 + 270) % 180 - 90); speed = Math.min(speed, 2 + d * 1.2); }
    let nx = th + dt * speed; if (nx > 180) nx -= 180;
    ang = nx; thIn.value = nx; redraw();
  });
})();
