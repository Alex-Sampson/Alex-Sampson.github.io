// Lecture 3: characteristic roots and the solutions they produce
(() => {
  const { $, C, reduced, tex, rich, fit, axes, line, dot, path, register, mtext } = window.Lesson;
  const canvas = $("demo-roots-canvas");
  const ids = ["roots-b", "roots-c", "roots-y0", "roots-v0"], inputs = ids.map($);
  const END = 6;
  let grow = reduced ? 1 : 0, dirty = true, width = 0;

  // solution of y'' + b y' + c y = 0 with y(0)=y0, y'(0)=v0
  function solve(b, c, y0, v0) {
    const d = b * b - 4 * c, a = -b / 2;
    if (Math.abs(d) < 1e-9) return { roots: [[a, 0], [a, 0]], type: "repeated root", y: t => (y0 + (v0 - a * y0) * t) * Math.exp(a * t) };
    if (d > 0) {
      const r = a + Math.sqrt(d) / 2, q = a - Math.sqrt(d) / 2, k = (v0 - q * y0) / (r - q);
      return { roots: [[r, 0], [q, 0]], type: "two real roots", y: t => k * Math.exp(r * t) + (y0 - k) * Math.exp(q * t) };
    }
    const beta = Math.sqrt(-d) / 2, s = (v0 - a * y0) / beta, R = Math.hypot(y0, s);
    return { roots: [[a, beta], [a, -beta]], type: "complex roots", env: t => R * Math.exp(a * t), y: t => Math.exp(a * t) * (y0 * Math.cos(beta * t) + s * Math.sin(beta * t)) };
  }

  function draw() {
    const vals = inputs.map(i => +i.value);
    ids.forEach((id, i) => ($(id + "-out").textContent = vals[i].toFixed(2)));
    const sol = solve(...vals);
    const { c, w, h } = fit(canvas);
    c.clearRect(0, 0, w, h);
    const side = Math.min(h - 30, w * 0.34);
    // complex plane
    const R = 6, p = axes(c, [30, 16, side - 10, side - 10], [-R, R, -R, R], "Re λ", [2, 2]);
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2; line(c, p.X(0), p.t, p.X(0), p.t + p.h); line(c, p.l, p.Y(0), p.l + p.w, p.Y(0));
    mtext(c, "\\operatorname{Im}\\lambda", p.X(0) + 5, p.t + 11, C["ink-faint"], "left", 13);
    for (const [re, im] of sol.roots) dot(c, p.X(Math.max(-R, Math.min(R, re))), p.Y(Math.max(-R, Math.min(R, im))), 7, C.accent);
    // solution
    const left = side + 64;
    const sample = fn => Array.from({ length: 401 }, (_, i) => [END * i / 400, fn(END * i / 400)]);
    const v = axes(c, [left, 16, w - left - 14, h - 40], [0, END, -3, 3], "t");
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
    if (sol.env) { c.strokeStyle = C.flat; c.setLineDash([5, 5]); path(c, v, sample(sol.env)); path(c, v, sample(t => -sol.env(t))); c.setLineDash([]); }
    const pts = sample(sol.y).slice(0, Math.max(2, Math.ceil(401 * grow)));
    c.strokeStyle = C.ink; c.lineWidth = 2.5; path(c, v, pts);
    const [tx, ty] = pts[pts.length - 1];
    if (grow < 1) dot(c, v.X(tx), v.Y(ty), 5, C.accent);
    dot(c, v.X(0), v.Y(vals[2]), 5, C.ink);
    c.restore();
    const [r1, r2] = sol.roots, n = x => +x.toFixed(2);
    rich($("roots-note"), `${sol.type}: ` + (r1[1] ? tex(`\\lambda = ${n(r1[0])} \\pm ${n(r1[1])}i`) : r1[0] === r2[0] ? `${tex(`\\lambda = ${n(r1[0])}`)} (twice)` : tex(`\\lambda = ${n(r1[0])},\\ ${n(r2[0])}`)));
  }

  register(canvas, dt => {
    if (grow < 1) { grow = Math.min(1, grow + dt / 2.2); dirty = true; }
    if (!dirty && canvas.clientWidth === width) return;
    width = canvas.clientWidth; dirty = false; draw();
  });
  inputs.forEach(i => i.addEventListener("input", () => { grow = 1; dirty = true; }));
  $("roots-replay").addEventListener("click", () => { grow = reduced ? 1 : 0; dirty = true; });
  document.querySelectorAll("#demo-roots [data-preset]").forEach(b => b.addEventListener("click", () => {
    b.dataset.preset.split(",").forEach((value, i) => (inputs[i].value = value));
    grow = reduced ? 1 : 0; dirty = true;
  }));
})();
