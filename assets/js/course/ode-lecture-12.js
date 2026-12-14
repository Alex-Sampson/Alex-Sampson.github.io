// Lecture 12: phase portraits of nonlinear systems, with equilibria and (for competition) the separatrix
(() => {
  const { $, C, dot, path, rich } = window.Lesson;
  const S2 = Math.SQRT2;
  // kind: "s" stable, "u" unstable, "c" center (true center here, by a conserved quantity)
  const systems = {
    ex1: {
      field: (u, v) => [v - v * v, u - u * u], center: [0.5, 0.5], half: 1.1, labels: ["u", "v"],
      eq: [[0, 0, "u"], [1, 1, "u"], [1, 0, "c"], [0, 1, "c"]],
      seeds: [[1, 0.25], [1, 0.45], [0.25, 1], [0.45, 1], [0.5, 0.5], [-0.3, 0.2], [1.3, 0.8], [0.2, -0.3], [0.8, 1.3]],
      note: "saddles at \\((0,0)\\) and \\((1,1)\\); the points \\((1,0)\\) and \\((0,1)\\) are centers, ringed by closed orbits",
    },
    ex2: {
      field: (x, y) => [x * (3 - x - 2 * y), y * (2 - x - y)], center: [1.6, 1.2], half: 1.45, labels: ["x\\ \\text{(rabbits)}", "y\\ \\text{(sheep)}"],
      eq: [[0, 0, "u"], [0, 2, "s"], [3, 0, "s"], [1, 1, "u"]],
      seeds: [[0.3, 0.1], [0.1, 0.3], [2, 0.3], [0.5, 1.5], [2.8, 1.2], [3.2, 2.4], [0.2, 2.5], [1.5, 2.4], [1.3, 0.2]],
      sep: { at: [1, 1], dir: [S2, 1] },
      note: "below the separatrix rabbits win, \\((3,0)\\); above it sheep win, \\((0,2)\\); \\((1,1)\\) is a saddle",
    },
    ex3: {
      field: (x, y) => [y, -9 * x - x * x], center: [-3.5, 0], half: 11, labels: ["x_1 = y", "x_2 = y'"],
      eq: [[0, 0, "c"], [-9, 0, "u"]],
      seeds: [[1, 0], [2, 0], [3, 0], [-2, 0], [-5, 0], [-8, 0], [-9.6, 0], [-8.5, 0]],
      note: "a center at the origin; a saddle at \\((-9,0)\\); solutions starting far enough left run off to \\(-\\infty\\)",
    },
    pend: {
      field: (x, y) => [y, -Math.sin(x)], center: [0, 0], half: 3.2, labels: ["x", "y"],
      eq: [[0, 0, "c"], [Math.PI, 0, "u"], [-Math.PI, 0, "u"], [2 * Math.PI, 0, "c"], [-2 * Math.PI, 0, "c"]],
      seeds: [[0.8, 0], [1.6, 0], [2.4, 0], [3, 0], [-6, 2.2], [6, -2.2], [-6, 2.6], [6, -2.6]],
      note: "a center at \\((0,0)\\), where the pendulum swings back and forth; saddles at \\((\\pm\\pi, 0)\\), balanced upside down; above and below, it spins over the top",
    },
  };
  let cur = systems.ex1;

  // trajectory through p, by RK4 in either direction, until it leaves a generous box
  const run = (f, [x, y], dir, n = 2500, h = 0.004) => {
    const pts = [[x, y]];
    for (let i = 0; i < n; i++) {
      const k1 = f(x, y), k2 = f(x + h / 2 * dir * k1[0], y + h / 2 * dir * k1[1]), k3 = f(x + h / 2 * dir * k2[0], y + h / 2 * dir * k2[1]), k4 = f(x + h * dir * k3[0], y + h * dir * k3[1]);
      x += dir * h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); y += dir * h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
      if (!Number.isFinite(x + y) || Math.abs(x) > 50 || Math.abs(y) > 50) break;
      pts.push([x, y]);
    }
    return pts;
  };
  let sep = [];
  const separatrix = s => {
    if (!s.sep) return [];
    const { at, dir } = s.sep, n = Math.hypot(...dir), e = 1e-4;
    return [1, -1].map(k => run(s.field, [at[0] + k * e * dir[0] / n, at[1] + k * e * dir[1] / n], -1, 4000, 0.004));
  };

  const canvas = $("demo-nl-canvas");
  const nearest = (x, y) => cur.eq.reduce((b, e) => (Math.hypot(x - e[0], y - e[1]) < Math.hypot(x - b[0], y - b[1]) ? e : b));
  const P = window.Phase.portrait(canvas, {
    ...cur,
    tint: (x, y, dx, dy) => { const e = nearest(x, y); return (x - e[0]) * dx + (y - e[1]) * dy > 0 ? C.rise : C.fall; },
    overlay(c, v) {
      c.strokeStyle = C.accent; c.lineWidth = 2.6; sep.forEach(s => path(c, v, s));
      for (const [x, y, k] of cur.eq) {
        const X = v.X(x), Y = v.Y(y);
        if (k === "s") dot(c, X, Y, 6, C.ink);
        else { c.beginPath(); c.arc(X, Y, 6, 0, 7); c.fillStyle = C.card; c.fill(); c.lineWidth = 2; c.strokeStyle = C.ink; c.stroke(); }
        if (k === "c") { c.beginPath(); c.arc(X, Y, 10, 0, 7); c.lineWidth = 1; c.stroke(); }
      }
    },
  });

  const sweep = () => { P.clear(); cur.seeds.forEach((p, i) => P.add(p[0], p[1], i * 0.1)); };
  const choose = name => {
    cur = systems[name]; sep = separatrix(cur);
    P.configure({ field: cur.field, center: cur.center, half: cur.half, labels: cur.labels });
    $("nl-sys").querySelectorAll("button").forEach(b => b.setAttribute("aria-pressed", b.dataset.sys === name));
    rich($("nl-note"), cur.note);
    sweep();
  };
  $("nl-sys").addEventListener("click", e => { const b = e.target.closest("button[data-sys]"); if (b) choose(b.dataset.sys); });
  $("nl-sweep").addEventListener("click", sweep);
  $("nl-clear").addEventListener("click", () => P.clear());
  const flow = $("nl-flow");
  flow.setAttribute("aria-pressed", P.flowing);
  flow.addEventListener("click", () => { P.flow(!P.flowing); flow.setAttribute("aria-pressed", P.flowing); });
  requestAnimationFrame(() => choose("ex1"));
})();
