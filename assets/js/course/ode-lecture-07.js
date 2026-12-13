// Lecture 7: the roots of a cubic and the three basic solutions they give
(() => {
  const { $, C, fit, axes, line, dot, path, view, rich } = window.Lesson;
  const canvas = $("demo-roots-canvas"), rIn = $("roots-r"), aIn = $("roots-a"), bIn = $("roots-b");
  const END = 6, sample = fn => Array.from({ length: 400 }, (_, i) => { const x = END * i / 399; return [x, fn(x)]; });
  const num = (q, d = 2) => { const s = (+q.toFixed(d)).toString(); return s === "-0" ? "0" : s; };
  const term = (q, tail) => { if (Math.abs(q) < 1e-9) return ""; const s = num(Math.abs(q)); return (q < 0 ? " - " : " + ") + (s === "1" && tail ? "" : s) + tail; };

  const redraw = view(canvas, () => {
    const r1 = +rIn.value, a = +aIn.value, b = +bIn.value;
    const { c, w, h } = fit(canvas);
    c.clearRect(0, 0, w, h);
    const side = Math.min(h - 44, w * 0.34);
    // complex plane
    const P = axes(c, [36, 10, side, side], [-2, 1, -4.5, 4.5], "Re", [1, 1.5]);
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2;
    line(c, P.X(0), P.t, P.X(0), P.t + P.h); line(c, P.l, P.Y(0), P.l + P.w, P.Y(0));
    c.fillStyle = C["ink-faint"]; c.textAlign = "left"; c.fillText("Im", P.X(0) + 5, P.t + 12);
    c.fillStyle = C.rise; c.globalAlpha = 0.06; c.fillRect(P.l, P.t, P.X(0) - P.l, P.h); c.globalAlpha = 1;
    dot(c, P.X(r1), P.Y(0), 7, C.ink);
    dot(c, P.X(a), P.Y(b), 7, C.accent);
    if (b > 0) dot(c, P.X(a), P.Y(-b), 7, C.accent);
    // solutions
    const left = 36 + side + 56;
    const v = axes(c, [left, 10, w - left - 14, h - 34], [0, END, -3, 3], "x", [1, 1]);
    c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip();
    c.strokeStyle = C["ink-faint"]; c.lineWidth = 1; line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
    let f1 = x => Math.exp(r1 * x), f2, f3, names;
    const same = Math.abs(r1 - a) < 1e-9;
    if (b > 0) {
      f2 = x => Math.exp(a * x) * Math.cos(b * x); f3 = x => Math.exp(a * x) * Math.sin(b * x);
      names = [`e^{${num(r1)}x}`, `e^{${num(a)}x}\\cos ${num(b, 1)}x`, `e^{${num(a)}x}\\sin ${num(b, 1)}x`];
    } else {
      f2 = x => Math.exp(a * x); f3 = x => x * Math.exp(a * x);
      if (same) f1 = x => x * x * Math.exp(a * x);
      names = [same ? `x^2e^{${num(a)}x}` : `e^{${num(r1)}x}`, `e^{${num(a)}x}`, `xe^{${num(a)}x}`];
    }
    c.lineWidth = 2.4;
    c.strokeStyle = C.ink; path(c, v, sample(f1));
    c.strokeStyle = C.accent; path(c, v, sample(f2));
    c.strokeStyle = C.rise; c.setLineDash([7, 5]); path(c, v, sample(f3)); c.setLineDash([]);
    c.restore();
    $("roots-r-out").textContent = r1.toFixed(2); $("roots-a-out").textContent = a.toFixed(2); $("roots-b-out").textContent = b.toFixed(1);
    const s = a * a + b * b;
    const poly = "r^3" + term(-(2 * a + r1), "r^2") + term(s + 2 * a * r1, "r") + term(-r1 * s, "");
    const top = Math.max(r1, a);
    const fate = top < -1e-9 ? "every solution decays" : top > 1e-9 ? "some solutions grow" : "some solutions neither grow nor decay";
    rich($("roots-note"), `\\(${poly} = 0\\) · solutions \\(${names.join(",\\ ")}\\) · ${fate}`);
  });
  [rIn, aIn, bIn].forEach(i => i.addEventListener("input", redraw));
  canvas.closest("figure").querySelectorAll("[data-set]").forEach(btn => btn.addEventListener("click", e => {
    [rIn.value, aIn.value, bIn.value] = e.target.closest("button").dataset.set.split(","); redraw();
  }));
})();
