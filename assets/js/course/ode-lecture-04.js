// Lecture 4: a Cauchy–Euler solution drawn against x, or against t = ln x
(() => {
  const { $, C, reduced, fit, line, dot, path, register, mtext } = window.Lesson;
  const canvas = $("demo-ce-canvas");
  const ids = ["ce-b", "ce-c", "ce-y0", "ce-v0"], inputs = ids.map($);
  const T0 = Math.log(0.05), T1 = Math.log(12);
  let mix = 0, target = 0, dirty = true, width = 0;

  // x^2 y'' + b x y' + c y = 0, y(1)=y0, y'(1)=v0, written in t = ln x
  function solve(b, c, y0, v0) {
    const p = b - 1, d = p * p - 4 * c, a = -p / 2;
    if (Math.abs(d) < 1e-9) return { type: `\\(r = ${+a.toFixed(2)}\\) twice`, y: t => (y0 + (v0 - a * y0) * t) * Math.exp(a * t) };
    if (d > 0) {
      const r = a + Math.sqrt(d) / 2, q = a - Math.sqrt(d) / 2, k = (v0 - q * y0) / (r - q);
      return { type: `\\(r = ${+r.toFixed(2)},\\ ${+q.toFixed(2)}\\)`, y: t => k * Math.exp(r * t) + (y0 - k) * Math.exp(q * t) };
    }
    const beta = Math.sqrt(-d) / 2, s = (v0 - a * y0) / beta;
    return { type: `\\(r = ${+a.toFixed(2)} \\pm ${+beta.toFixed(2)}i\\)`, y: t => Math.exp(a * t) * (y0 * Math.cos(beta * t) + s * Math.sin(beta * t)) };
  }

  function draw() {
    const vals = inputs.map(i => +i.value);
    ids.forEach((id, i) => ($(id + "-out").textContent = vals[i].toFixed(2)));
    const sol = solve(...vals);
    const { c, w, h } = fit(canvas);
    c.clearRect(0, 0, w, h);
    const l = 40, top = 12, W = w - l - 14, H = h - 40;
    // blend between the two horizontal scales
    const X = t => l + W * ((1 - mix) * (Math.exp(t) / Math.exp(T1)) + mix * (t - T0) / (T1 - T0));
    const Y = y => top + H / 2 - y / 4 * H / 2;
    c.strokeStyle = C.grid; c.lineWidth = 1; c.fillStyle = C["ink-faint"]; c.font = "11px 'IBM Plex Sans', sans-serif";
    c.textAlign = "right";
    for (let y = -4; y <= 4; y += 2) { line(c, l, Y(y), l + W, Y(y)); c.fillText(y, l - 7, Y(y) + 4); }
    c.textAlign = "center";
    for (const x of mix < 0.5 ? [1, 2, 4, 6, 8, 10, 12] : [0.05, 0.1, 0.2, 0.5, 1, 2, 4, 8]) {
      const px = X(Math.log(x)); line(c, px, top, px, top + H); c.fillText(mix < 0.5 ? x : `${+Math.log(x).toFixed(1)}`, px, top + H + 15);
    }
    mtext(c, mix < 0.5 ? "x" : "t = \\ln x", l + W - 4, top + H - 6, C["ink-faint"], "right", 13);
    c.save(); c.beginPath(); c.rect(l, top, W, H); c.clip();
    c.strokeStyle = C["ink-faint"]; line(c, l, Y(0), l + W, Y(0));
    c.strokeStyle = C.accent; c.setLineDash([4, 5]); line(c, X(0), top, X(0), top + H); c.setLineDash([]);
    c.strokeStyle = C.ink; c.lineWidth = 2.5; c.beginPath();
    for (let i = 0; i <= 900; i++) { const t = T0 + (T1 - T0) * i / 900, y = Math.max(-40, Math.min(40, sol.y(t))); i ? c.lineTo(X(t), Y(y)) : c.moveTo(X(t), Y(y)); }
    c.stroke();
    dot(c, X(0), Y(vals[2]), 5, C.accent);
    c.restore();
    window.Lesson.rich($("ce-note"), sol.type);
  }

  register(canvas, dt => {
    if (mix !== target) { mix = reduced ? target : target > mix ? Math.min(target, mix + dt / 1.6) : Math.max(target, mix - dt / 1.6); dirty = true; }
    if (!dirty && canvas.clientWidth === width) return;
    width = canvas.clientWidth; dirty = false; draw();
  });
  inputs.forEach(i => i.addEventListener("input", () => (dirty = true)));
  const axisPills = [...document.querySelectorAll("#demo-ce [data-axis]")];
  axisPills.forEach(b => b.addEventListener("click", () => {
    target = b.dataset.axis === "t" ? 1 : 0;
    axisPills.forEach(p => p.setAttribute("aria-pressed", p === b));
  }));
  document.querySelectorAll("#demo-ce [data-preset]").forEach(b => b.addEventListener("click", () => {
    b.dataset.preset.split(",").forEach((value, i) => (inputs[i].value = value));
    dirty = true;
  }));
})();
