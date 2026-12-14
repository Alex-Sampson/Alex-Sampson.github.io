// Phase portraits for planar systems x' = f(x, y), y' = g(x, y).
// Load after lesson.js. Phase.portrait(canvas, options) draws faint direction marks, short streaks that
// flow with the field, and trajectories the reader drops by clicking (forward in ink, backward dashed).
//   options.field(x, y) -> [dx, dy]      the system
//   options.half                          half-height of the window in phase units (width follows the canvas)
//   options.center                        [x, y] the window is centred on (default [0, 0])
//   options.tint(x, y, dx, dy) -> colour  streak colour (default: towards / away from options.center)
//   configure({ ...options }) swaps the field, window or overlay and clears the drawn trajectories
//   options.overlay(c, v)                 extra drawing over the field (eigen-lines, equilibria, insets)
//   options.labels                        [xName, yName]
// Returns { set(field), clear(), add(x, y, delay), redraw(), view() }.
window.Phase = (() => {
  const { C, reduced, fit, axes, line, dot, path, register, mtext, unmath } = window.Lesson;

  function portrait(canvas, o) {
    let field = o.field, v, W = 0, H = 0, base, particles = [], curves = [], flowing = !reduced, hover = null;
    const ctr = () => o.center || [0, 0];
    const tint = (x, y, dx, dy) => o.tint ? o.tint(x, y, dx, dy) : ((x - ctr()[0]) * dx + (y - ctr()[1]) * dy) > 0 ? C.rise : C.fall;

    const pixelDir = (x, y) => {
      const [dx, dy] = field(x, y), px = dx * v.w / (v.x1 - v.x0), py = -dy * v.h / (v.y1 - v.y0), n = Math.hypot(px, py);
      return n < 1e-9 || !Number.isFinite(n) ? null : [px / n, py / n, dx, dy];
    };
    const spawn = p => Object.assign(p, { x: v.x0 + Math.random() * (v.x1 - v.x0), y: v.y0 + Math.random() * (v.y1 - v.y0), age: 0, life: 1 + Math.random() * 2.5, trail: [] });

    function layout() {
      const s = fit(canvas); W = s.w; H = s.h;
      base = document.createElement("canvas"); base.width = canvas.width; base.height = canvas.height;
      const c = base.getContext("2d"); c.setTransform(canvas.width / W, 0, 0, canvas.height / H, 0, 0); c.lineCap = "round";
      const rect = [34, 10, W - 48, H - 34], half = o.half || 3, hw = half * rect[2] / rect[3];
      const step = half > 8 ? [4, 4] : half > 6 ? [2, 2] : half > 2.5 ? [1, 1] : [0.5, 0.5];
      const [cx, cy] = ctr();
      v = axes(c, rect, [cx - hw, cx + hw, cy - half, cy + half], "", step);
      c.strokeStyle = C["ink-faint"]; c.lineWidth = 1.2;
      if (v.x0 < 0 && v.x1 > 0) line(c, v.X(0), v.t, v.X(0), v.t + v.h);
      if (v.y0 < 0 && v.y1 > 0) line(c, v.l, v.Y(0), v.l + v.w, v.Y(0));
      const nx = Math.round(v.w / 30), ny = Math.round(v.h / 30);
      c.lineWidth = 1.4; c.globalAlpha = 0.3;
      for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
        const x = v.x0 + (i + 0.5) * (v.x1 - v.x0) / nx, y = v.y0 + (j + 0.5) * (v.y1 - v.y0) / ny, d = pixelDir(x, y);
        if (!d) continue;
        c.strokeStyle = C.flat; line(c, v.X(x) - d[0] * 6, v.Y(y) - d[1] * 6, v.X(x) + d[0] * 6, v.Y(y) + d[1] * 6);
      }
      c.globalAlpha = 1;
      particles = Array.from({ length: Math.round(W * H / 3000) }, () => spawn({}));
    }

    // RK4 along the field, in phase units, with steps sized to the speed so slow regions still advance
    function trace(x, y, dir) {
      const pts = [[x, y]], span = v.y1 - v.y0, f = (a, b) => field(a, b);
      for (let i = 0; i < 1500; i++) {
        const [dx, dy] = f(x, y), sp = Math.hypot(dx, dy);
        if (!(sp > 1e-7) || !Number.isFinite(sp)) break;
        const h = dir * Math.min(0.02, 0.006 * span / sp);
        const k1 = f(x, y), k2 = f(x + h / 2 * k1[0], y + h / 2 * k1[1]), k3 = f(x + h / 2 * k2[0], y + h / 2 * k2[1]), k4 = f(x + h * k3[0], y + h * k3[1]);
        x += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); y += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
        pts.push([x, y]);
        if (x < v.x0 - span || x > v.x1 + span || y < v.y0 - span || y > v.y1 + span) break;
      }
      return pts;
    }
    const curve = (x, y) => ({ x, y, fwd: trace(x, y, 1), back: trace(x, y, -1), age: 0 });

    function frame(dt) {
      if (canvas.clientWidth !== W || canvas.clientHeight !== H || !base) layout();
      const c = canvas.getContext("2d"); c.setTransform(canvas.width / W, 0, 0, canvas.height / H, 0, 0);
      c.clearRect(0, 0, W, H); c.drawImage(base, 0, 0, W, H);
      unmath(canvas);
      mtext(c, (o.labels || ["x"])[0], v.l + v.w - 6, v.t + v.h - 7, C["ink-faint"], "right", 13);
      if (o.labels && o.labels[1]) mtext(c, o.labels[1], v.l + 6, v.t + 14, C["ink-faint"], "left", 13);
      c.save(); c.beginPath(); c.rect(v.l, v.t, v.w, v.h); c.clip(); c.lineCap = "round";
      if (flowing) {
        const sx = (v.x1 - v.x0) / v.w, sy = (v.y1 - v.y0) / v.h;
        for (const p of particles) {
          const d = pixelDir(p.x, p.y);
          p.age += dt;
          if (!d || p.age > p.life || p.x < v.x0 || p.x > v.x1 || p.y < v.y0 || p.y > v.y1) { spawn(p); continue; }
          p.x += d[0] * 50 * dt * sx; p.y -= d[1] * 50 * dt * sy;
          p.trail.push([p.x, p.y]); if (p.trail.length > 14) p.trail.shift();
          const fade = Math.min(1, p.age * 3, (p.life - p.age) * 2);
          c.strokeStyle = tint(p.x, p.y, d[2], d[3]);
          for (let i = 1; i < p.trail.length; i++) {
            c.globalAlpha = 0.85 * fade * i / p.trail.length; c.lineWidth = 0.8 + 2 * i / p.trail.length;
            line(c, v.X(p.trail[i - 1][0]), v.Y(p.trail[i - 1][1]), v.X(p.trail[i][0]), v.Y(p.trail[i][1]));
          }
        }
        c.globalAlpha = 1;
      }
      if (hover) { c.setLineDash([4, 5]); c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.5; path(c, v, hover.fwd); path(c, v, hover.back); c.setLineDash([]); }
      if (o.overlay) o.overlay(c, v);
      for (const k of curves) {
        k.age += dt;
        const g = Math.min(1, Math.max(0, k.age) / 1.2), ease = 1 - (1 - g) ** 3;
        const part = pts => pts.slice(0, Math.max(1, Math.ceil(pts.length * ease)));
        c.strokeStyle = C.card; c.lineWidth = 5; path(c, v, part(k.fwd));
        c.strokeStyle = C.ink; c.lineWidth = 2.2; path(c, v, part(k.fwd));
        c.setLineDash([5, 5]); c.strokeStyle = C["ink-soft"]; c.lineWidth = 1.5; path(c, v, part(k.back)); c.setLineDash([]);
        const f = part(k.fwd), [ex, ey] = f[f.length - 1];
        if (f.length > 3 && ex > v.x0 && ex < v.x1 && ey > v.y0 && ey < v.y1) {   // arrowhead at the moving end
          const [px, py] = f[f.length - 3], a = Math.atan2(v.Y(ey) - v.Y(py), v.X(ex) - v.X(px));
          c.fillStyle = C.ink; c.beginPath(); c.moveTo(v.X(ex), v.Y(ey));
          c.lineTo(v.X(ex) - 9 * Math.cos(a - 0.45), v.Y(ey) - 9 * Math.sin(a - 0.45)); c.lineTo(v.X(ex) - 9 * Math.cos(a + 0.45), v.Y(ey) - 9 * Math.sin(a + 0.45)); c.fill();
        }
        if (k.age > 0) dot(c, v.X(k.x), v.Y(k.y), 4.5, C.accent);
      }
      c.restore();
    }
    const at = e => {
      const r = canvas.getBoundingClientRect(), x = v.x0 + (e.clientX - r.left - v.l) / v.w * (v.x1 - v.x0), y = v.y0 + (v.t + v.h - (e.clientY - r.top)) / v.h * (v.y1 - v.y0);
      return x >= v.x0 && x <= v.x1 && y >= v.y0 && y <= v.y1 ? [x, y] : null;
    };
    canvas.addEventListener("pointermove", e => { if (e.pointerType !== "mouse" || !v) return; const p = at(e); hover = p && curve(...p); });
    canvas.addEventListener("pointerleave", () => (hover = null));
    canvas.addEventListener("click", e => { if (!v) return; const p = at(e); if (p) add(...p); });
    function add(x, y, delay = 0) { if (!v) layout(); const k = curve(x, y); if (!reduced) k.age = -delay; curves.push(k); if (curves.length > 24) curves.shift(); }
    register(canvas, frame);
    return {
      set(f) { field = f; curves = []; hover = null; if (v) layout(); },
      configure(more) { Object.assign(o, more); if (more.field) field = more.field; curves = []; hover = null; if (v) layout(); },
      clear() { curves = []; },
      add,
      flow(on) { flowing = on; },
      get flowing() { return flowing; },
      view: () => { if (!v) layout(); return v; },
    };
  }
  return { portrait };
})();
