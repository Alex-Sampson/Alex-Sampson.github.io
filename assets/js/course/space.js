// Shared 3D engine for the Calculus III figures: an orthographic camera that the reader can
// drag to rotate, shaded surfaces, and lines, arrows, dots and labels sorted by depth.
// At the starting view the x axis points to the lower left, y to the right, and z up.
window.Space = (() => {
  const { $, C, view, reduced, rich, unmath } = window.Lesson;
  const rad = d => d * Math.PI / 180;

  // ---- vectors ----
  const V = {
    add: (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
    sub: (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
    scale: (k, a) => [k * a[0], k * a[1], k * a[2]],
    dot: (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
    len: a => Math.hypot(a[0], a[1], a[2]),
    unit: a => { const n = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / n, a[1] / n, a[2] / n]; },
    cross: (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
    lerp: (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
  };
  const fmt = v => (Math.abs(v - Math.round(v)) < 1e-9 ? String(Math.round(v) || 0) : v.toFixed(2)).replace("-", "−");
  const vec = p => `\\langle ${p.map(fmt).join(",\\,")}\\rangle`;   // TeX

  // ---- colours: resolve the page's CSS colours to RGB so they can be shaded ----
  const probe = document.createElement("canvas").getContext("2d", { willReadFrequently: true });
  const cache = new Map();
  function rgb(color) {
    if (Array.isArray(color)) return color;
    if (!cache.has(color)) {
      probe.clearRect(0, 0, 1, 1);
      probe.fillStyle = C[color] || color;
      probe.fillRect(0, 0, 1, 1);
      cache.set(color, [...probe.getImageData(0, 0, 1, 1).data].slice(0, 3));
    }
    return cache.get(color);
  }
  const mix = (a, b, t) => { const p = rgb(a), q = rgb(b); return [0, 1, 2].map(k => p[k] + (q[k] - p[k]) * t); };
  const rgba = (color, alpha = 1) => { const [r, g, b] = rgb(color); return `rgba(${r | 0}, ${g | 0}, ${b | 0}, ${alpha})`; };
  // Blue for low values, sand in the middle, scarlet for high values (t from 0 to 1)
  const stops = [[43, 101, 146], [128, 166, 185], [226, 212, 188], [199, 123, 98], [132, 34, 47]];
  function heat(t) {
    const s = Math.max(0, Math.min(0.9999, t)) * (stops.length - 1), i = Math.floor(s);
    return mix(stops[i], stops[i + 1], s - i);
  }

  // ---- one figure ----
  function stage(fid, opts, draw) {
    const canvas = $(`${fid}-canvas`);
    const home = { az: opts.az ?? 32, el: opts.el ?? 22 };
    let az = home.az, el = home.el;
    const inputs = opts.inputs || [];
    canvas.classList.add("stage");
    canvas.tabIndex = 0;
    const hint = document.createElement("div");
    hint.className = "stage-hint";
    hint.textContent = "Drag to rotate · double-click to reset";
    // labels are typeset with KaTeX in a layer lying over the canvas
    const wrap = document.createElement("div"), layer = document.createElement("div");
    wrap.className = "stage-wrap";
    layer.className = "stage-labels";
    layer.setAttribute("aria-hidden", "true");
    canvas.before(wrap);
    wrap.append(canvas, layer);
    wrap.after(hint);
    const tags = [];

    let project = null;
    let clock = 0;                       // seconds of animation played so far

    const render = () => {
      const w = canvas.clientWidth, h = canvas.clientHeight, dpr = devicePixelRatio || 1;
      if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
        canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
      }
      const c = canvas.getContext("2d");
      c.setTransform(dpr, 0, 0, dpr, 0, 0);
      c.clearRect(0, 0, w, h);
      c.lineCap = c.lineJoin = "round";

      const values = inputs.map(id => +$(id).value);
      inputs.forEach((id, i) => {
        const out = $(`${id}-out`), step = +$(id).step;
        if (out) out.textContent = step < 1 ? values[i].toFixed(step < 0.05 ? 2 : 1).replace("-", "−") : fmt(values[i]);
      });

      const E = typeof opts.extent === "function" ? opts.extent(values) : (opts.extent || 4);
      const centre = typeof opts.center === "function" ? opts.center(values) : (opts.center || [0, 0, 0]);
      const a = rad(az), e = rad(el);
      const D = [Math.cos(e) * Math.cos(a), Math.cos(e) * Math.sin(a), Math.sin(e)];   // toward the viewer
      const R = [-Math.sin(a), Math.cos(a), 0];                                         // screen right
      const U = [-Math.sin(e) * Math.cos(a), -Math.sin(e) * Math.sin(a), Math.cos(e)];  // screen up
      const s = Math.min(w, h * 1.15) / (2.3 * E) * (opts.zoom || 1) * (w < 480 ? 0.9 : 1);   // a little margin on phones
      const cy = h * (0.5 - (opts.shiftY || 0));
      const P = p => { const q = V.sub(p, centre); return [w / 2 + s * V.dot(q, R), cy - s * V.dot(q, U), V.dot(q, D)]; };
      const light = V.unit(V.add(V.add(D, V.scale(0.55, U)), V.scale(-0.45, R)));

      project = P;
      const items = [], labels = [], overlays = [], piece = E / 14;
      const push = (depth, fn) => items.push({ depth, fn });
      const shade = (color, n) => {
        const k = Math.abs(V.dot(n, light));
        return k > 0.62 ? mix(color, [255, 252, 246], (k - 0.62) * 1.15) : mix(color, [40, 24, 28], (0.62 - k) * 0.55);
      };

      const g = {
        E, az, el, P, rgba, clock,
        overlay(fn) { overlays.push(fn); },   // flat drawing on top, in canvas pixels
        note(text) { rich($(opts.note), text); },

        // A polyline, cut into short pieces so it passes correctly in front of and behind surfaces
        curve(pts, o = {}) {
          const style = rgba(o.color || "ink", o.alpha ?? 1), width = o.width || 1.8, dash = o.dash || [];
          let run = 0;
          for (let i = 0; i + 1 < pts.length; i++) {
            const from = pts[i], to = pts[i + 1];
            if (!from || !to) { run = 0; continue; }
            const n = Math.max(1, Math.ceil(V.len(V.sub(to, from)) / piece));
            for (let j = 0; j < n; j++) {
              const p = P(V.lerp(from, to, j / n)), q = P(V.lerp(from, to, (j + 1) / n));
              const offset = run;
              run += Math.hypot(q[0] - p[0], q[1] - p[1]);
              push((p[2] + q[2]) / 2 + (o.lift ?? 0.02) * E, () => {
                c.beginPath(); c.moveTo(p[0], p[1]); c.lineTo(q[0], q[1]);
                c.strokeStyle = style; c.lineWidth = width; c.setLineDash(dash); c.lineDashOffset = offset; c.stroke();
                c.setLineDash([]); c.lineDashOffset = 0;
              });
            }
          }
        },
        line(a0, b0, o) { g.curve([a0, b0], o); },

        arrow(from, to, o = {}) {
          const color = o.color || "ink", width = o.width || 2.6;
          const p = P(from), q = P(to), len = Math.hypot(q[0] - p[0], q[1] - p[1]);
          const L = Math.min(o.head || 12, len * 0.45);
          if (len < 2) return;
          g.curve([from, V.lerp(from, to, 1 - 0.8 * L / len)], { color, width, lift: o.lift ?? 0.03, dash: o.dash });
          const ang = Math.atan2(q[1] - p[1], q[0] - p[0]);
          push(q[2] + 0.05 * E, () => {
            c.beginPath(); c.moveTo(q[0], q[1]);
            c.lineTo(q[0] - L * Math.cos(ang - 0.38), q[1] - L * Math.sin(ang - 0.38));
            c.lineTo(q[0] - L * Math.cos(ang + 0.38), q[1] - L * Math.sin(ang + 0.38));
            c.closePath(); c.fillStyle = rgba(color); c.fill();
          });
          if (o.label) labels.push({ x: q[0] + 11 * Math.cos(ang), y: q[1] + 11 * Math.sin(ang) + 4, text: o.label, color, align: Math.cos(ang) < -0.3 ? "right" : Math.cos(ang) > 0.3 ? "left" : "center" });
        },

        dot(p, o = {}) {
          const q = P(p), r = o.r || 5.5;
          push(q[2] + 0.07 * E, () => {
            c.beginPath(); c.arc(q[0], q[1], r, 0, 7); c.fillStyle = rgba(o.color || "accent"); c.fill();
            c.lineWidth = 2; c.strokeStyle = rgba("card"); c.stroke();
          });
        },

        particle(p, o = {}) {
          const q = P(p), r = o.r || 2.6, fill = rgba(o.color || "ink", o.alpha ?? 1);
          push(q[2] + 0.04 * E, () => { c.beginPath(); c.arc(q[0], q[1], r, 0, 7); c.fillStyle = fill; c.fill(); });
        },

        trail(pts, color, alpha = 1, width = 1) {
          const n = pts.length;
          let a = n ? P(pts[0]) : null;
          for (let i = 1; i < n; i++) {
            const b = P(pts[i]), from = a, k = i / (n - 1);
            const style = rgba(color, alpha * k), size = (0.8 + 2.4 * k) * width;
            push((from[2] + b[2]) / 2 + 0.02 * E, () => {
              c.beginPath(); c.moveTo(from[0], from[1]); c.lineTo(b[0], b[1]); c.strokeStyle = style; c.lineWidth = size; c.stroke();
            });
            a = b;
          }
        },

        // Streamlines the reader has dropped, drawn on top with a pale halo
        streams(list) {
          overlays.push(() => {
            for (const s of list) {
              for (const part of s.parts) {
                const shown = part.slice(0, Math.max(2, Math.ceil(part.length * s.grown)));
                c.beginPath(); shown.forEach((p, i) => { const q = P(p); i ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1]); });
                c.strokeStyle = rgba("card"); c.lineWidth = 5.5; c.stroke();
                c.strokeStyle = rgba("ink"); c.lineWidth = 2.2; c.stroke();
              }
              const q = P(s.at);
              c.beginPath(); c.arc(q[0], q[1], 4.5, 0, 7); c.fillStyle = rgba("accent"); c.fill(); c.lineWidth = 2; c.strokeStyle = rgba("card"); c.stroke();
            }
          });
        },

        label(p, text, o = {}) {
          const q = P(p);
          labels.push({ x: q[0] + (o.dx ?? 8), y: q[1] + (o.dy ?? -8), text, color: o.color || "ink", align: o.align || "left", small: o.small });
        },

        // A flat polygon
        poly(pts, o = {}) {
          const qs = pts.map(P), depth = qs.reduce((t, q) => t + q[2], 0) / qs.length;
          const n = V.unit(V.cross(V.sub(pts[1], pts[0]), V.sub(pts[2], pts[0])));
          const fill = rgba(shade(o.color || "accent", n), o.alpha ?? 0.25);
          push(depth + (o.lift || 0) * E, () => {
            c.beginPath(); qs.forEach((q, i) => i ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1])); c.closePath();
            c.fillStyle = fill; c.fill();
          });
          if (o.edge) g.curve([...pts, pts[0]], { color: o.edge, width: o.width || 1.2 });
        },

        // A shaded parametrised surface r(u, v)
        surface(r, [u0, u1], [v0, v1], o = {}) {
          const nu = o.nu || 34, nv = o.nv || 26, alpha = o.alpha ?? 0.92;
          const pts = Array.from({ length: nu + 1 }, (_, i) => Array.from({ length: nv + 1 }, (_, j) =>
            r(u0 + (u1 - u0) * i / nu, v0 + (v1 - v0) * j / nv)));
          const scr = pts.map(row => row.map(P));
          for (let i = 0; i < nu; i++) for (let j = 0; j < nv; j++) {
            const q = [scr[i][j], scr[i + 1][j], scr[i + 1][j + 1], scr[i][j + 1]];
            const p00 = pts[i][j], p10 = pts[i + 1][j], p11 = pts[i + 1][j + 1], p01 = pts[i][j + 1];
            let n = V.cross(V.sub(p11, p00), V.sub(p01, p10));
            if (V.len(n) < 1e-12) n = D;
            const mid = V.scale(0.25, V.add(V.add(p00, p10), V.add(p11, p01)));
            const base = typeof o.color === "function" ? o.color(mid) : (o.color || "accent");
            const fill = rgba(shade(base, V.unit(n)), alpha);
            push((q[0][2] + q[1][2] + q[2][2] + q[3][2]) / 4 + (o.lift || 0) * E, () => {
              c.beginPath(); q.forEach((p, k) => k ? c.lineTo(p[0], p[1]) : c.moveTo(p[0], p[1])); c.closePath();
              c.fillStyle = fill; c.fill();
              if (alpha > 0.85) { c.strokeStyle = fill; c.lineWidth = 0.8; c.stroke(); }
            });
          }
          // A few coordinate curves to show the shape
          const [mu, mv] = o.mesh || [8, 6];
          const style = { color: o.meshColor || "ink", alpha: o.meshAlpha ?? 0.22, width: 0.8, lift: 0.004 };
          if (mu) for (let k = 0; k <= mu; k++) g.curve(pts[Math.round(k * nu / mu)], style);
          if (mv) for (let k = 0; k <= mv; k++) g.curve(pts.map(row => row[Math.round(k * nv / mv)]), style);
        },

        // Coordinate axes with tick numbers; the negative half is dashed
        axes(o = {}) {
          const L = o.length || E, zL = o.zLength || L, names = ["x", "y", "z"];
          const step = o.step || (L > 6 ? 2 : 1);
          for (let k = 0; k < 3; k++) {
            const len = k === 2 ? zL : L;
            const at = t => [0, 1, 2].map(i => (i === k ? t : 0));
            if (o.negative !== false) g.curve([at(k === 2 && o.zMin !== undefined ? o.zMin : -len), at(0)], { color: "ink-faint", width: 1, dash: [3, 4], alpha: 0.8, lift: 0 });
            g.arrow(at(0), at(len), { color: "ink-soft", width: 1.3, head: 9, lift: 0 });
            g.label(at(len * 1.09), names[k], { color: "ink-soft", dx: 0, dy: 4, align: "center" });
            if (o.ticks !== false) for (let t = step; t < len - 0.3 * step; t += step) {
              const q = P(at(t));
              push(q[2], () => { c.beginPath(); c.arc(q[0], q[1], 1.7, 0, 7); c.fillStyle = rgba("ink-soft"); c.fill(); });
              labels.push({ x: q[0] + (k === 2 ? -7 : 0), y: q[1] + (k === 2 ? 3 : 13), text: fmt(t * (k === 2 ? (o.zUnit || 1) : 1)), color: "ink-faint", align: k === 2 ? "right" : "center", small: true });
            }
          }
        },

        // A faint square grid on a horizontal plane
        floor(z = 0, L = E, o = {}) {
          const step = L > 6 ? 2 : 1;
          for (let t = -Math.floor(L / step) * step; t <= L + 1e-9; t += step) {
            g.curve([[t, -L, z], [t, L, z]], { color: "ink-faint", width: 0.7, alpha: o.alpha ?? 0.28, lift: -0.02 });
            g.curve([[-L, t, z], [L, t, z]], { color: "ink-faint", width: 0.7, alpha: o.alpha ?? 0.28, lift: -0.02 });
          }
        },

        // Arc of radius r at p, turning from direction a0 to direction b0, with a label
        angle(p, a0, b0, o = {}) {
          const u = V.unit(a0), t = V.unit(b0), r = o.r || E * 0.22;
          const th = Math.acos(Math.max(-1, Math.min(1, V.dot(u, t))));
          if (th < 0.02 || th > Math.PI - 0.02) return;
          const w = V.unit(V.sub(t, V.scale(V.dot(t, u), u)));
          const at = (x, rr) => V.add(p, V.add(V.scale(rr * Math.cos(x), u), V.scale(rr * Math.sin(x), w)));
          const pts = Array.from({ length: 25 }, (_, i) => at(th * i / 24, r));
          g.curve(pts, { color: o.color || "accent", width: 1.8, lift: 0.04 });
          g.poly([p, ...pts], { color: o.color || "accent", alpha: 0.14, lift: 0.01 });
          if (o.label) g.label(at(th / 2, r * 1.4), o.label, { color: o.color || "accent", dx: 0, dy: 4, align: "center" });
        },

        rightAngle(p, a0, b0, size = E * 0.09) {
          const u = V.scale(size, V.unit(a0)), t = V.scale(size, V.unit(b0));
          g.curve([V.add(p, u), V.add(p, V.add(u, t)), V.add(p, t)], { color: "ink", width: 1.1, lift: 0.05 });
        }
      };

      draw(g, values);
      items.sort((x, y) => x.depth - y.depth).forEach(it => it.fn());
      // tick numbers are drawn on the canvas; every other label is TeX
      let used = 0;
      for (const l of labels) {
        if (l.small || !window.katex) {
          c.font = "11px 'IBM Plex Mono', monospace";
          c.textAlign = l.align;
          const x = Math.max(4, Math.min(w - 4, l.x)), y = Math.max(12, Math.min(h - 4, l.y));
          c.lineWidth = 3.5; c.strokeStyle = rgba("card", 0.85); c.strokeText(l.text, x, y);
          c.fillStyle = rgba(l.color); c.fillText(l.text, x, y);
          continue;
        }
        const tag = tags[used] || (tags[used] = layer.appendChild(document.createElement("span")));
        used++;
        if (tag.dataset.tex !== l.text) {
          tag.dataset.tex = l.text;
          tag.hidden = false;
          katex.render(l.text, tag, { throwOnError: false });
          tag.dataset.w = tag.offsetWidth;
        }
        tag.hidden = false;
        const width = +tag.dataset.w || tag.offsetWidth;
        const left = l.x - (l.align === "right" ? width : l.align === "center" ? width / 2 : 0);
        tag.style.color = rgba(l.color);
        tag.style.transform = `translate(${Math.max(2, Math.min(w - width - 2, left))}px, ${Math.max(14, Math.min(h - 6, l.y))}px) translateY(-72%)`;
      }
      for (let i = used; i < tags.length; i++) tags[i].hidden = true;
      overlays.forEach(fn => fn(c, w, h));
    };

    const invalidate = view(canvas, render);
    inputs.forEach(id => $(id).addEventListener("input", () => {
      document.querySelectorAll(`#${fid} .pills button[data-set]`).forEach(x => x.removeAttribute("aria-pressed"));
      invalidate();
    }));
    const buttons = [...document.querySelectorAll(`#${fid} .pills button`)];
    buttons.forEach(b => b.addEventListener("click", () => {
      const kind = Object.keys(b.dataset)[0];
      buttons.filter(x => Object.keys(x.dataset)[0] === kind).forEach(x => x.setAttribute("aria-pressed", x === b));
      if (b.dataset.set) b.dataset.set.split(",").forEach((v, i) => ($(inputs[i]).value = v));
      if (b.dataset.view) [az, el] = b.dataset.view.split(",").map(Number);
      if (opts.pill) opts.pill(b);
      invalidate();
    }));

    // Play / pause: options.play = { sweep: sliderId, seconds: time for one pass, hold: pause at the end }.
    // The figure also gets g.clock, which only advances while playing. Nothing starts on its own.
    if (opts.play) {
      const { sweep, seconds = 8, hold = 1, auto = false } = opts.play;
      const button = document.createElement("button");
      button.type = "button";
      button.className = "play";
      const controls = document.querySelector(`#${fid} .demo-controls`);
      if (controls) controls.prepend(button); else canvas.before(button);
      const slider = sweep && $(sweep);
      let playing = false, seen = true, previous = 0, pos = 0, waited = 0;
      const show = () => { button.textContent = playing ? "❚❚ Pause" : "▶ Play"; button.setAttribute("aria-pressed", playing); };
      const frame = now => {
        if (!playing) return;
        const dt = Math.min(0.05, (now - previous) / 1000);
        previous = now;
        if (seen) {
          clock += dt;
          if (slider) {
            const lo = +slider.min, hi = +slider.max;
            if (pos >= hi) { waited += dt; if (waited >= hold) { pos = lo; waited = 0; } }
            else pos = Math.min(hi, pos + dt * (hi - lo) / seconds);
            slider.value = pos;
          }
          invalidate();
        }
        requestAnimationFrame(frame);
      };
      const stop = () => { playing = false; show(); };
      button.addEventListener("click", () => {
        playing = !playing;
        show();
        if (!playing) return;
        if (slider) { pos = +slider.value; if (pos >= +slider.max - 1e-6) pos = +slider.min; waited = 0; }
        previous = performance.now();
        requestAnimationFrame(frame);
      });
      if (slider) slider.addEventListener("input", stop);
      if (auto && !reduced) {                 // flowing fields start moving, unless the reader prefers reduced motion
        playing = true;
        previous = performance.now();
        requestAnimationFrame(frame);
      }
      new IntersectionObserver(entries => { seen = entries[entries.length - 1].isIntersecting; }).observe(canvas);
      show();
    }

    // options.click(point) receives the point of the plane z = 0 that the reader clicked (without dragging)
    if (opts.click) {
      let down = null;
      canvas.addEventListener("pointerdown", e => (down = [e.clientX, e.clientY]));
      canvas.addEventListener("pointerup", e => {
        if (!down || Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 5 || !project) return;
        const box = canvas.getBoundingClientRect(), x = e.clientX - box.left, y = e.clientY - box.top;
        const o = project([0, 0, 0]), a = project([1, 0, 0]), b = project([0, 1, 0]);
        const m = [a[0] - o[0], b[0] - o[0], a[1] - o[1], b[1] - o[1]], det = m[0] * m[3] - m[1] * m[2];
        if (Math.abs(det) < 1) return;
        const px = x - o[0], py = y - o[1];
        opts.click([(px * m[3] - py * m[1]) / det, (py * m[0] - px * m[2]) / det, 0]);
        invalidate();
      });
    }

    // Rotate by dragging or with the arrow keys
    let last = null;
    const turn = (dAz, dEl) => { az += dAz; el = Math.max(-35, Math.min(88, el + dEl)); invalidate(); };
    canvas.addEventListener("pointerdown", e => { last = [e.clientX, e.clientY]; canvas.setPointerCapture(e.pointerId); canvas.classList.add("dragging"); });
    canvas.addEventListener("pointermove", e => {
      if (!last) return;
      turn(-(e.clientX - last[0]) * 0.45, (e.clientY - last[1]) * 0.35);
      last = [e.clientX, e.clientY];
    });
    const stop = () => { last = null; canvas.classList.remove("dragging"); };
    canvas.addEventListener("pointerup", stop);
    canvas.addEventListener("pointercancel", stop);
    canvas.addEventListener("dblclick", () => { az = home.az; el = home.el; if (opts.reset) opts.reset(); invalidate(); });
    canvas.addEventListener("keydown", e => {
      const step = { ArrowLeft: [8, 0], ArrowRight: [-8, 0], ArrowUp: [0, 6], ArrowDown: [0, -6] }[e.key];
      if (step) { e.preventDefault(); turn(...step); }
    });
    return invalidate;
  }

  const range = (n, a, b) => Array.from({ length: n + 1 }, (_, i) => a + (b - a) * i / n);

  // Follow the field F for time s from the point p (midpoint rule); used to move particles
  const flow = (F, p, s, n = 8) => {
    let q = p;
    for (let i = 0; i < n; i++) {
      const h = s / n, m = V.add(q, V.scale(h / 2, F(q)));
      q = V.add(q, V.scale(h, F(m)));
    }
    return q;
  };

  // Particles that drift along F, each leaving a short streak. options:
  //   F, seed() (a random starting point), n, inside(p), color(p, velocity), width
  function particles({ F, seed, n = 120, inside = () => true, color = () => "ink", width = 1 }) {
    const H = 1 / 40, LENGTH = 15;
    let list = [], last = null, pending = 0;
    const spawn = q => Object.assign(q, { p: seed(), age: 0, life: 1.6 + Math.random() * 2.6, trail: [] });
    const step = () => {
      for (const q of list) {
        q.p = flow(F, q.p, H, 2);
        q.age += H;
        q.trail.push(q.p);
        if (q.trail.length > LENGTH) q.trail.shift();
        if (q.age > q.life || !inside(q.p) || !q.p.every(Number.isFinite)) spawn(q);
      }
    };
    return {
      reset() { list = []; },
      draw(g) {
        if (!list.length) {
          list = Array.from({ length: n }, () => spawn({}));
          for (let k = 0; k < 90; k++) step();       // start with the streaks already spread out
          last = g.clock;
        }
        pending += Math.max(0, Math.min(0.1, g.clock - last));
        last = g.clock;
        for (let k = 0; pending >= H && k < 4; k++, pending -= H) step();
        for (const q of list) {
          const fade = Math.min(1, q.age * 3, (q.life - q.age) * 2);
          g.trail(q.trail, color(q.p, F(q.p)), Math.max(0, fade), width);
        }
      }
    };
  }
  // A streamline through p, traced both ways, as two lists of points
  function streamline(F, p, inside, length = 9) {
    const half = sign => {
      const pts = [p];
      let q = p;
      for (let i = 0; i < 400 && i * 0.05 < length; i++) {
        const f = F(q), size = V.len(f);
        if (size < 1e-3) break;
        q = flow(x => { const w = F(x); return V.scale(sign / (V.len(w) || 1), w); }, q, 0.05, 1);
        if (!inside(q)) break;
        pts.push(q);
      }
      return pts;
    };
    return { at: p, parts: [half(1), half(-1)], grown: 0, born: null };
  }
  const grow = (list, clock) => list.forEach(s => {
    if (s.born === null) s.born = clock;
    const t = Math.min(1, (clock - s.born) / 1.1);
    s.grown = reduced || s.frozen ? 1 : 1 - (1 - t) ** 3;
  });

  return { stage, V, fmt, vec, mix, heat, range, flow, particles, streamline, grow };
})();
