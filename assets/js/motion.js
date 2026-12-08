/* ============================================================
   motion.js — quiet motion layer for alex-sampson.github.io
   Adds: sliding menu underline, page arrival, section labels
   that draw in, watercolour bleed on Explore rows, a living 3D
   shape in the Research section, and (every page) a slow
   peaked-mesh background in FSU Gold. The shape is drawn as a wireframe.
   Respects prefers-reduced-motion: everything stands still.
   ============================================================ */
(function () {
  const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;
  const root = document.documentElement;
  root.classList.add('motion');
  const ok = (v, al) => `oklch(${v[0]} ${v[1]} ${v[2]}${al != null ? ' / ' + al : ''})`;
  const acc = { a: [.72, .13, 82] };              // gold: the shape figure
  const bgc = { a: [.74, .07, 85], k: 1.4 };      // FSU Gold: the background mesh

  // Shared SVG filter for the watercolour edge
  const defs = document.createElement('div');
  defs.innerHTML = '<svg width="0" height="0" style="position:absolute" aria-hidden="true"><filter id="bleed" filterUnits="userSpaceOnUse" x="-200" y="-200" width="3000" height="800"><feTurbulence type="fractalNoise" baseFrequency=".016 .03" numOctaves="4" seed="7" result="t"/><feDisplacementMap in="SourceGraphic" in2="t" scale="34" xChannelSelector="R" yChannelSelector="G"/></filter></svg>';
  document.body.appendChild(defs.firstChild);

  // ---------- Sliding underline in the top menu ----------
  const nav = document.querySelector('.topnav');
  if (nav) {
    const ind = document.createElement('span'); ind.className = 'ind'; ind.setAttribute('aria-hidden', 'true'); nav.appendChild(ind);
    const cur = () => nav.querySelector('a.current');
    const place = a => {
      if (!a) { ind.style.opacity = 0; return; }
      ind.style.opacity = 1; ind.style.left = a.offsetLeft + 'px'; ind.style.width = a.offsetWidth + 'px';
      ind.style.top = (a.offsetTop + a.offsetHeight + 7) + 'px';
    };
    nav.querySelectorAll('a').forEach(a => { a.addEventListener('mouseenter', () => place(a)); a.addEventListener('focus', () => place(a)); });
    nav.addEventListener('mouseleave', () => place(cur()));
    const navRo = new ResizeObserver(() => place(cur())); navRo.observe(nav);
    place(cur());
  }

  // ---------- Arrival: keep the hero zoom inside its frame ----------
  const heroImg = document.querySelector('.hero-banner img');
  if (heroImg) { const w = document.createElement('div'); w.className = 'hero-clip'; heroImg.before(w); w.appendChild(heroImg); }

  // ---------- Section labels and equations reveal once in view ----------
  const revealObs = new IntersectionObserver(es => es.forEach(e => {
    if (e.isIntersecting) { e.target.classList.add('in'); revealObs.unobserve(e.target); }
  }), { threshold: 0.3 });
  document.querySelectorAll('.section-label, .metric-eq').forEach(el => revealObs.observe(el));

  // ---------- Watercolour bleed on Explore rows ----------
  const SVGNS = 'http://www.w3.org/2000/svg';
  document.querySelectorAll('.hub-list a').forEach(a => {
    const svg = document.createElementNS(SVGNS, 'svg'); svg.setAttribute('class', 'bleed'); svg.setAttribute('aria-hidden', 'true');
    const g = document.createElementNS(SVGNS, 'g'); g.setAttribute('filter', 'url(#bleed)');
    const mk = st => { const c = document.createElementNS(SVGNS, 'circle'); c.setAttribute('style', st); g.append(c); return c; };
    // several overlapping blots that start at different times and spread at different rates, then a few pale "blooms" inside
    const blots = Array.from({ length: 6 }, () => ({ pool: null, body: null }));
    // each blot is a darker pooled rim plus a translucent body, so overlapping blots build up like layered washes
    // all rims first, then all bodies on top: blotchy while spreading, one even colour once the row is full
    // translucent layered blots; every blot grows past the row's corners, so the rims all leave the row and the end state is even
    blots.forEach((b, i) => {
      b.pool = mk('fill:color-mix(in srgb,var(--blue-dry) 78%,var(--blue));opacity:' + (i ? .45 : .75));
      b.body = mk('fill:var(--blue-dry);opacity:' + (i ? .5 : .8));
    });
    const blooms = [];
    svg.append(g); a.prepend(svg);
    let raf = 0, op = 0, phase = 'idle', t0 = 0, op0 = 0, plan = [], bl = [];
    const GROW = 2600, FADE = 350;
    const rnd = (a, b) => a + Math.random() * (b - a);
    function layout(x, y, w, hgt) {
      const reach = (cx, cy) => Math.hypot(Math.max(cx, w - cx), Math.max(cy, hgt - cy)) + 90;
      plan = blots.map((b, i) => {
        if (!i) return { x, y, R: reach(x, y), d: 0, s: 1 };
        const px = x + rnd(-90, 90), py = y + rnd(-18, 18);
        return { x: px, y: py, R: reach(px, py), d: rnd(.05, .3), s: rnd(1, 1.25) };
      });
      bl = blooms.map(() => ({ x: rnd(w * .1, w * .9), y: rnd(hgt * .2, hgt * .8), R: rnd(10, 30), d: rnd(.45, .8) }));
      plan.forEach((p, i) => { for (const c of [blots[i].pool, blots[i].body]) { c.setAttribute('cx', p.x); c.setAttribute('cy', p.y); } });
      bl.forEach((p, i) => { blooms[i].setAttribute('cx', p.x); blooms[i].setAttribute('cy', p.y); });
    }
    function paint(k) {   // k: 0..1 progress of the spread
      plan.forEach((p, i) => {
        const q = Math.max(0, Math.min(1, (k - p.d) / (1 - p.d) * p.s));
        const e = q * q * (3 - 2 * q), r = p.R * (.15 * q + .85 * e);
        blots[i].pool.setAttribute('r', r); blots[i].body.setAttribute('r', Math.max(0, r - 6));
      });
      bl.forEach((p, i) => { const q = Math.max(0, Math.min(1, (k - p.d) / (1 - p.d))); blooms[i].setAttribute('r', p.R * Math.sqrt(q)); });
      svg.style.opacity = op;
    }
    let kNow = 0, k0 = 0;
    const step = ts => {
      if (!t0) t0 = ts;
      const u = Math.min(1, (ts - t0) / (phase === 'in' ? GROW * (1 - k0) + 1 : FADE));
      if (phase === 'in') { kNow = k0 + (1 - k0) * u; op = op0 + (.78 - op0) * Math.min(1, u * 5); }
      else { op = op0 * (1 - u); if (u === 1) kNow = 0; }
      paint(kNow);
      if (u < 1) raf = requestAnimationFrame(step); else { raf = 0; phase = 'idle'; }
    };
    const start = ph => { phase = ph; t0 = 0; op0 = op; k0 = kNow; if (!raf) raf = requestAnimationFrame(step); };
    const enter = (x, y) => {
      const b = a.getBoundingClientRect();
      if (op < .05) { kNow = 0; layout(x, y, b.width, b.height); }
      if (reduce) { kNow = 1; op = .78; paint(1); } else start('in');
    };
    a.addEventListener('pointerenter', e => { const b = a.getBoundingClientRect(); enter(e.clientX - b.left, e.clientY - b.top); });
    a.addEventListener('pointerleave', () => { if (reduce) { op = 0; kNow = 0; paint(0); } else start('out'); });
    a.addEventListener('focus', () => enter(10, a.getBoundingClientRect().height / 2));
    a.addEventListener('blur', () => start('out'));
    paint(0);
  });


  // ---------- Living 3D shape in the Research figure ----------
  const fig = document.querySelector('.surface-fig');
  let shapeMode = 'wire', bW = 0, bH = 0, blobDirty = true, cx2 = null, cv = null;
  if (fig) {
    cv = document.createElement('canvas'); cv.className = 'shape-canvas'; cv.setAttribute('aria-hidden', 'true');
    fig.prepend(cv); fig.classList.add('alive'); cx2 = cv.getContext('2d');
  }
  function sizeBlob() {
    if (!cv) return;
    const d = Math.min(devicePixelRatio || 1, 2);
    bW = cv.clientWidth; bH = cv.clientHeight;
    cv.width = Math.round(bW * d); cv.height = Math.round(bH * d); cx2.setTransform(d, 0, 0, d, 0, 0);
  }
  const NU = 32, NV = 60;
  const DIRS = [[.62, .55, .56], [-.48, .80, -.36], [.15, -.45, .88], [-.85, -.2, .48]].map(d => { const n = Math.hypot(...d); return d.map(x => x / n); });
  const bR = (u, v, t) => {
    const p = [Math.sin(u) * Math.cos(v), Math.cos(u), Math.sin(u) * Math.sin(v)];
    const dp = d => p[0] * d[0] + p[1] * d[1] + p[2] * d[2];
    const s = .8 + .35 * Math.sin(t * .23);   // the shape breathes between calm and lively
    return 1 + s * (.21 * Math.sin(2.0 * dp(DIRS[0]) + t * .8) + .15 * Math.sin(2.7 * dp(DIRS[1]) - t * .6 + 1)
      + .10 * Math.sin(3.4 * dp(DIRS[2]) + t * .5 + 2) + .07 * Math.sin(4.4 * dp(DIRS[3]) - t * .43));
  };
  const LGT = (() => { const l = [-.45, .62, .64], n = Math.hypot(...l); return l.map(x => x / n); })();
  function drawBlob(t) {
    if (shapeMode === 'curve' || !bW) return;
    cx2.clearRect(0, 0, bW, bH);
    const S = Math.min(bW, bH) * .3, ox = bW / 2, oy = bH / 2;
    const ry = t * .3 + .4 * Math.sin(t * .17), rx = .42 + .22 * Math.sin(t * .13), cyr = Math.cos(ry), syr = Math.sin(ry), cxr = Math.cos(rx), sxr = Math.sin(rx);
    const P = [];
    for (let i = 0; i <= NU; i++) {
      const row = [];
      for (let j = 0; j <= NV; j++) {
        const u = i / NU * Math.PI;
        const v = j / NV * Math.PI * 2 + .35 * Math.sin(2 * u + t * .5);   // sliding parametrization
        const r = bR(u, v, t);
        let x = r * Math.sin(u) * Math.cos(v), y = r * Math.cos(u), z = r * Math.sin(u) * Math.sin(v);
        let x1 = x * cyr + z * syr, z1 = -x * syr + z * cyr;
        let y2 = y * cxr - z1 * sxr, z2 = y * sxr + z1 * cxr;
        const k = 4 / (4 - z2);
        row.push([x1, y2, z2, ox + x1 * S * k, oy - y2 * S * k]);
      }
      P.push(row);
    }
    const F = [];
    for (let i = 0; i < NU; i++) for (let j = 0; j < NV; j++) {
      const a = P[i][j], b = P[i + 1][j], c = P[i + 1][j + 1], d = P[i][j + 1];
      const e1 = [c[0] - a[0], c[1] - a[1], c[2] - a[2]], e2 = [d[0] - b[0], d[1] - b[1], d[2] - b[2]];
      let n = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
      const m = (a[0] + b[0] + c[0] + d[0]) / 4, my = (a[1] + b[1] + c[1] + d[1]) / 4, mz = (a[2] + b[2] + c[2] + d[2]) / 4;
      if (n[0] * m + n[1] * my + n[2] * mz < 0) n = n.map(q => -q);
      const nl = Math.hypot(...n) || 1; n = n.map(q => q / nl);
      F.push({ a, b, c, d, i, j, z: mz, n });
    }
    F.sort((p, q) => p.z - q.z);
    const [aL, aC, aH] = acc.a;
    cx2.lineJoin = 'round';
    for (const f of F) {
      const dif = Math.max(0, f.n[0] * LGT[0] + f.n[1] * LGT[1] + f.n[2] * LGT[2]);
      const facing = f.n[2];
      cx2.beginPath(); cx2.moveTo(f.a[3], f.a[4]); cx2.lineTo(f.b[3], f.b[4]); cx2.lineTo(f.c[3], f.c[4]); cx2.lineTo(f.d[3], f.d[4]); cx2.closePath();
      if (shapeMode === 'solid') {
        const spec = Math.pow(Math.max(0, dif), 18) * .12;
        const L = Math.min(.95, .34 + .5 * dif + spec + (aL - .5) * .3), C = aC * (.5 + .7 * (1 - dif));
        const col = `oklch(${L.toFixed(3)} ${C.toFixed(3)} ${aH})`;
        cx2.fillStyle = col; cx2.strokeStyle = col; cx2.lineWidth = .7; cx2.fill(); cx2.stroke();
        cx2.strokeStyle = `oklch(${Math.max(.2, L - .14).toFixed(3)} ${C.toFixed(3)} ${aH} / .55)`; cx2.lineWidth = .6;
        cx2.beginPath();
        if (f.j % 5 === 0) { cx2.moveTo(f.a[3], f.a[4]); cx2.lineTo(f.b[3], f.b[4]); }
        if (f.i % 4 === 0) { cx2.moveTo(f.a[3], f.a[4]); cx2.lineTo(f.d[3], f.d[4]); }
        cx2.stroke();
      } else {
        const L = .975 - .05 * (1 - dif);
        cx2.fillStyle = `oklch(${L.toFixed(3)} .01 75)`; cx2.fill();
        cx2.strokeStyle = facing > 0 ? 'oklch(0.40 0.014 55 / .55)' : 'oklch(0.56 0.012 60 / .35)'; cx2.lineWidth = .6; cx2.stroke();
        if (f.j % 4 === 0 || f.i % 4 === 0) {
          cx2.strokeStyle = ok(acc.a, .9); cx2.lineWidth = 1.1; cx2.beginPath();
          if (f.j % 5 === 0) { cx2.moveTo(f.a[3], f.a[4]); cx2.lineTo(f.b[3], f.b[4]); }
          if (f.i % 4 === 0) { cx2.moveTo(f.a[3], f.a[4]); cx2.lineTo(f.d[3], f.d[4]); }
          cx2.stroke();
        }
      }
    }
    blobDirty = false;
  }

  if (cv) {
    let t = 2, last = 0, visible = true;
    const vis = new IntersectionObserver(es => es.forEach(e => { visible = e.isIntersecting; })); vis.observe(cv);
    const ro = new ResizeObserver(() => { sizeBlob(); drawBlob(t); }); ro.observe(cv);
    sizeBlob(); drawBlob(t);
    if (!reduce) {
      const loop = ts => {
        const dt = last ? Math.min(.05, (ts - last) / 1000) : 0; last = ts;
        if (visible && !document.hidden) { t += dt * .9; drawBlob(t); }
        requestAnimationFrame(loop);
      };
      requestAnimationFrame(loop);
    }
  }

  // ---------- Peaked-mesh background (every page; set on <body>) ----------
  if (document.body.dataset.motionBg === 'mesh') {
    document.body.classList.add('has-motion-bg');
    const bg = document.createElement('canvas'); bg.id = 'motion-bg'; bg.setAttribute('aria-hidden', 'true');
    document.body.prepend(bg);
    const g = bg.getContext('2d');
    let W = 0, H = 0, bgT = 0, bgLast = 0, bgAcc = 0;
    const sizeBg = () => {
      const d = Math.min(devicePixelRatio || 1, 2);
      W = innerWidth; H = innerHeight; bg.width = Math.round(W * d); bg.height = Math.round(H * d); g.setTransform(d, 0, 0, d, 0, 0);
      g.clearRect(0, 0, W, H); mesh(bgT);
    };
    // 16 peaks and wells on crossing orbits, so they drift into each other and merge
    const PEAKS = Array.from({ length: 16 }, (_, i) => {
      const r = k => { const x = Math.sin(i * 12.9898 + k * 78.233) * 43758.5453; return x - Math.floor(x); };
      return { x: -2.6 + 5.2 * r(1), z: .4 + 3.0 * r(2), ax: .8 + 1.2 * r(3), az: .4 + .8 * r(4), wx: .07 + .1 * r(5), wz: .06 + .09 * r(6),
        ph: 6.28 * r(7), amp: (i % 5 === 4 ? -.28 : .3 + .3 * r(8)), w: .17 + .14 * r(9), pw: .15 + .2 * r(10) };
    });
    function meshH(x, z, t) {
      let y = .035 * (Math.sin(2.3 * x + t * .5) + Math.sin(2.7 * z - t * .42));
      for (const p of PEAKS) {
        const cx = p.x + p.ax * Math.sin(t * p.wx + p.ph), cz = p.z + p.az * Math.sin(t * p.wz + p.ph * 1.7);
        const a = p.amp * (.6 + .4 * Math.sin(t * p.pw + p.ph * 2.3));
        const d2 = ((x - cx) ** 2 + (z - cz) ** 2) / (p.w * p.w);
        y += a / ((1 + d2) * (1 + d2));
      }
      return y;
    }
    function mesh(t) {
      const hz = H * .14, dd = 1, ch = .75, zmax = 4.2;
      const f = (H * 1.05 - hz) * dd / ch;
      const xr = Math.max(3, W / 2 * (zmax + dd) / f * 1.05);
      const step = .045, xs = Math.ceil(2 * xr / step), zs = Math.ceil(zmax / .065);
      const pts = [];
      for (let r = 0; r <= zs; r++) {
        const z = r / zs * zmax, row = new Float32Array((xs + 1) * 2), k = f / (z + dd);
        for (let c = 0; c <= xs; c++) {
          const x = -xr + c * step, y = meshH(x, z, t);
          row[2 * c] = W / 2 + x * k; row[2 * c + 1] = hz + (ch - y) * k;
        }
        pts.push(row);
      }
      g.lineWidth = .75;
      for (let r = 0; r <= zs; r++) {
        const z = r / zs * zmax, al = .26 * Math.pow(1 - z / zmax, .9) + .02, row = pts[r];
        g.strokeStyle = ok(bgc.a, (al * bgc.k).toFixed(3)); g.beginPath();
        for (let c = 0; c <= xs; c++) c ? g.lineTo(row[2 * c], row[2 * c + 1]) : g.moveTo(row[0], row[1]);
        if (r < zs) {
          const nx = pts[r + 1];
          for (let c = 0; c <= xs; c++) { g.moveTo(row[2 * c], row[2 * c + 1]); g.lineTo(nx[2 * c], nx[2 * c + 1]); }
        }
        g.stroke();
      }
    }

    addEventListener('resize', sizeBg); sizeBg();
    if (!reduce) {
      const bgLoop = ts => {
        const dt = bgLast ? Math.min(.1, (ts - bgLast) / 1000) : 0; bgLast = ts; bgAcc += dt;
        if (!document.hidden && bgAcc > 1 / 30) { bgT += bgAcc; bgAcc = 0; g.clearRect(0, 0, W, H); mesh(bgT); }
        requestAnimationFrame(bgLoop);
      };
      requestAnimationFrame(bgLoop);
    }
  }
})();
