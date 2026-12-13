// Shared 3D helpers for the Calculus III figures: an oblique projection of space onto the page.
// The x axis points toward the lower left, y to the right, and z up.
window.Space = (() => {
  // Map the box [-E, E]^3 onto a canvas of size w by h, centred
  function scene(w, h, E) {
    const s = Math.min((w / 2 - 26) / (1.5 * E), (h / 2 - 26) / (1.3 * E));
    const ox = w / 2, oy = h / 2;
    const P = (x, y, z) => [ox + s * (y - 0.5 * x), oy - s * (z - 0.3 * x)];
    return { P, s, E };
  }

  function seg(c, sc, a, b, color, width = 1.6, dash = []) {
    const [x1, y1] = sc.P(...a), [x2, y2] = sc.P(...b);
    c.beginPath(); c.moveTo(x1, y1); c.lineTo(x2, y2);
    c.strokeStyle = color; c.lineWidth = width; c.setLineDash(dash); c.stroke(); c.setLineDash([]);
  }

  // A line with an arrowhead at b, and an optional label beyond the head
  function arrow(c, sc, a, b, color, label, width = 2.2) {
    seg(c, sc, a, b, color, width);
    const [x1, y1] = sc.P(...a), [x2, y2] = sc.P(...b);
    const ang = Math.atan2(y2 - y1, x2 - x1), L = 9;
    c.beginPath(); c.moveTo(x2, y2);
    c.lineTo(x2 - L * Math.cos(ang - 0.4), y2 - L * Math.sin(ang - 0.4));
    c.lineTo(x2 - L * Math.cos(ang + 0.4), y2 - L * Math.sin(ang + 0.4));
    c.closePath(); c.fillStyle = color; c.fill();
    if (label) { c.font = "italic 13px 'IBM Plex Sans', sans-serif"; c.fillStyle = color; c.textAlign = "left"; c.fillText(label, x2 + 6, y2 - 6); }
  }

  // Coordinate axes through the origin, with x, y, z labels at their ends
  function axes(c, sc, ink) {
    const E = sc.E, col = ink || "rgba(0,0,0,0.45)";
    seg(c, sc, [-E, 0, 0], [E, 0, 0], col, 1.1);
    seg(c, sc, [0, -E, 0], [0, E, 0], col, 1.1);
    seg(c, sc, [0, 0, -E], [0, 0, E], col, 1.1);
    c.font = "italic 14px 'IBM Plex Sans', sans-serif"; c.fillStyle = col; c.textAlign = "left";
    const put = (p, t) => { const [X, Y] = sc.P(...p); c.fillText(t, X + 5, Y - 5); };
    put([E, 0, 0], "x"); put([0, E, 0], "y"); put([0, 0, E], "z");
  }

  function dot(c, sc, p, r, fill, ring) {
    const [X, Y] = sc.P(...p);
    c.beginPath(); c.arc(X, Y, r, 0, 7); c.fillStyle = fill; c.fill();
    c.lineWidth = 2; c.strokeStyle = ring || "#fbf8f3"; c.stroke();
  }

  // Points on a circle of radius r, in the plane through centre spanned by directions u and v
  function circle(centre, r, u, v, n = 160) {
    return Array.from({ length: n + 1 }, (_, i) => {
      const t = 2 * Math.PI * i / n;
      return [0, 1, 2].map(k => centre[k] + r * (Math.cos(t) * u[k] + Math.sin(t) * v[k]));
    });
  }

  function polyline(c, sc, pts, color, width = 1.6, dash = []) {
    c.beginPath();
    pts.forEach((p, i) => { const [X, Y] = sc.P(...p); i ? c.lineTo(X, Y) : c.moveTo(X, Y); });
    c.strokeStyle = color; c.lineWidth = width; c.setLineDash(dash); c.stroke(); c.setLineDash([]);
  }

  return { scene, seg, arrow, axes, dot, circle, polyline };
})();
