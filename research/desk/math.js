// Coefficient paths use one period, with the closing edge implicit.
export const samples = 64;
export const limit = 1 / (4 * Math.E ** 2);

export function area(path) {
  // Translate to the first vertex before taking determinants. The square
  // loop's width can be orders of magnitude smaller than its coordinates.
  const [a, b] = path[0];
  return path.reduce((sum, [x, y], i) => {
    const [u, v] = path[(i + 1) % path.length];
    return sum + (x - a) * (v - b) - (y - b) * (u - a);
  }, 0) / 2;
}

export function probe(n) {
  let sum = 0;
  for (let j = 0; j < n; j++) {
    const x = -1 + (2 * j + 1) / n;
    sum += Math.exp(-(1 + x * x) / 2);
  }
  return 4 * sum / n;
}

export function square({ n, reverse, exact, repeat }) {
  const q = probe(n), r = probe(2 * n);
  const steps = [[n,n], [2*n,n], [2*n,2*n], [n,2*n]];
  if (reverse) steps.push(...steps.splice(1).reverse());
  // Exact integration is invariant under subdivision. Use its analytical
  // area directly, without approximating the common coordinate.
  const loop = steps.map(([a,b]) => [a === n ? q : r, b === n ? q : r]);
  const single = exact ? 0 : area(loop);
  const count = repeat ? n ** 4 : 1;
  return { q, r, steps, single, count, total: single * count };
}

export function path({ phase = 0, reverse = false, eight = false, delay = 0 } = {}) {
  return Array.from({ length: samples }, (_, i) => {
    const t = 2 * Math.PI * (phase + (reverse ? -i : i)) / samples;
    return [Math.cos(t), Math.sin((eight ? 2 : 1) * t - delay * Math.PI / 180)];
  });
}

export function differences(points) {
  return points.map(([x, y], i) => {
    const [u, v] = points[(i + 1) % points.length];
    return [u - x, v - y];
  });
}

// Root mean squared Euclidean distance per frame, including the cyclic seam.
export function rmse(a, b) {
  return Math.sqrt(a.reduce((s, [x,y], i) =>
    s + (x - b[i][0]) ** 2 + (y - b[i][1]) ** 2, 0) / a.length);
}

export function delays(degrees) {
  const ref = path();
  return [degrees, -degrees].map(delay => {
    const points = path({ delay });
    return {
      points, delay, frame: rmse(points, ref),
      difference: rmse(differences(points), differences(ref)),
      gap: Math.abs(area(points) - area(ref)), signed: area(points)
    };
  });
}
