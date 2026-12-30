// Coefficient paths use one period, with the closing edge implicit.
export const samples = 64;
export const limit = 1 / (4 * Math.E ** 2);

// Planar only.
export function area(path) {
  // Translate to the first vertex before taking determinants. The square
  // loop's width can be orders of magnitude smaller than its coordinates.
  if (path.some(p => p.length !== 2)) throw new Error('Signed area needs points in the plane.');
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
  // Any dimension. The last difference closes the polygon.
  return points.map((p, i) => p.map((x, k) => points[(i + 1) % points.length][k] - x));
}

// Root mean squared Euclidean distance per frame, including the cyclic seam.
// Points may have any dimension if both paths agree.
export function rmse(a, b) {
  return Math.sqrt(a.reduce((s, p, i) =>
    p.reduce((t, x, k) => t + (x - b[i][k]) ** 2, s), 0) / a.length);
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

// Truncated signature of a closed polygon, as levels 0..depth of flat tensors
// in word order. Each edge v contributes the tensor exponential of v.
export function signature(points, depth) {
  const d = points[0].length;
  const levels = Array.from({ length: depth + 1 }, (_, n) => new Array(d ** n).fill(0));
  levels[0][0] = 1;
  for (const v of differences(points)) {
    const powers = [[1]];
    for (let k = 1; k <= depth; k++) {
      powers.push(powers[k-1].flatMap(a => v.map(x => a * x / k)));
    }
    // Work down from the top level so lower levels still hold the old values.
    for (let n = depth; n > 0; n--) {
      levels[n] = levels[n].map((_, word) => {
        let sum = 0;
        for (let k = 0; k <= n; k++) {
          const tail = d ** k;
          sum += levels[n-k][Math.floor(word / tail)] * powers[k][word % tail];
        }
        return sum;
      });
    }
  }
  return levels;
}

// Rounding error is near 1e-14 here. The smallest nonzero gap among the lab's
// settings is far above this threshold. See the tests.
export const tolerance = 1e-9;

export function signatureDistance(a, b, depth) {
  const other = signature(b, depth);
  return Math.sqrt(signature(a, depth).reduce((sum, level, n) =>
    level.reduce((s, x, i) => s + (x - other[n][i]) ** 2, sum), 0));
}

// Compare lags ±δ with the synchronized reference. The cross-area is the signed
// area of (y₀, y_δ), an antisymmetric level-two term of the joint path. Computing
// it takes paired samples. It is one way to read off the sign, not the only one:
// within this known family the delayed samples alone already determine δ.
export function lags({ degrees, start, depth }) {
  const ref = path({ phase: start });
  // Equal distances to the reference do not mean equal signatures, so compare
  // the two delayed paths directly as well.
  const between = signatureDistance(path({ phase: start, delay: degrees }), path({ phase: start, delay: -degrees }), depth);
  return [degrees, -degrees].map(delay => {
    const delayed = path({ phase: start, delay });
    const points = ref.map(([, y], i) => [y, delayed[i][1]]);
    const cross = area(points), signed = area(delayed);
    return {
      points, delay, cross, signed, between,
      distance: signatureDistance(delayed, ref, depth),
      // Area is A₀ cos δ and cross-area is A₀ sin δ on this grid. The result is the
      // principal angle in degrees, so δ is known only modulo 360°.
      recovered: Math.atan2(cross, signed) * 180 / Math.PI
    };
  });
}
