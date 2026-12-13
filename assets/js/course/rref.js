// Gauss–Jordan row reduction in exact fractions, recorded one operation at a time.
// Load after lesson.js. RREF.stepper({ prefix, systems, mode }) drives the elements
//   #<prefix>-sys (buttons with data-sys), -back, -next, -reset, -op, -matrix, -note.
// mode "solve": each system is [A | b]; the verdict says none / unique / infinitely many.
// mode "inverse": each system is [A | I]; the verdict reads off A^{-1} or says A is singular.
window.RREF = (() => {
  const { $, rich } = window.Lesson;
  const K = tex => (window.katex ? katex.renderToString(tex, { throwOnError: false }) : tex);
  const gcd = (a, b) => { a = Math.abs(a); b = Math.abs(b); while (b) [a, b] = [b, a % b]; return a || 1; };
  const Q = (n, d = 1) => { if (d < 0) { n = -n; d = -d; } const g = gcd(n, d); return { n: n / g, d: d / g }; };
  const add = (a, b) => Q(a.n * b.d + b.n * a.d, a.d * b.d), mul = (a, b) => Q(a.n * b.n, a.d * b.d), div = (a, b) => Q(a.n * b.d, a.d * b.n);
  const neg = a => Q(-a.n, a.d), zero = a => a.n === 0, one = a => a.n === a.d;
  const qt = a => (a.d === 1 ? `${a.n}` : `${a.n < 0 ? "-" : ""}\\tfrac{${Math.abs(a.n)}}{${a.d}}`);
  const mag = a => Q(Math.abs(a.n), a.d);
  const names = ["x", "y", "z", "w"];

  function record(rows, split) {
    let M = rows.map(r => r.map(v => Q(v)));
    const m = M.length, steps = [{ M, op: "\\text{augmented matrix}", hot: -1, piv: [] }], pivots = [];
    const push = (op, hot) => steps.push({ M: M.map(r => r.slice()), op, hot, piv: pivots.slice() });
    let r = 0;
    for (let col = 0; col < split && r < m; col++) {
      const p = M.findIndex((row, i) => i >= r && !zero(row[col]));
      if (p < 0) continue;
      if (p !== r) { [M[p], M[r]] = [M[r], M[p]]; push(`R_${r + 1} \\leftrightarrow R_${p + 1}`, r); }
      const pv = M[r][col];
      pivots.push([r, col]);
      if (!one(pv)) { M[r] = M[r].map(v => div(v, pv)); push(`${qt(div(Q(1), pv))}\\,R_${r + 1} \\to R_${r + 1}`, r); }
      for (let i = 0; i < m; i++) {
        if (i === r || zero(M[i][col])) continue;
        const f = M[i][col];
        M[i] = M[i].map((v, j) => add(v, neg(mul(f, M[r][j]))));
        push(`R_${i + 1} ${f.n > 0 ? "-" : "+"} ${one(mag(f)) ? "" : qt(mag(f))}R_${r + 1} \\to R_${i + 1}`, i);
      }
      r++;
    }
    return { steps, M, pivots };
  }

  function verdictSolve(M, pivots, n) {
    const bad = M.findIndex(row => row.slice(0, n).every(zero) && !zero(row[n]));
    if (bad >= 0) return `row ${bad + 1} reads \\(0 = ${qt(M[bad][n])}\\): no solution`;
    if (pivots.length === n) return "unique solution: \\(" + names.slice(0, n).map((v, i) => `${v} = ${qt(M[i][n])}`).join(",\\ ") + "\\)";
    const free = [...Array(n).keys()].filter(j => !pivots.some(p => p[1] === j)).map(j => names[j]);
    return `no pivot in the column of \\(${free.join(", ")}\\): free, so infinitely many solutions`;
  }
  function verdictInverse(M, pivots, n) {
    if (pivots.length === n) return "the left block is \\(I\\), so the right block is \\(A^{-1}\\)";
    return "a row of zeros appeared on the left, so \\(A\\) cannot be reduced to \\(I\\): \\(A\\) is not invertible";
  }

  function stepper({ prefix, systems, mode = "solve", start }) {
    const el = s => $(`${prefix}-${s}`);
    let steps = [], k = 0, split = 0;
    const draw = () => {
      const { M, op, hot, piv, verdict } = steps[k];
      el("op").innerHTML = `<span class="rref-count">${k} / ${steps.length - 1}</span> ${K(op)}`;
      el("matrix").innerHTML = "<table>" + M.map((row, i) => "<tr" + (i === hot ? ' class="hot"' : "") + ">" + row.map((v, j) =>
        `<td class="${j === split ? "rhs" : ""}${piv.some(p => p[0] === i && p[1] === j) ? " piv" : ""}">${K(qt(v))}</td>`).join("") + "</tr>").join("") + "</table>";
      rich(el("note"), verdict || (k === 0 ? "press Next step to begin" : "row operations do not change the solutions"));
      el("back").disabled = k === 0; el("next").disabled = k === steps.length - 1;
    };
    const choose = name => {
      const rows = systems[name];
      split = mode === "inverse" ? rows.length : rows[0].length - 1;
      const rec = record(rows, split);
      rec.steps.push({ M: rec.M.map(r => r.slice()), op: mode === "inverse" ? "\\text{fully reduced}" : "\\text{reduced row-echelon form}", hot: -1, piv: rec.pivots.slice(),
        verdict: (mode === "inverse" ? verdictInverse : verdictSolve)(rec.M, rec.pivots, split) });
      steps = rec.steps; k = 0;
      el("sys").querySelectorAll("button").forEach(b => b.setAttribute("aria-pressed", b.dataset.sys === name));
      draw();
    };
    el("sys").addEventListener("click", e => { const b = e.target.closest("button[data-sys]"); if (b) choose(b.dataset.sys); });
    el("next").addEventListener("click", () => { if (k < steps.length - 1) { k++; draw(); } });
    el("back").addEventListener("click", () => { if (k > 0) { k--; draw(); } });
    el("reset").addEventListener("click", () => { k = 0; draw(); });
    const go = () => (window.katex ? choose(start || Object.keys(systems)[0]) : setTimeout(go, 50));
    go();
  }
  return { stepper };
})();
