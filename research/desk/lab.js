import { square, area, path, delays, lags, limit, samples, tolerance } from './math.js';
import { phasePlot, squarePlot, delayPlot } from './figures.js';
import { transport } from './player.js';
import { project } from './project.js';
import { papers } from './catalog.js';

const number = x => Math.abs(x) < 1e-14 ? '0' : Math.abs(x) < .0001 ? x.toExponential(7) : x.toFixed(8);
const direction = s => s.reverse ? 'Reverse' : 'Forward';
const checked = flag => flag ? 'checked' : '';
const toggle = (key,label,s) => `<label><input type="checkbox" name="${key}" ${checked(s[key])}> ${label}</label>`;
function select(key, label, values, s, suffix = '') {
  // Show a stored value the list lacks, so the control always matches the result.
  if (!values.includes(s[key])) values = [...values,s[key]].sort((a,b) => a-b);
  const items = values.map(value =>
    `<option value="${value}" ${value === s[key] ? 'selected' : ''}>${value}${suffix}</option>`);
  return `<label>${label}<select id="${key}" name="${key}">${items.join('')}</select></label>`;
}
const descriptions = {
  square: 'Keep the shape fixed. Change the subdivision on one pair of opposite edges at a time.',
  phase: 'Shift the starting sample or reverse the traversal. Compare signed area before and after each change.',
  delay: 'Compare two coefficient paths with equal and opposite lags against the same unit circle.',
  lag: 'Opposite lags tie on the baseline scores. Compare truncated signatures of the two paths, then pair each path with the reference.'
};

function controls(id,s) {
  if (id === 'square') return `
    ${select('n','Resolution n',[4,8,16,32,64],s)}
    ${toggle('reverse','Reverse cycle',s)}
    ${toggle('exact','Exact edges (analytical)',s)}
    ${toggle('repeat','Repeat n⁴ times',s)}`;
  if (id === 'phase') return select('phase','Starting index',Array.from({length:samples},(_,i)=>i),s) +
    toggle('reverse','Reverse traversal',s) + toggle('eight','Figure eight',s);
  const degrees = select('degrees','Delay magnitude δ',Array.from({length:37},(_,i)=>5*i),s,'°');
  return id === 'delay' ? degrees : degrees +
    select('start','Starting index',Array.from({length:samples},(_,i)=>i),s) +
    select('depth','Signature depth m',[2,3,4],s);
}

const areaFormula = `<math display="block" aria-label="Signed area equals one half the sum of successive determinants">
  <mi>A</mi><mo>=</mo><mfrac><mn>1</mn><mn>2</mn></mfrac>
  <munder><mo>∑</mo><mi>i</mi></munder><mi>det</mi><mo>(</mo><msub><mi>p</mi><mi>i</mi></msub><mo>,</mo>
  <msub><mi>p</mi><mrow><mi>i</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>)</mo></math>`;
const method = {
  square: `<p>For [−1, 1]², put mass ℓ at each edge midpoint and its unoriented unit tangent. Use the kernel exp(−‖x − y‖²/2)(u · v)². Horizontal and vertical probes at the origin give (q<sub>a</sub>, q<sub>b</sub>). Relabeling preserves the sum. Subdivision can change it.</p>
    <math display="block" aria-label="Midpoint probe sum">
      <msub><mi>q</mi><mi>n</mi></msub><mo>=</mo><mfrac><mn>4</mn><mi>n</mi></mfrac>
      <munderover><mo>∑</mo><mrow><mi>j</mi><mo>=</mo><mn>0</mn></mrow><mrow><mi>n</mi><mo>−</mo><mn>1</mn></mrow></munderover>
      <msup><mi>e</mi><mrow><mo>−</mo><mfrac><mrow><mn>1</mn><mo>+</mo><msubsup><mi>x</mi><mi>j</mi><mn>2</mn></msubsup></mrow><mn>2</mn></mfrac></mrow></msup>
    </math>
    <p>Here x<sub>j</sub> = −1 + (2j + 1)/n. The forward area is (q<sub>n</sub> − q<sub>2n</sub>)². Add closed-loop areas to repeat the cycle. The predicted forward limit for n⁴ loops is 1/(4e²) ≈ ${number(limit)}. This is a worst case. Exact integration gives a constant path analytically.</p>`,
  phase: '<p>Use (cos t, sin t) or (cos t, sin 2t) at 64 equally spaced points on [0, 2π). A cyclic shift changes only the starting index. The signed area of the sampled circle is 32 sin(2π/64), slightly below π.</p>',
  delay: '<p>Sample (cos t, sin(t − δ)) at 64 uniform times over one period. Compare to δ = 0. RMSE uses squared Euclidean distance per frame. Apply the same metric to cyclic differences pᵢ₊₁ − pᵢ, including the closing step, without dividing by the time step. The area gap is |A(δ) − A(0)|. Both RMSE values compare samples with the same index, so they assume the two paths are synchronized. The difference RMSE also shrinks as the sampling gets finer.</p>',
  lag: `<p>Everything here concerns one example, X<sub>δ</sub>(t) = (cos t, sin(t − δ)) at 64 uniform samples, joined into a closed polygon. The distance is the Euclidean norm over tensor levels 1 to m. Values within 10⁻⁹ count as equal.</p>
    <p><strong>Two different questions.</strong> The two lags can be equally far from the reference and still have different signatures. The table reports the distances to the reference and the distance between the two signatures separately.</p>
    <p><strong>Equal distances at index 0.</strong> Reverse X<sub>δ</sub> in time and change the sign of the second coordinate, (x, y) → (x, −y). For these samples this gives X<sub>−δ</sub> and returns X<sub>0</sub> to itself. Both steps preserve the norm on every level, so the distances agree at every depth. The half-turn X(t + π) = −X(t) extends this to indices 16, 32 and 48. Other starts are not covered.</p>
    <p><strong>What each level sees.</strong> For a closed path, level one vanishes and level two holds only the signed area, A cos δ here, which is the same for ±δ. For these closed polygons, whose enclosed area is centered at the origin, level three is fixed by the signed area a and the starting point p = (x₀, y₀). For example, its xyy entry is a y₀ and its xxy entry is −a x₀. This is an identity for this centered family, not for closed paths in general. For distinct opposite lags it separates ±δ unless cos δ = 0 or both paths start at the same point, which happens at indices 16 and 48. Level three therefore depends on where sampling begins. Which lag looks closer can also switch between depths. At 135° and index 8 it does so between depths 3 and 4.</p>
    <p><strong>Lag 90°.</strong> The two paths are different line segments, each traced out and back. Their closed signatures are both trivial, at every depth and every start.</p>
    <p><strong>Paired cross-area.</strong> This is the signed area of (sin t, sin(t − δ)). On this grid it equals 32 sin(2π/64) sin δ, and the signed area of X<sub>δ</sub> equals 32 sin(2π/64) cos δ. The angle of the point (cos δ, sin δ) returns the lag as a principal value in (−180°, 180°], so lags that differ by 360° are the same and ±180° is shown as 180°.</p>
    <p>Computing the cross-area takes synchronized samples of both paths. It is not the only way to find the sign. In this known family the delayed heights alone determine δ modulo 360°. They are −sin δ at phase 0 and cos δ at phase π/2, which are sample indices 0 and 16. The height at phase 0 alone gives only the sign, for lags strictly between 0° and 180°. For example, 30° and 150° give the same height.</p>
    <p><strong>Limits.</strong> This is a computation for one noise-free family. The values belong to 64 uniform samples. The factor 32 sin(2π/64) is about 0.16% below π, and other sampling would change it. It does not show that signatures or cross-area distinguish the order of deformations in general. Noise, unknown alignment, other sampling and varifold frames are untested.</p>`
};

// Pass only the controls. path() also takes a delay, which this lab has no control for.
export const phasePath = ({phase,reverse,eight}) => path({phase,reverse,eight});

export function labView(id,s) {
  const entries = Object.entries(project.experiments);
  return `<div class="switches">${entries.map(([key,x],i)=>`<a href="#lab/${key}" ${id===key?'aria-current="page"':''}>0${i+1} · ${x.title}</a>`).join('')}</div>
    <div class="lab">
      <section><h1>${project.experiments[id].title}</h1><p>${descriptions[id]}</p>
        <div id="settings">${controls(id,s)}</div>
        <div class="actions"><button class="quiet" id="reset">Reset controls</button></div>
      </section>
      <figure><div id="plot"></div>${transport(project.experiments[id].title)}<figcaption id="caption"></figcaption></figure>
    </div>
    <div class="results" aria-live="polite" aria-atomic="true"></div>
    <div class="actions"><button class="primary" id="capture">Add to narrative</button>
      <span id="saved" role="status"></span></div>
    <p class="related">Related reading ${project.related[id].map(key => {
      const p = papers.find(p => p.id === key);
      return `<a href="#reading/${key}">${p.authors}</a>`;
    }).join(' · ')}</p>
    <details class="method"><summary>Mathematics & conventions</summary>${areaFormula}
    <p>Use the signed polygon area with the final point joined to the first. Counterclockwise is positive. Magnitudes below ${id==='lag' ? '10⁻⁹' : '10⁻¹⁴'} display as zero.</p>${method[id]}</details>`;
}

function experiment(id,s) {
  if (id === 'square') {
    const {steps,q,r,count,single,total} = square(s);
    const step = s.step;
    const mesh = steps[step%4];
    const parameters = `n = ${s.n} · ${direction(s)} · ${s.exact?'Exact edges (analytical)':'Midpoint quadrature'} · ${count.toLocaleString('en-US')} ${count===1?'loop':'loops'}. Inspect mesh ${step+1} of 5. Mesh cycle ${[...steps,steps[0]].map(pair=>'('+pair.join(', ')+')').join(' → ')}.`;
    const readings = [['Area per loop',number(single)],['Loops',count.toLocaleString('en-US')],['Total signed area',number(total)]];
    const caption = s.exact ? 'Exact edges · Both probe values stay fixed.' :
      `Midpoints · qₙ ≈ ${number(q)}, q₂ₙ ≈ ${number(r)}. The red point marks the selected mesh.`;
    const interpretation = s.exact ? 'The integral over each side is independent of its partition. The projected loop collapses to a point.' :
      `The square never moves. Changing midpoint samples alone produces ${s.reverse?'negative':'positive'} area. ${s.repeat?'Repeating n⁴ times offsets the decay of a single loop.':'Double n to see how quickly one loop shrinks.'}`;
    return {parameters,readings,caption,interpretation,plot:squarePlot(mesh,step,s.reverse,s.exact)};
  }
  if (id === 'phase') {
    const points = phasePath(s);
    const parameters = `${s.eight?'Figure eight (cos t, sin 2t)':'Circle (cos t, sin t)'} · ${samples} uniform samples · start index ${s.phase} · ${direction(s)}.`;
    const readings = [['Start x',number(points[0][0])],['Start y',number(points[0][1])],['Signed area',number(area(points))]];
    const interpretation = s.eight ? 'The lobes cancel. Zero signed area alone cannot establish that a path is stationary or retraced.' :
      'A cyclic shift preserves area. Reversal changes its sign. The polygon approximates the unit circle.';
    return {parameters,readings,interpretation,plot:phasePlot(points,true),
      caption: 'Coefficient path · The red point marks the start. Gold traces the traversal.'};
  }
  if (id === 'lag') {
    const rows = lags(s);
    const [a,b] = rows;
    const close = x => Math.abs(x) < tolerance;
    const show = x => close(x) ? '0' : number(x);
    const readings = [
      [`Distance to zero lag, levels 1–${s.depth}`,...rows.map(r=>show(r.distance))],
      [`Distance between the two signatures, levels 1–${s.depth}`,show(a.between)],
      ['Signed area',...rows.map(r=>show(r.signed))],
      ['Paired cross-area',...rows.map(r=>show(r.cross))],
      // ±180° describe the same lag.
      ['Lag from the two areas',...rows.map(r=>(close(Math.abs(r.recovered)-180) ? 180 : Math.round(r.recovered*100)/100 || 0)+'°')]
    ];
    const tied = close(a.distance-b.distance);
    const same = close(a.between);
    const signatures = s.degrees === 90 ?
      'At 90° the paths are different lines, each traced out and back, so both closed signatures are trivial. Signature distances cannot separate them at any depth or start.' :
      same ? `The two signatures agree through level ${s.depth} from this start, within the 10⁻⁹ tolerance, although the paths differ. ` +
        (s.depth === 2 ? 'Level two sees only the signed area, which is the same for both lags.' : 'Opposite lags start at the same point at indices 16 and 48, and level three then agrees too.') :
      tied ? `The two signatures differ, but both are equally far from the zero-lag path. Equal distances to a reference do not mean equal signatures.` :
        `The two signatures differ, and ${a.distance<b.distance?'+':'−'}δ is closer to zero lag from this start. Which lag is closer can change with the starting index and the depth, so closeness to the reference is no general rule for the sign of the lag.`;
    const interpretation = s.degrees === 0 ? 'Both paths equal the zero-lag path. Choose an interior angle to compare distinct paths.' :
      s.degrees === 180 ? 'Lags of +180° and −180° give the same path, which differs from the zero-lag path. Choose an interior angle to compare distinct paths.' :
      signatures + ' In this example the paired cross-area has opposite signs for the two lags at every starting index. It uses synchronized samples of both paths.';
    return {parameters:`(cos t, sin(t − δ)) · ${samples} uniform samples, no noise · δ = ±${s.degrees}° vs 0° · start index ${s.start} · signature levels 1–${s.depth} · closed polygons · equality tolerance 1e-9.`,
      readings,interpretation,plot:delayPlot(rows,true,true),
      caption:'Horizontal is the reference height sin t. Vertical is the delayed height sin(t − δ). ' + (s.degrees%180 === 0 ?
        'At this lag the two paths coincide, so the plots are identical. Plotted height against height, they collapse to a line with no turning direction, although the paths themselves enclose area.' : 'Opposite lags turn in opposite directions.')};
  }
  const rows = delays(s.degrees);
  const parameters = `(cos t, sin(t − δ)) · ${samples} uniform samples · δ = ±${s.degrees}° vs 0° · cyclic, unscaled differences.`;
  const readings = [['Frame RMSE','frame'],['Difference RMSE','difference'],['Absolute area gap','gap'],['Signed area','signed']]
    .map(([label,key]) => [label,...rows.map(r=>number(r[key]))]);
  const interpretation = s.degrees%180 === 0 ? 'The two paths coincide at this delay. Choose an interior angle to test distinct paths.' :
    'All three comparisons tie for opposite delays, even though the paths differ at corresponding times. These scores cannot identify the sign of the lag.';
  return {parameters,readings,interpretation,plot:delayPlot(rows,true),
    caption:'Coefficient paths · The gold points move in sync. Dashed circles show zero delay.'};
}

// Only the square's exact integration is analytical. Other labs may carry a
// stored field called exact, which says nothing about their results.
export const evidence = (id,s) => id === 'square' && s.exact === true ? 'Established result' : 'Numerical evidence';

// The text recorded with an observation, computed without the page.
export function record(id,s) {
  const {parameters,readings,interpretation} = experiment(id,s);
  const compare = id === 'delay' || id === 'lag';
  return { lab:id, settings:{...s}, parameters,
    result:(compare?'In +δ / −δ order. ':'') + readings.map(([k,...v])=>k+' = '+v.join(' / ')).join('. ') + '. ' + interpretation };
}

export function updateLab(id,s) {
  const {readings,interpretation,plot,caption} = experiment(id,s);
  document.querySelector('#plot').innerHTML = plot;
  document.querySelector('#caption').textContent = caption;
  const compare = id === 'delay' || id === 'lag';
  const data = compare ? `<table><thead><tr><th>Metric</th><th>+${s.degrees}°</th><th>−${s.degrees}°</th></tr></thead>
    <tbody>${readings.map(([k,...v])=>`<tr><th scope="row">${k}</th>${v.length===1?`<td colspan="2" class="shared">${v[0]}</td>`:v.map(x=>`<td>${x}</td>`).join('')}</tr>`).join('')}</tbody></table>` :
    `<dl>${readings.map(([k,v])=>`<div><dt>${k}</dt><dd>${v}</dd></div>`).join('')}</dl>`;
  document.querySelector('.results').innerHTML = data + '<p>'+interpretation+'</p>';
  return record(id,s);
}
