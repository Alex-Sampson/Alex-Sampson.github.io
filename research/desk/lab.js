import { square, area, path, delays, limit, samples } from './math.js';
import { phasePlot, squarePlot, delayPlot } from './figures.js';
import { transport } from './player.js';
import { project } from './project.js';

const number = x => Math.abs(x) < 1e-14 ? '0' : Math.abs(x) < .0001 ? x.toExponential(7) : x.toFixed(8);
const direction = s => s.reverse ? 'Reverse' : 'Forward';
const checked = flag => flag ? 'checked' : '';
const toggle = (key,label,s) => `<label><input type="checkbox" name="${key}" ${checked(s[key])}> ${label}</label>`;
function select(key, label, values, s, suffix = '') {
  const items = values.map(value =>
    `<option value="${value}" ${value === s[key] ? 'selected' : ''}>${value}${suffix}</option>`);
  return `<label>${label}<select id="${key}" name="${key}">${items.join('')}</select></label>`;
}
const descriptions = {
  square: 'Keep the shape fixed. Change the subdivision on one pair of opposite edges at a time.',
  phase: 'Shift the starting sample or reverse the traversal. Compare signed area before and after each change.',
  delay: 'Compare two coefficient paths with equal and opposite lags against the same unit circle.'
};

function controls(id,s) {
  if (id === 'square') return `
    ${select('n','Resolution n',[4,8,16,32,64],s)}
    ${toggle('reverse','Reverse cycle',s)}
    ${toggle('exact','Exact edges (analytical)',s)}
    ${toggle('repeat','Repeat n⁴ times',s)}`;
  if (id === 'phase') return select('phase','Starting index',Array.from({length:samples},(_,i)=>i),s) +
    toggle('reverse','Reverse traversal',s) + toggle('eight','Figure eight',s);
  return select('degrees','Delay magnitude δ',Array.from({length:37},(_,i)=>5*i),s,'°');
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
  delay: '<p>Sample (cos t, sin(t − δ)) at 64 uniform times over one period. Compare to δ = 0. RMSE uses squared Euclidean distance per frame. Apply the same metric to cyclic differences pᵢ₊₁ − pᵢ, including the closing step, without dividing by the time step. The area gap is |A(δ) − A(0)|.</p>'
};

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
    <details class="method"><summary>Mathematics & conventions</summary>${areaFormula}
    <p>Use the signed polygon area with the final point joined to the first. Counterclockwise is positive. Values below 10⁻¹⁴ display as zero.</p>${method[id]}</details>`;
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
    const points = path(s);
    const parameters = `${s.eight?'Figure eight (cos t, sin 2t)':'Circle (cos t, sin t)'} · ${samples} uniform samples · start index ${s.phase} · ${direction(s)}.`;
    const readings = [['Start x',number(points[0][0])],['Start y',number(points[0][1])],['Signed area',number(area(points))]];
    const interpretation = s.eight ? 'The lobes cancel. Zero signed area alone cannot establish that a path is stationary or retraced.' :
      'A cyclic shift preserves area. Reversal changes its sign. The polygon approximates the unit circle.';
    return {parameters,readings,interpretation,plot:phasePlot(points,true),
      caption: 'Coefficient path · The red point marks the start. Gold traces the traversal.'};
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

export function updateLab(id,s) {
  const {parameters,readings,interpretation,plot,caption} = experiment(id,s);
  document.querySelector('#plot').innerHTML = plot;
  document.querySelector('#caption').textContent = caption;
  const compare = id === 'delay';
  const data = compare ? `<table><thead><tr><th>Metric</th><th>+${s.degrees}°</th><th>−${s.degrees}°</th></tr></thead>
    <tbody>${readings.map(([k,a,b])=>`<tr><th scope="row">${k}</th><td>${a}</td><td>${b}</td></tr>`).join('')}</tbody></table>` :
    `<dl>${readings.map(([k,v])=>`<div><dt>${k}</dt><dd>${v}</dd></div>`).join('')}</dl>`;
  document.querySelector('.results').innerHTML = data + '<p>'+interpretation+'</p>';
  return { lab:id, settings:{...s}, parameters,
    result:(compare?'In +δ / −δ order. ':'') + readings.map(([k,...v])=>k+' = '+v.join(' / ')).join('. ') + '. ' + interpretation };
}
