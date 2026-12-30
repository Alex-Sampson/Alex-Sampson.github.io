// SVG coordinates grow down the page. All data plots reflect the y axis.
const round = n => n.toFixed(2);
function curve(points, attrs = '') {
  return '<path d="M' + points.map(p => p.map(round).join(',')).join('L') + 'Z" ' + attrs + '/>';
}
const dot = (x,y,r=3,color='currentColor') =>
  `<circle cx="${x}" cy="${y}" r="${r}" fill="${color}" stroke="none"/>`;
const label = (x,y,s) => `<text x="${x}" y="${y}">${s}</text>`;
function svg(w,h,description,body) {
  return `<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="${description}" fill="none" stroke="currentColor" stroke-linejoin="round">${body}</svg>`;
}

// Illustrative family of closed curves. The moving section and the static
// contours use the same parameterization, independent of the lab measurements.
function curvePoint(t, angle) {
  const cycle = 2 * Math.PI * t;
  const radius = 1 + .22 * Math.cos(3 * angle - 5 * t) + .11 * Math.sin(2 * angle + cycle);
  return [
    144 + 660 * t + 109 * radius * Math.cos(angle) + 32 * Math.sin(angle),
    222 - 41 * t + 26 * Math.sin(cycle) + 126 * radius * Math.sin(angle)
  ];
}

function section(t) {
  const contour = new Path2D();
  for (let i = 0; i < 160; i++) contour.lineTo(...curvePoint(t, Math.PI * i / 80));
  contour.closePath();
  return contour;
}

export function curveFamily(canvas) {
  const ctx = canvas.getContext('2d');
  const family = new Path2D();
  for (let i = 0; i <= 24; i++) family.addPath(section(i/24));
  const guides = new Path2D();
  for (let j = 0; j < 10; j++) {
    const angle = Math.PI * j / 5;
    guides.moveTo(...curvePoint(0, angle));
    for (let i = 1; i <= 96; i++) guides.lineTo(...curvePoint(i/96, angle));
  }
  const style = getComputedStyle(canvas);
  return frame => {
    // Ease into both endpoints before traversing the family in reverse.
    const t = (1 - Math.cos(2 * Math.PI * frame / 360)) / 2;
    ctx.clearRect(0, 0, canvas.width, canvas.height);
    ctx.strokeStyle = style.getPropertyValue('--gold-ink');
    ctx.lineWidth = 1.7;
    ctx.globalAlpha = .23;
    ctx.stroke(guides);
    ctx.globalAlpha = .62;
    ctx.stroke(family);
    const current = section(t);
    ctx.fillStyle = ctx.strokeStyle = style.getPropertyValue('--accent');
    ctx.globalAlpha = .075;
    ctx.fill(current);
    ctx.globalAlpha = 1;
    ctx.lineWidth = 5;
    ctx.stroke(current);
    ctx.beginPath();
    ctx.arc(...curvePoint(t, Math.PI/2), 9, 0, Math.PI * 2);
    ctx.fillStyle = style.getPropertyValue('--blue');
    ctx.fill();
    return 't = ' + t.toFixed(3);
  };
}

function arrow([x,y],[u,v],size=6) {
  return `<path transform="translate(${u} ${v}) rotate(${Math.atan2(v-y,u-x)*180/Math.PI})"
    d="M-${size*1.5} -${size} L2 0 L-${size*1.5} ${size} Z" fill="currentColor" stroke="none"/>`;
}

export function squarePlot([a,b], step, reverse, exact) {
  const ticks = (n,vertical) => Array.from({length:n},(_,i) => {
    const x = 38 + 132*(i+.5)/n;
    return [42,174].map(y => dot(...(vertical?[y-4,x+4]:[x,y]),Math.min(3.6,49/n))).join('');
  }).join('');
  const corners = [[370,50],[254,50],[254,166],[370,166]];
  if (reverse) corners.push(...corners.splice(1).reverse());
  const loop = curve(corners,'stroke-width="2.2" fill="currentColor" fill-opacity=".07"') +
    corners.map(([x,y],i) => {
      const [u,v] = corners[(i+1)%4];
      return arrow([x,y],[(x+u)/2,(y+v)/2]) +
        dot(x,y);
    }).join('');
  const trail = [...corners,corners[0]].slice(0,step+1).map(p=>p.join(',')).join(' ');
  return svg(416,222,`Fixed square with ${a} subdivisions across and ${b} up. ` +
    (exact?'The projected path is constant.':'Magnified probe loop, '+(reverse?'clockwise.':'counterclockwise.')),
    '<path d="M38 42H170V174H38Z" opacity=".6" stroke-width="1.5"/>' +
    (exact ? '<path d="M38 42H170V174H38Z" stroke-width="4"/>' : ticks(a,false)+ticks(b,true)) +
    label(104,26,'a = '+a) + label(104,201,'b = '+b) +
    '<path d="M230 185V27 M230 185H394" stroke="var(--rule)"/>' +
    label(230,18,'y')+label(399,190,'x') +
    (exact?dot(312,108,6,'var(--rust)'):loop +
      `<polyline points="${trail}" stroke="var(--gold)" stroke-width="3.2"/>` +
      dot(...corners[step%4],6,'var(--rust)')) + label(311,211,exact?'Constant':'Magnified'));
}

function axes(x,y,r) {
  return `<path d="M${x-r} ${y}h${2*r} M${x} ${y-r}v${2*r}" stroke="var(--rule)"/>`;
}

export function phasePlot(points, animate = false) {
  const p = points.map(([x,y])=>[195+100*x,132-100*y]);
  return svg(390,264,'Closed coefficient path with the initial sample marked and arrows in traversal order.',
    axes(195,132,116) + curve(p,'stroke-width="2.4"') +
    p.map(([x,y],i)=>dot(x,y,2.2)).join('') + arrow(p[3],p[4]) + arrow(p[35],p[36]) +
    (animate ? trace(p) : '') + dot(...p[0],6,'var(--rust)') + label(324,136,'x') + label(195,12,'y'));
}

export function delayPlot(rows, animate = false, cross = false) {
  return svg(440,248,'Positive delay on left and negative delay on right. ' +
    (cross ? (rows[0].delay%180 === 0 ? 'The two lags give the same path, and height against height is a single line. ' :
      'The reference and delayed heights trace closed curves in opposite directions. ') + 'Dashed diagonals show zero delay.' : 'Dashed circles show the reference.'),
    rows.map(({points,delay},i)=>{
      const x = 110+220*i;
      const p = points.map(([u,v])=>[x+83*u,111-83*v]);
      return axes(x,111,97) + (cross ? `<path d="M${x-83} 194L${x+83} 28" stroke-dasharray="4 4" stroke="var(--ink-faint)"/>` :
        `<circle cx="${x}" cy="111" r="83" stroke-dasharray="4 4" stroke="var(--ink-faint)"/>`) +
        curve(p,'stroke-width="2.6"') + arrow(p[6],p[7]) + (animate ? trace(p) : '') + dot(...p[0],4,'var(--rust)') +
        label(x,231,(i?'−':'+')+Math.abs(delay)+'°');
    }).join(''));
}

// Interpolate along the sampled polygon only for drawing. Area and RMSE
// continue to use exactly the original 64 points, including the closing edge.
function trace(points) {
  const coords = points.map(p=>p.map(round).join(',')).join(' ');
  return `<g class="trace" data-path="${coords}" stroke="var(--gold)">
    <polyline stroke-width="3.4"/>
    <circle r="5.3" fill="var(--gold)" stroke="var(--ink)" stroke-width="1"/>
  </g>`;
}

const traces = new WeakMap();
export function traceFrame(plot, frame, fraction) {
  for (const group of plot.querySelectorAll('.trace')) {
    if (!traces.has(group)) {
      const vertices = group.dataset.path.split(' ');
      traces.set(group, {
        vertices, points: vertices.map(v=>v.split(',').map(Number)),
        line: group.querySelector('polyline'), marker: group.querySelector('circle')
      });
    }
    const {vertices, points, line, marker} = traces.get(group);
    const [x,y] = points[frame], [u,v] = points[(frame+1)%points.length];
    const a = round(x + (u-x)*fraction), b = round(y + (v-y)*fraction);
    line.setAttribute('points',vertices.slice(0,frame+1).join(' ') + ' ' + a + ',' + b);
    marker.setAttribute('cx',a);
    marker.setAttribute('cy',b);
  }
}
