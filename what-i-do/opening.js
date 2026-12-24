// The first thing on screen while the talk loads: the gold hills of the book's cover, lit from the summits outward.
// Above them a gold paper airplane flies a small figure eight, the sign for infinity.
// The cover itself (book.js) draws the same lines from the same formula, so when loading ends the title and the bird appear around them and nothing moves.
(()=>{
const mix=(a,b,t)=>a+(b-a)*t,clip=x=>Math.min(1,Math.max(0,x)),C=1/150,Y0=.42,ROWS=90,LEVELS=13;
// a small range of hills, the same kind of ground the shapes stand on later. x from 0 to A, y from 0 (top) to 1
const hills=A=>{const s=Math.min(1,.30+.62*A),q=(x,y,a,b,r,m)=>m*Math.exp(-(((x-a*A)/r)**2+((y-b)/(r*.86))**2)),wd=clip((A-1)/.4);return(x,y)=>q(x,y,.27,mix(.86,1.0,wd),mix(.27,.22,wd)*s,1.25)+q(x,y,.76,.80,.20*s,.95)+.55*Math.exp(-(((x-.5*A)/(.52*A))**2+((y-1.16)/.25)**2))+.03*Math.sin(9*x+3*y)};
// the contour lines, one list of short segments per height
const trace=(A,flip)=>{const f=hills(A),n=Math.ceil(A/C),g=[],out=[];for(let j=0;j<=ROWS;j++)for(let i=0;i<=n;i++)g.push(f(flip?A-i*C:i*C,Y0+j*C));
  for(let k=0;k<LEVELS;k++){const L=.14+.095*k,segs=[];for(let j=0;j<ROWS;j++)for(let i=0;i<n;i++){const a=g[j*(n+1)+i],b=g[j*(n+1)+i+1],d=g[(j+1)*(n+1)+i+1],e=g[(j+1)*(n+1)+i],P=[],E=(p,q,u0,v0,u1,v1)=>{if((p<L)!==(q<L)){const t=(L-p)/(q-p);P.push([(i+mix(u0,u1,t))*C,Y0+(j+mix(v0,v1,t))*C])}};E(a,b,0,0,1,0);E(b,d,1,0,1,1);E(d,e,1,1,0,1);E(e,a,0,1,0,0);for(let s=0;s+1<P.length;s+=2)segs.push([P[s],P[s+1]])}out.push(segs)}return out};
const width=(A,k)=>(A<1?.0016:.0022)*(k%4===0?1.7:1);
window.GROUND={hills,trace,width,settle(){}};
const box=document.getElementById('load');if(!box||new URLSearchParams(location.search).has('p'))return;
// how far the hills sit below their formula, to clear the title: measured from the finished cover, for each shape of screen
const RISE=[[0.42,0],[0.46,0],[0.5,0],[0.56,0],[0.62,0],[0.7,0],[0.78,0],[0.86,0],[0.94,0.0063],[0.999,0.0183],[1,0.1108],[1.08,0.1157],[1.199,0.0885],[1.2,0.102],[1.3,0.078],[1.4,0.018],[1.5,0],[1.6,0],[1.7,0],[1.8,0],[1.95,0],[2.1,0],[2.2,0]],guess=a=>{let i=0;while(i<RISE.length-2&&RISE[i+1][0]<a)i++;const p=RISE[i],q=RISE[i+1];return p?mix(p[1],q[1],clip((a-p[0])/(q[0]-p[0]))):.1};
// short segments joined into long lines
const join=(S,X,Y)=>{const key=p=>p[0].toFixed(4)+' '+p[1].toFixed(4),at=new Map(),used=new Set();S.forEach((s,i)=>s.forEach(p=>{const k=key(p);at.has(k)?at.get(k).push(i):at.set(k,[i])}));let d='';const pt=p=>X(p[0]).toFixed(1)+','+Y(p[1]).toFixed(1),
  walk=(i,p)=>{d+='M'+pt(p);for(;i!==undefined;){used.add(i);const[a,b]=S[i];p=key(a)===key(p)?b:a;d+='L'+pt(p);i=at.get(key(p)).find(z=>!used.has(z))}};
  at.forEach((v,k)=>{if(v.length===1&&!used.has(v[0]))walk(v[0],S[v[0]].find(p=>key(p)===k))});S.forEach((s,i)=>{if(!used.has(i))walk(i,s[0])});return d};
const art=document.createElement('div');art.className='hills';art.setAttribute('aria-hidden','true');box.prepend(art);let unit=1,at=0;
const draw=()=>{const w=innerWidth,h=innerHeight,A=Math.min(2.2,w/h);unit=1.05*w/A;at=guess(w/h);const bw=Math.max(3.2*A,2.3),px=1.05*w/bw;box.style.setProperty('--g',(w/2+(.20-bw/2)*px).toFixed(1)+'px');box.style.setProperty('--gw',(.036*px).toFixed(1)+'px');const X=u=>w/2+(u-A/2)*unit,Y=v=>h/2+(v-.5)*unit,T=trace(A,false).map((S,k)=>`<path stroke-width="${(width(A,k)*unit).toFixed(2)}" d="${join(S,X,Y)}"/>`),svg=(p,c,s='')=>`<svg class="${c}" width="${w}" height="${h}" style="${s}">${p}</svg>`;let o='';
  // pairs of neighbouring lines share a layer; only opacity moves, so it stays smooth while the page is busy
  for(let k=0;k<LEVELS;k+=2)o+=svg(T[k]+(T[k+1]||''),'lit',`animation-delay:${(-3.6-k*.145).toFixed(2)}s`);art.innerHTML=o+svg(T.join(''),'all');art.style.transform=`translateY(${(at*unit).toFixed(1)}px)`};
draw();addEventListener('resize',draw);
// the airplane: a lemniscate flown at even speed, banking into the turns. Every step is worked out here, so only transform and opacity move
{const T=4.6,A=7.2,TAU=Math.PI*2,N=720,K=72,M=40,P=t=>{const s=Math.sin(t),c=Math.cos(t),q=A/(1+s*s);return[q*c,q*s*c*1.12]},len=[0];for(let i=1;i<=N;i++){const a=P((i-1)/N*TAU),b=P(i/N*TAU);len.push(len[i-1]+Math.hypot(b[0]-a[0],b[1]-a[1]))}
  const at=u=>{const L=(u%1+1)%1*len[N];let i=1;while(i<N&&len[i]<L)i++;const t=(i-1+(L-len[i-1])/(len[i]-len[i-1]))/N*TAU,a=P(t-1e-3),b=P(t+1e-3);return[...P(t),Math.atan2(b[1]-a[1],b[0]-a[0])]},turn=u=>{const d=at(u+.012)[2]-at(u-.012)[2];return Math.atan2(Math.sin(d),Math.cos(d))},n=x=>x.toFixed(3);
  let fly='',shade='',dots='',last=null;for(let i=0;i<=K;i++){const u=i/K+.25;let[x,y,a]=at(u);if(last!==null)a+=TAU*Math.round((last-a)/TAU);last=a;const r=`rotate(${n(a)}rad) rotateX(${(Math.max(-1,Math.min(1,turn(u)/.17))*44).toFixed(1)}deg)`,k=(i/K*100).toFixed(2);fly+=`${k}%{transform:translate(${n(x)}em,${n(y)}em) ${r}}`;shade+=`${k}%{transform:translate(${n(x+.3)}em,${n(y+.95)}em) ${r}}`}
  for(let i=0;i<M;i++){const[x,y,a]=at(i/M+.25-.03);dots+=`<i style="transform:translate(${n(x)}em,${n(y)}em) rotate(${n(a)}rad)"><b style="animation-delay:${n((i/M-1)*T)}s"></b></i>`}
  const s=document.createElement('style');s.textContent=`@keyframes fly{${fly}}@keyframes shade{${shade}}.air .fly{animation:fly ${T}s linear infinite}.air .shade{animation:shade ${T}s linear infinite}.air b{animation:dash ${T}s linear infinite}`;document.head.append(s);
  const svg=p=>`<svg viewBox="-1.85 -1.45 3.7 2.9">${p}</svg>`,d=document.createElement('div');d.className='air';d.setAttribute('aria-hidden','true');
  d.innerHTML=dots+`<div class="shade">${svg('<path fill="#3a1216" d="M1.8,0L-1.5,-1.25L-1.1,0L-1.5,1.25Z"/>')}</div><div class="fly">${svg('<path fill="#fae7b0" d="M1.8,0L-1.5,-1.3L-1.05,-.24Z"/><path fill="#ebc77c" d="M1.8,0L-1.5,1.3L-1.05,.24Z"/><path fill="#bf914a" d="M1.8,0L-1.05,-.24L-1.42,0Z"/><path fill="#9a7036" d="M1.8,0L-1.05,.24L-1.42,0Z"/>')}</div><span class="wait">Loading the talk…</span>`;box.append(d)}
// once the real cover is built, step to exactly where its hills are
window.GROUND.settle=r=>{if(Math.abs(r-at)*unit>.3)art.style.transform=`translateY(${(r*unit).toFixed(1)}px)`;window.GROUND.off=r-at};
})();
