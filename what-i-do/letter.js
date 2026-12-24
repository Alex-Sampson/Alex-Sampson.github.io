// The letter on the cover of Alex's own version. Family can go from here to the version made for them, by answering one question.
// It is one real sheet of paper, in the same light as the book: it glides in folded, lands, opens along its creases, and turns over for the second question.
// This is a friendly door, not a lock: the page itself holds everything it needs to check the answer, and the other version has an address of its own.
// KEY: made from the month and day by mark(), below. To change it, run familyMark('mmdd') in the browser's console and put the result here.
import {THREE,V,D,clip,mix,smooth,rng,paper,tex,canvas,dart} from './kit.js';import {BIRD,CUTS} from './book.js';
const KEY=window.FAMILY_KEY||'1j38qtk1eovm5l',mark=s=>{let a=0x9e3779b9,b=0x5bd1e995;for(let n=0;n<4000;n++)for(const c of 'sheet of paper '+s){a=Math.imul(a^c.charCodeAt(0),2654435761);b=Math.imul(b^(a>>>15),1597334677);a^=b>>>13}return(a>>>0).toString(36)+(b>>>0).toString(36)};window.familyMark=mark;
const HOME=window.FAMILY||'index.html',GARNET='#8f2f35',INK='#1e2b2a',SOFT='#5a5650',BLUE='#2f6590',calm=matchMedia('(prefers-reduced-motion: reduce)').matches;
/* ---- what is printed. One list of marks, in units of a 960 by 640 sheet, drawn twice: on the paper itself, and, once the paper is still, as sharp text over it ---- */
if(!document.querySelector('link[href$="letter.css"]'))document.head.append(Object.assign(document.createElement('link'),{rel:'stylesheet',href:new URL('letter.css',import.meta.url)}));
const W=960,H=640,SW=1.6,SH=2.4,SERIF='"Source Serif 4",Georgia,serif',MONO='"IBM Plex Mono",ui-monospace,monospace';
const pen=canvas(4,4,()=>{}).getContext('2d'),wide=(s,z,f,ls=0)=>{pen.font=`400 ${z}px ${f}`;return pen.measureText(s).width+ls*s.length};
const text=(s,x,y,z,o={})=>({s,x,y,z,f:SERIF,c:INK,ls:0,wt:400,...o}),path=(d,o={})=>({d,w:0,...o});
const wob=(r,a)=>(r()-.5)*2*a,box=(x,y,s,seed)=>{const r=rng(seed),a=()=>wob(r,1.8);return`M${x+a()},${y+a()}L${x+s*.5},${y+a()}L${x+s+a()},${y+a()}L${x+s+a()},${y+s*.5}L${x+s+a()},${y+s+a()}L${x+s*.5},${y+s+a()}L${x+a()},${y+s+a()}L${x+a()},${y+s*.5}Z`};
const under=(x,y,w)=>`M${x},${y+3}C${x+w*.2},${y-3} ${x+w*.42},${y+6} ${x+w*.6},${y+1}S${x+w*.88},${y-3} ${x+w+4},${y+2}`,tick=(x,y,s)=>`M${x+s*.12},${y+s*.50}C${x+s*.24},${y+s*.60} ${x+s*.34},${y+s*.74} ${x+s*.42},${y+s*.92}C${x+s*.62},${y+s*.44} ${x+s*.88},${y+s*.02} ${x+s*1.32},${y-s*.34}`;
const notch=(a,r)=>`M${a+r},${a}L${W-a-r},${a}A${r},${r} 0 0 0 ${W-a},${a+r}L${W-a},${H-a-r}A${r},${r} 0 0 0 ${W-a-r},${H-a}L${a+r},${H-a}A${r},${r} 0 0 0 ${a},${H-a-r}L${a},${a+r}A${r},${r} 0 0 0 ${a+r},${a}Z`;
const poly=(L,X,Y,s,flip)=>'M'+L.map(([a,b])=>`${(X+(flip?1-a:a)*s).toFixed(1)},${(Y+b*s).toFixed(1)}`).join('L')+'Z',lark=(X,Y,s,c,bg,flip=true)=>[path(BIRD.map(L=>poly(L,X,Y,s,flip)).join(''),{fill:c,rule:'nonzero'}),path(CUTS.map(L=>poly(L,X,Y,s,flip)).join(''),{fill:bg}),path(`M${X+(flip?1-.735:.735)*s-.018*s},${Y+.085*s}a${.018*s},${.018*s} 0 1 0 ${.036*s},0a${.018*s},${.018*s} 0 1 0 ${-.036*s},0Z`,{fill:bg})];
const PAPER='#f7efdf',BX=94,Q1=['Are you family or','a family friend?'],Q2=['When is','Alex’s birthday?'],YES=[BX,452,60],NO=[BX+262,452,60],DX=BX-2,DY=404,DW=66,DG=32;
const front=ans=>{const z=70,w0=wide('Are you ',z,SERIF,-1.2),w1=wide('family',z,SERIF,-1.2);return[path(notch(34,20),{c:GARNET,w:2.6}),path(notch(45,20),{c:GARNET,w:1.1}),
  text('A QUICK QUESTION',BX,132,28,{f:MONO,c:GARNET,ls:3.2,wt:500}),...lark(742,84,128,GARNET,PAPER),path('M736,206C770,200 838,201 872,207',{c:GARNET,w:2}),
  text(Q1[0],BX-3,250,z,{ls:-1.2}),text(Q1[1],BX-3,250+z*1.17,z,{ls:-1.2}),path(under(BX-3+w0,266,w1),{c:GARNET,w:5,op:.62}),
  path(box(...YES,7),{c:INK,w:3.2}),text('Yes',BX+84,500,52),path(box(...NO,23),{c:INK,w:3.2}),text('No',BX+262+84,500,52),...(ans?[path(tick(...(ans==='yes'?YES:NO)),{c:GARNET,w:8,id:'tick'})]:[])]};
const teeth=(x,y,w,h,n,m,r)=>{let d=`M${x},${y}`;const go=(k,ux,uy,L)=>{for(let i=0;i<k;i++){const c=(i+.5)*L/k;d+=`l${ux*(L/k/2-r)},${uy*(L/k/2-r)}a${r},${r} 0 0 0 ${ux*2*r},${uy*2*r}l${ux*(L/k/2-r)},${uy*(L/k/2-r)}`}};go(n,1,0,w);go(m,0,1,h);go(n,-1,0,w);go(m,0,-1,h);return d+'Z'};
const hill=(x,w,y,k)=>`M${x},${y+k*9}C${x+w*.18},${y-26+k*10} ${x+w*.36},${y-24+k*10} ${x+w*.52},${y+6+k*8}S${x+w*.84},${y+10+k*6} ${x+w},${y-14+k*9}`;
const SX=714,SY=78,edges=(()=>{const o=[],n=20,m=13,t=17,a=9;for(let i=0;i<n;i++){const x=W*i/n,s=W/n*.52;for(const[y,k]of[[0,1],[H-t,-1]])o.push([`M${x+a},${y}l${s},0l${-a*1},${t}l${-s},0Z`,i%2])}for(let i=0;i<m;i++){const y=t+(H-2*t)*(i+.24)/m,s=(H-2*t)/m*.52;for(const x of[0,W-t])o.push([`M${x},${y+a}l${t},${-a}l0,${s}l${-t},${a}Z`,(i+1)%2])}return[0,1].map(k=>path(o.filter(q=>q[1]===k).map(q=>q[0]).join(''),{fill:k?BLUE:GARNET,op:.88}))})();
const back=(full,right,digits='')=>[...edges,...(full?[text('Then you’ll know this one.',BX-1,150,38,{c:SOFT}),text(Q2[0],BX-3,250,66,{ls:-1.2}),text(Q2[1],BX-3,326,66,{ls:-1.2}),path(under(BX-3+wide('Alex’s ',66,SERIF,-1.2),341,wide('birthday',66,SERIF,-1.2)),{c:GARNET,w:5,op:.62}),
  ...[0,1,2,3].map(i=>path(`M${DX+i*(DW+DG)},${DY+96+wob(rng(9+i),1.5)}L${DX+i*(DW+DG)+DW},${DY+96+wob(rng(31+i),1.5)}`,{c:INK,w:3.4})),path(`M${DX+2*(DW+DG)-DG/2+9},${DY+30}L${DX+2*(DW+DG)-DG/2-9},${DY+90}`,{c:INK,w:3.4}),...[...digits].map((s,i)=>text(s,DX+i*(DW+DG)+DW/2,DY+80,72,{mid:1})),
  ...[0,1,2].map(i=>path(`M596,${396+i*50}L872,${396+i*50}`,{c:GARNET,w:1.4,op:.55})),
  path(teeth(SX,SY,154,192,9,11,5.4),{fill:'#fffdf6',shade:1}),path(`M${SX+13},${SY+13}h128v166h-128Z`,{fill:'#a14f52'}),...[0,1,2,3,4,5].map(k=>path(hill(SX+13,128,SY+142,k),{c:'#efcf87',w:2,clip:[SX+13,SY+13,128,166]})),...lark(SX+36,SY+32,84,'#efcf87','#a14f52'),
  ...(right?postmark():[])]:[])];
const postmark=()=>{const x=690,y=196,o={c:INK,op:.80};return[path(`M${x-62},${y}a62,62 0 1 0 124,0a62,62 0 1 0 -124,0Z`,{...o,w:4,id:'mark'}),path(`M${x-48},${y}a48,48 0 1 0 96,0a48,48 0 1 0 -96,0Z`,{...o,w:2,id:'mark'}),path(tick(x-24,y-14,40),{...o,w:7,id:'mark'}),path([-30,-10,10,30].map(k=>`M${x+66},${y+k}q14,-10 28,0t28,0t28,0t28,0`).join(''),{...o,w:3.4,id:'mark'})]};
const CREASE=(()=>{const T=SH/2,k=Math.tan(22.5*D),k3=Math.tan(67.5*D),P=[[[0,T],[0,-T]]];for(const s of[-1,1])P.push([[0,T],[s*SW/2,T-SW/2]],[[0,T],[s*SW/2,T-SW/2/k]],[[0,T],[s*SW/2,T-SW/2/k3]],[[s*.2,T-.2/k],[s*.2,-T]]);return P.map(L=>L.map(([x,y])=>[(.5-y/SH)*W,(.5-x/SW)*H]))})();
const paint=(list,flip)=>canvas(1536,1024,x=>{x.scale(1.6,1.6);draw(x,list,flip)}),draw=(x,list,flip)=>{x.fillStyle='#fff';x.fillRect(0,0,W,H);x.lineCap='round';x.lineJoin='round';
  for(const[a,b]of CREASE){const g=flip?[[W-a[0],a[1]],[W-b[0],b[1]]]:[a,b];for(const[d,w,c]of[[0,5,'#6b3f1a10'],[.6,1.5,'#6b3f1a30']]){x.strokeStyle=c;x.lineWidth=w;x.beginPath();x.moveTo(g[0][0],g[0][1]+d);x.lineTo(g[1][0],g[1][1]+d);x.stroke()}}
  for(const m of list){x.save();x.globalAlpha=m.op??1;if(m.s!==undefined){x.font=`${m.wt} ${m.z}px ${m.f}`;x.letterSpacing=m.ls+'px';x.textAlign=m.mid?'center':'left';x.fillStyle=x.strokeStyle=m.c;x.lineWidth=.017*m.z;x.fillText(m.s,m.x,m.y);x.strokeText(m.s,m.x,m.y)}else{if(m.clip){x.beginPath();x.rect(...m.clip);x.clip()}const p=new Path2D(m.d);if(m.shade){x.shadowColor='#5a2a1a66';x.shadowBlur=8;x.shadowOffsetY=4}if(m.fill){x.fillStyle=m.fill===PAPER?'#fff':m.fill;x.fill(p,m.rule||'nonzero')}if(m.w){x.strokeStyle=m.c;x.lineWidth=m.w;x.stroke(p)}}x.restore()}};
const svg=list=>`<svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" aria-hidden="true">${list.map((m,i)=>m.s!==undefined?`<text x="${m.x}" y="${m.y}" fill="${m.c}" font-size="${m.z}" font-weight="${m.wt}" letter-spacing="${m.ls}" ${m.mid?'text-anchor="middle"':''} style='font-family:${m.f}'>${m.s}</text>`:`${m.clip?`<clipPath id="lt${i}"><rect x="${m.clip[0]}" y="${m.clip[1]}" width="${m.clip[2]}" height="${m.clip[3]}"/></clipPath>`:''}<path d="${m.d}" ${m.id?`class="${m.id}" pathLength="1"`:''} ${m.clip?`clip-path="url(#lt${i})"`:''} fill="${m.fill||'none'}" stroke="${m.w?m.c:'none'}" stroke-width="${m.w}" stroke-linecap="round" stroke-linejoin="round" opacity="${m.op??1}"/>`).join('')}</svg>`;

/* ---- a flight is one curve, with no joints: position, direction and rate of turn all come from the same polynomial, so nothing in it can shake ---- */
const flight=Q=>{const C=[1,4,6,4,1],n=4,d1=Q.slice(1).map((q,i)=>q.clone().sub(Q[i]).multiplyScalar(4)),d2=d1.slice(1).map((q,i)=>q.clone().sub(d1[i]).multiplyScalar(3)),bez=(L,t,o)=>{const m=L.length-1;let c=1;o.set(0,0,0);for(let i=0;i<=m;i++){o.addScaledVector(L[i],c*t**i*(1-t)**(m-i));c=c*(m-i)/(i+1)}return o},A=V(),B=V();
  return{at:(t,o)=>bez(Q,t,o),dir:(t,o)=>bez(d1,t,o).normalize(),turn:t=>{bez(d1,t,A);bez(d2,t,B);return(A.x*B.y-A.y*B.x)/Math.max(1e-6,A.x*A.x+A.y*A.y)}}};

/* ---- the sheet, and where it is ---- */
export default function letter({scene,cam}){
  // it asks every time the talk is opened, and remembers nothing
  if(location.hash&&location.hash!=='#1')return null;
  const g=dart(SW,SH),F=paint(front()),B=paint(back(false),true),tF=tex(F),tB=tex(B);for(const t of[tF,tB]){t.generateMipmaps=true;t.minFilter=THREE.LinearMipmapLinearFilter;t.anisotropy=16}
  const redo=(c,t,list,flip)=>{const x=c.getContext('2d');x.setTransform(1.6,0,0,1.6,0,0);draw(x,list,flip);t.needsUpdate=true};
  const m=paper({color:0xfff9ec,slots:{tF:{value:tF},tB:{value:tB}},glow:.22,bump:1.2,body:`vec3 qf=texture2D(tF,vec2(1.-z.y,z.x)).rgb,qb=texture2D(tB,z.yx).rgb;ink*=gl_FrontFacing?qf:qb;`}),sheet=new THREE.Mesh(g,m),G=Object.assign(new THREE.Group(),{name:'letter'}),make=m.onBeforeCompile,key=m.customProgramCacheKey();
  // a folded flap shows its other side. its shadows are looked up from the side we see, or it would lie in the shadow of its own sheet
  m.customProgramCacheKey=()=>key+'letter';m.onBeforeCompile=s=>{make(s);s.vertexShader=s.vertexShader.replace('#include <shadowmap_vertex>',THREE.ShaderChunk.shadowmap_vertex.replace(/(vec3 shadowWorldNormal = [^;]+;)/,'$1 if(shadowWorldNormal.z<0.)shadowWorldNormal=-shadowWorldNormal;'));
    // paper this thin is never grey: the side away from the light stays warm
    s.fragmentShader=s.fragmentShader.replace('#include <opaque_fragment>','outgoingLight=mix(diffuseColor.rgb*vec3(.95,.89,.79),outgoingLight,.62);\n#include <opaque_fragment>')};sheet.castShadow=sheet.receiveShadow=true;sheet.frustumCulled=false;G.add(sheet);scene.add(G);
  // the plane of the cover, and a way to say "this point of the screen, this far above the cover"
  const Z0=.066,R=new THREE.Raycaster(),N2=new THREE.Vector2(),at=(x,y,h)=>{R.setFromCamera(N2.set(x*2-1,1-y*2),cam);const o=R.ray.origin,d=R.ray.direction,z=Z0+h*(cam.position.z-Z0);return o.clone().addScaledVector(d,(z-o.z)/d.z)};
  let K=null;const place=()=>{const w=innerWidth,h=innerHeight,tall=w/h<.9,low=!tall&&h<480,pw=tall?Math.min(.87*w,.42*h*1.5,620):low?Math.min(.78*h*1.5,.52*w):Math.min(560,.42*w,.34*h*1.5),ph=pw/1.5,edge=tall?62:low?8:.018*h,cx=tall?.5:low?.985-pw/2/w:.785-pw/2/w,cy=1-(edge+ph/2)/h,c=at(cx,cy,0),s=(at(cx+pw/2/w,cy,0).x-at(cx-pw/2/w,cy,0).x)/SH;
    const y2=tall?Math.min(cy,.45):low?ph/2/h+.02:cy,X=tall?[[1.75,.02,.58],[1.28,.30,.44],[1.10,cy-.02,.22],[.82,cy+.004,.05]]:[[1.42,-.16,.60],[1.12,.22,.46],[1.00,cy-.06,.22],[cx+.17,cy+.004,.045]],y0=tall?.70:cy-.05;
    K={s,c,c2:at(cx,y2,0),come:flight([...X.map(q=>at(...q)),c.clone()]),go:flight([[cx,y0,.16],[cx-.14,y0-.006,.20],[cx-.36,y0-.05,.30],[cx-.66,y0-.24,.44],[-.95,.02,.64]].map(q=>at(...q)))}};
  const UP=V(0,0,1),X=V(),Y=V(),Z=V(),M=new THREE.Matrix4(),P=V(),q1=new THREE.Quaternion(),q2=new THREE.Quaternion(),REST=new THREE.Quaternion().setFromEuler(new THREE.Euler(0,0,Math.PI/2+.020)),E=new THREE.Euler();
  // nose along the path, belly to the cover, leaning into the turn. rate: how fast it moves along the curve just now
  const ride=(c,t,rate,q)=>{c.dir(t,Y);Z.copy(UP).addScaledVector(Y,-UP.dot(Y)).normalize();Z.applyAxisAngle(Y,-.62*Math.tanh(c.turn(t)*rate*.55));X.crossVectors(Y,Z);M.makeBasis(X,Y,Z);return q.setFromRotationMatrix(M)};
  /* ---- the words over the sheet, once it is still ---- */
  const el=document.createElement('section');el.id='letter';el.setAttribute('role','dialog');el.setAttribute('aria-labelledby','lt-q');
  el.innerHTML=`<div class="hold"></div><div class="face a"><h2 id="lt-q">${Q1.join(' ')}</h2>${svg(front())}<button type="button" class="yes" style="left:${YES[0]-26}px;top:${YES[1]-38}px"><span>Yes</span></button><button type="button" class="no" style="left:${NO[0]-26}px;top:${NO[1]-38}px"><span>No</span></button></div>
<form class="face b" novalidate inert><label for="lt-y">Then you’ll know this one. ${Q2.join(' ')}</label>${svg(back(true))}<input id="lt-y" name="day" type="text" inputmode="numeric" maxlength="5" autocomplete="off" aria-describedby="lt-m" style="left:${DX}px;top:${DY}px"><p id="lt-m" class="hint" role="status">Month and day</p><button type="button" class="mind">Never mind</button></form>`;
  let early=null;const soon=f=>()=>{if(st==='rest')f();else if(st==='open')early=f},hold=el.querySelector('.hold'),A=el.querySelector('.a'),Bk=el.querySelector('.b'),y=el.querySelector('input'),msg=el.querySelector('#lt-m'),tell=(t,hint)=>{msg.textContent=t;msg.classList.toggle('hint',!!hint)};
  const pin=(f,flip,c,s)=>{const w=innerWidth,h=innerHeight,p=(x,y)=>{P.set(...(flip?[(.5-y/H)*SW,(x/W-.5)*SH,0]:[(.5-y/H)*SW,(.5-x/W)*SH,0]));if(c){P.applyQuaternion(flip?q2.copy(REST).multiply(FLIP):REST).multiplyScalar(s).add(c)}else P.applyMatrix4(G.matrixWorld);P.project(cam);return[(P.x+1)/2*w,(1-P.y)/2*h]},o=p(0,0),a=p(W,0),b=p(0,H);f.style.transform=`matrix(${(a[0]-o[0])/W},${(a[1]-o[1])/W},${(b[0]-o[0])/H},${(b[1]-o[1])/H},${o[0]},${o[1]})`};
  const FLIP=new THREE.Quaternion().setFromAxisAngle(V(1,0,0),Math.PI);
  /* ---- time ---- */
  let st='wait',t0=0,now=0,next=null,side=0,away=null;const to=s=>{st=s;t0=now;if(s==='rest'&&early){const f=early;early=null;f()}},say=(f,on)=>f.classList.toggle('on',on);
  // a fold can only move while the later ones are open, or the sheet would tear along them. so they go one after another, as in real paper
  const FLAT=[.07,.012,0,0,0];
  // it begins to open while it is still gliding to a stop
  const opening=T=>[mix(0,FLAT[0],seg(T,1.4,2.4)),mix(1,FLAT[1],seg(T,1.58,2.52)),mix(1,FLAT[2],seg(T,.80,1.64)),1-seg(T,-.05,1.12),mix(1,FLAT[4],seg(T,-.65,.62))];
  const pose=(c,q,f,s=K.s)=>{G.position.copy(c);G.quaternion.copy(q);G.scale.setScalar(s);g.fold(f)};
  const LIFT=.05,rest=(c,flip)=>{q1.copy(REST);if(flip)q1.multiply(FLIP);pose(P2.copy(c).setZ(Z0+.008+(flip?.062*K.s:0)),q1,FLAT)},P2=V();
  const leave=then=>{if(st!=='rest')return;next=then;el.inert=true;setTimeout(()=>{redo(F,tF,front(A.dataset.ans));if(side)redo(B,tB,back(true,Bk.classList.contains('right'),y.value),true);say(A,false);say(Bk,false);to('fold')},calm?500:520)};
  const check=w=>{A.dataset.ans=w;const p=document.createElementNS('http://www.w3.org/2000/svg','path');for(const[k,v]of Object.entries({class:'tick',pathLength:1,d:tick(...(w==='yes'?YES:NO)),fill:'none',stroke:GARNET,'stroke-width':8,'stroke-linecap':'round'}))p.setAttribute(k,v);A.querySelector('svg').append(p)};
  A.querySelector('.no').onclick=soon(()=>{check('no');leave()});
  A.querySelector('.yes').onclick=soon(()=>{check('yes');A.inert=true;Bk.inert=false;pin(Bk,true,K.c2,K.s);el.setAttribute('aria-labelledby','');el.setAttribute('aria-label',Q2.join(' '));y.focus({preventScroll:true});redo(B,tB,back(true),true);setTimeout(()=>{if(st==='rest'){redo(F,tF,front('yes'));say(A,false);to('turn')}},calm?100:480)});
  el.querySelector('.mind').onclick=()=>leave();
  const answer=()=>{const v=y.value;if(!/^\d{4}$/.test(v)){tell('Month and day, like 07/04');return}
    if(mark(v)===KEY||mark(v.slice(2)+v.slice(0,2))===KEY){tell('That’s right!');Bk.classList.add('right');Bk.inert=true;const s=Bk.querySelector('svg'),t=document.createElement('div');t.innerHTML=svg(postmark());const k=document.createElementNS('http://www.w3.org/2000/svg','g');k.setAttribute('class','post');k.append(...t.querySelectorAll('path'));s.append(k);setTimeout(()=>leave(()=>{location.href=HOME}),calm?500:1000)}
    else{tell('Not quite. Try again?');Bk.classList.remove('wrong');Bk.offsetWidth;Bk.classList.add('wrong');y.select()}};
  y.oninput=()=>{y.value=y.value.replace(/\D/g,'').slice(0,4);tell('Month and day',1);Bk.classList.remove('wrong');if(y.value.length===4)setTimeout(()=>{if(y.value.length===4&&!Bk.inert)answer()},260)};Bk.onsubmit=e=>{e.preventDefault();answer()};
  // what happens on the letter stays on the letter: typing or tapping here should not turn the page
  for(const e of['pointerdown','pointerup','keydown','wheel','click'])el.addEventListener(e,v=>{if(!(e==='keydown'&&v.key==='Tab'))v.stopPropagation();if(e==='keydown'&&v.key==='Escape'&&!el.inert)leave()});
  addEventListener('resize',()=>{K=null});// the Back button can bring back an old copy of the page, with the letter gone. on the cover, open it fresh
  addEventListener('pageshow',e=>{if(e.persisted&&(!location.hash||location.hash==='#1'))location.reload()});
  const over=()=>{G.visible=false;st='gone';el.remove();scene.remove(G);g.dispose();tF.dispose();tB.dispose()};
  G.visible=true;g.fold([0,1,1,1,1]);G.position.set(0,2.2,.4);G.scale.setScalar(.2);   // seen once while loading, so that it is ready
  const seg=(T,a,b)=>{const u=clip((T-a)/(b-a));return u*u*u*(u*(6*u-15)+10)};
  /* ---- every frame, before the picture is drawn ---- */
  const step=(clock,p)=>{now=clock;if(st==='gone')return;const T=now-t0;
    if(st==='wait'){G.visible=false;if(p>.004)return over();if(!el.isConnected)document.body.append(el);if(T<.9)return;place();G.visible=true;to(calm?'rest':'come');if(calm){say(A,true);el.classList.add('live')}return step(clock,p)}
    if(p>.004&&st!=='blow'){el.inert=true;el.classList.add('off');away=[G.position.clone(),G.quaternion.clone()];to('blow');return step(clock,p)}
    if(!K)place();if(st==='open'||st==='rest'||st==='turn'||st==='fold')pin(hold,false,side||st==='turn'?K.c2:K.c,K.s);else pin(hold,false,V(0,-99,0),K.s);
    if(st==='come'){const L=2.8,u=clip(T/L),n=2.2,v=1-(1-u)**n,h=seg(v,.70,1);K.come.at(v,P2);ride(K.come,v,n*(1-u)**(n-1)/L,q1);q1.slerp(REST,h);P2.z+=.012*h;const f=opening(T-L);f[4]-=.05*(1-h)*(.5+.5*Math.sin(T*2.1));pose(P2,q1,f);if(u>=1)to('open')}
    else if(st==='open'){const f=opening(T),l=seg(T,0,.6)*(1-seg(T,1.9,2.75));q1.copy(REST);pose(P2.copy(K.c).setZ(Z0+.012+.06*l),q1,f);if(T>1.7){pin(A,false,K.c,K.s);el.classList.add('live')}if(T>2.55&&!A.classList.contains('on')){pin(A,false);say(A,true);el.classList.add('live')}if(T>2.8)to('rest')}
    else if(st==='rest'){rest(side?K.c2:K.c,side);pin(side?Bk:A,!!side)}
    else if(st==='turn'){const L=calm?.01:1.25,u=seg(T,0,L),a=Math.PI*u,l=Math.sin(a);q1.copy(REST).multiply(q2.setFromAxisAngle(X.set(1,0,0),a));P2.lerpVectors(K.c,K.c2,u);P2.z=Z0+.008+.062*K.s*u+l*(SH/2*K.s+.04);pose(P2,q1,[FLAT[0]+.10*l,FLAT[1],FLAT[2],0,FLAT[4]]);if(u>=1&&T>L){side=1;to('rest');rest(K.c2,1);G.updateMatrixWorld();pin(Bk,true);say(Bk,true)}}
    else if(st==='fold'){if(calm){over();next?.();return}const c=side?K.c2:K.c,a=seg(T,0,1.0),s=K.go.at(0,V()),f=[FLAT[0],mix(FLAT[1],1,seg(T,.50,1.10)),mix(FLAT[2],1,seg(T,1.04,1.60)),seg(T,1.42,2.10),mix(FLAT[4],1,seg(T,1.54,2.20))];q1.copy(REST);if(side)q1.multiply(q2.setFromAxisAngle(X.set(1,0,0),Math.PI*(1-seg(T,0,.95))));ride(K.go,0,0,q2);q1.slerp(q2,seg(T,1.25,2.20));P2.copy(c).lerp(s,a);P2.z+=.008*(1-a);if(side){P2.z+=.062*K.s*(1-a);const j=Math.sin(Math.PI*seg(T,0,.95));P2.z+=K.s*(j*SH/2+.10*smooth(0,.22,T)*(1-a))}pose(P2,q1,f);if(T>2.20)to('go')}
    else if(st==='go'){const L=1.9,u=clip(T/L),v=u*u*(1.35-.35*u);K.go.at(v,P2);ride(K.go,v,(2.7*u-1.05*u*u)/L,q1);pose(P2,q1,[0,1,1,1,1]);if(u>=1){over();next?.()}}
    else if(st==='blow'){const u=clip(T/.75),k=u*u*K.s;P2.copy(away[0]);P2.x+=2.6*k;P2.y-=2.4*k;P2.z+=.5*u*K.s+1.2*k;q1.copy(away[1]).premultiply(q2.setFromEuler(E.set(.5*u*u,.35*u,-.7*u*u)));G.position.copy(P2);G.quaternion.copy(q1);if(u>=1)over();return}
    G.updateMatrixWorld()};
  step.is=()=>st;return step}
