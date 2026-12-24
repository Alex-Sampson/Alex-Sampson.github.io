import {THREE,V,clip,mix,smooth,paper,ink,tex,canvas} from './kit.js';import {ERAS,ERAS_END,FWD,BACK,AWAY} from './pace.js';
/* Six eras on six sheets, and one line that runs through all of them. Each sheet steps forward, is drawn on with a tool of its own time, and makes room for the next.
   When each sheet comes forward and how long its drawing takes: ERAS, in pace.js. */
export const ENDS=ERAS_END;
const YB=-.20,arc=(x,y,r,a,b,n=60)=>[...Array(n+1)].map((_,i)=>{const t=a+(b-a)*i/n;return[x+r*Math.cos(t),y+r*Math.sin(t)]});
// straight pieces, with a point every little way so the pen moves at an even speed
const even=(p,h=.022)=>{const o=[p[0]];for(let i=1;i<p.length;i++){const a=p[i-1],b=p[i],n=Math.max(1,Math.ceil(Math.hypot(b[0]-a[0],b[1]-a[1])/h));for(let j=1;j<=n;j++)o.push([mix(a[0],b[0],j/n),mix(a[1],b[1],j/n)])}return o};
const bend=(p,n=18)=>{const o=[];for(let i=0;i<p.length-1;i++){const a=p[Math.max(0,i-1)],b=p[i],c=p[i+1],d=p[Math.min(p.length-1,i+2)];for(let j=0;j<n;j++){const t=j/n;o.push([0,1].map(k=>.5*(2*b[k]+(c[k]-a[k])*t+(2*a[k]-5*b[k]+4*c[k]-d[k])*t*t+(3*b[k]-a[k]-3*c[k]+d[k])*t*t*t)))}}o.push(p[p.length-1]);return o};
const IN=(x,y)=>bend([[-1,YB],[mix(-1,x,.45),YB-.01],[x,y]]),OUT=(x,y)=>bend([[x,y],[mix(x,1,.55),YB-.01],[1,YB]]);
// Euclid, Elements I.1: an equal-sided triangle from two circles
const euclid=()=>{const y=.42,r=.6,A=[-r/2,y],B=[r/2,y],C=[0,y+r*Math.sqrt(3)/2],w=Math.PI;return[...IN(...A),B,...arc(...A,r,0,2*w),C,...arc(...B,r,2*w/3,2*w/3+2*w),A,...OUT(...A)]};
// Calculus: go around a circle and write down your height, and you get a wave. (Euler's formula is this picture.)
const RC=[-.52,.52,.30],calculus=()=>{const[x,y,r]=RC,w=Math.PI,X0=x+r+.06,W=[];for(let i=0;i<=90;i++){const u=i/90;W.push([mix(X0,.80,u),y+r*Math.sin(3*w*u)])}return[...IN(x-r,y),...arc(x,y,r,0,2*w,90),...W,...bend([W[90],[.90,.30],[.90,0],[1,YB]])]};
// Riemann: a surface that curves both ways. one stroke: across and across, then up and down, with a loop at every turn, so no line is drawn twice
const bent=(u,v)=>[.54*u-.20*v,.49+.42*v+.05*u+.19*(u*u-v*v)],riemann=()=>{const n=3,L=[],turn=f=>{for(let i=1;i<12;i++){const t=Math.PI*i/12;L.push(f(1+.13*Math.sin(t),(1-Math.cos(t))/n))}},seg=(p,q)=>{for(let i=0;i<=24;i++)L.push(bent(mix(p[0],q[0],i/24),mix(p[1],q[1],i/24)))};
  for(let k=0;k<=n;k++){const v=1-2*k/n,s=k%2?-1:1;seg([-s,v],[s,v]);if(k<n)turn((o,w)=>bent(s*o,v-w))}for(let k=0;k<=n;k++){const u=2*k/n-1,s=k%2?-1:1;seg([u,-s],[u,s]);if(k<n)turn((o,w)=>bent(u+w,s*o))}return[...IN(...L[0]),...L,...OUT(...L[L.length-1])]};
// Cantor: a way to count a whole grid, one diagonal after another. the last one runs upward, so the line can leave without going back over itself
const CD=(i,j)=>[-.56+.225*i,1.10-.225*j],cantor=()=>{const o=[];for(let s=0;s<6;s++)for(let q=0;q<=s;q++){const k=s%2?s-q:q;o.push(CD(s-k,k))}return[[-1,YB],...bend([[-1,YB],[-.86,YB+.05],[-.80,.12],[-.80,.95],[-.72,1.10],[-.56,1.10]]),...o,...bend([o[o.length-1],[.72,1.07],[.80,.92],[.80,.10],[.87,YB+.04],[1,YB]])]};
// von Neumann: ones and zeros. the four rows spell MATH
const BITS=['M','A','T','H'].map(c=>c.charCodeAt(0).toString(2).padStart(8,'0')),BY=k=>1.02-.33*k,neumann=()=>{const o=[[-1,YB],[-.88,YB],[-.88,BY(0)]],W=.175;BITS.forEach((b,k)=>{const h=i=>BY(k)+(b[i]==='1'?.15:0),x=i=>-.70+W*i,I=[...Array(8).keys()];if(k%2)I.reverse();I.forEach(i=>{const[a,c]=k%2?[x(i+1),x(i)]:[x(i),x(i+1)];o.push([a,h(i)],[c,h(i)])});if(k<3){const X=k%2?-.79:.79;o.push([X,o[o.length-1][1]],[X,BITS[k+1][k%2?0:7]==='1'?BY(k+1)+.15:BY(k+1)])}});o.push([-.79,BY(3)],[-.79,YB],[1,YB]);return o};
// and now: it is still being drawn
const today=()=>bend([[-1,YB],[-.55,-.16],[-.10,.10],[.16,.48],[-.02,.80],[-.34,.70],[-.36,.36],[.02,.18],[.42,.34],[.62,.68],[.50,.94],[.26,.88],[.30,.60],[.62,.62],[1,1.06]],26);
// the pen starts and stops gently, and slows a little at a corner, the way a hand does
const pen=u=>{u=clip(u);return .45*u*u*(3-2*u)+.55*u};
/* Where the tip of the pen is. at(u): u is how much of the time has gone by, 0 to 1. q: how much of the line is drawn. lean: which way the handle gives, from the pen's sideways speed. */
const trail=(pts,d)=>{const n=pts.length,L=[0],W=[0];for(let i=1;i<n;i++){const a=pts[i-1],b=pts[i],c=pts[i+1],l=Math.hypot(b[0]-a[0],b[1]-a[1],b[2]-a[2]);let t=0;if(c){t=Math.abs(Math.atan2(c[1]-b[1],c[0]-b[0])-Math.atan2(b[1]-a[1],b[0]-a[0]));if(t>Math.PI)t=2*Math.PI-t}L.push(L[i-1]+l);W.push(W[i-1]+l+.018*Math.min(1.6,t))}
  const spot=u=>{const w=pen(u)*W[n-1];let a=0,b=n-1;while(b-a>1){const m=a+b>>1;W[m]<=w?a=m:b=m}const f=clip((w-W[a])/(W[b]-W[a]||1));return{q:mix(L[a],L[b],f)/L[n-1],x:mix(pts[a][0],pts[b][0],f),y:mix(pts[a][1],pts[b][1],f),z:mix(pts[a][2],pts[b][2],f)}};
  const m=Math.round(d*60),X=[...Array(m+1)].map((_,i)=>spot(i/m).x),lean=X.map((_,i)=>{let s=0,z=0;for(let e=-54;e<=54;e+=3){const g=Math.exp(-.5*(e/20)**2),k=i+e;if(k>0&&k<=m)s+=g*(X[k]-X[k-1])*60;z+=g}return .13*Math.max(-1,Math.min(1,s/z/2.2))});
  return u=>{const o=spot(u),k=clip(u)*m,a=Math.min(m-1,k|0);o.lean=mix(lean[a],lean[a+1],k-a);return o}};
/* The tools, cut out of paper: one for each era. The tip is at 0,0 and the handle goes up. One unit is a tenth of the page's width.
   A tool is a pile of pieces, [colour, corners], and each piece lies on top of the one before it. */
const curve=(a,b,c,d,n=14)=>[...Array(n+1)].map((_,i)=>{const t=i/n,s=1-t;return[0,1].map(k=>s*s*s*a[k]+3*s*s*t*b[k]+3*s*t*t*c[k]+t*t*t*d[k])});
const frill=(p,h)=>p.map(([x,y],i)=>i%2?[x+h,y-Math.abs(h)*1.1]:[x,y]);   // the edge of a feather
const TIP=[.35,5.5],SHAFT=curve([.05,1.3],[.05,2.8],[.12,4.2],TIP);
const reed=[['#c79a58',[[-.13,.5],[.10,.62],[.19,1],[.19,4.5],[-.19,4.6],[-.19,.9]]],['#a97c40',[[.05,.6],[.10,.62],[.19,1],[.19,4.5],[.05,4.53]]],...[1.9,3.4].map(y=>['#8b6330',[[-.23,y],[.23,y-.02],[.23,y+.10],[-.23,y+.12]]]),['#5b3c1f',[[0,0],[-.135,.52],[.105,.64]]],['#c79a58',[[-.012,.2],[.012,.2],[.02,.56],[-.02,.55]]]];
const quill=[['#fffdf6',[...frill(curve([-.02,1.35],[-.95,1.8],[-1.0,3.7],TIP,24),-.06),...SHAFT.slice().reverse()]],['#8ea6b0',[...SHAFT,...frill(curve(TIP,[1.15,4.1],[.98,2.1],[.08,1.4],24),.06)]],['#f0dfbd',[[.18,2.9],[.80,3.66],[.84,3.44]]],['#f0dfbd',[[.12,2.2],[.66,2.86],[.70,2.66]]],['#e9d5b4',[[-.02,2.2],[-.62,2.86],[-.58,3.04]]],
  ['#8a6238',[...curve([-.06,.48],[-.035,2],[.015,3.8],[.33,5.2]),...curve([.36,5.2],[.14,3.8],[.10,2],[.07,.48])]],['#46362a',[[0,0],[-.07,.52],[.08,.52]]]];
const steel=[['#7a2f34',[[-.19,1.5],[.19,1.5],[.21,2.2],[.08,5],[-.08,5],[-.21,2.2]]],['#5d2026',[[.05,1.5],[.19,1.5],[.21,2.2],[.08,5],[.02,5]]],['#98a3a6',[[0,0],[-.2,.62],[-.13,1.2],[.13,1.2],[.2,.62]]],['#74838a',[[0,0],[.2,.62],[.13,1.2],[0,1.2]]],['#33505f',[[-.014,.12],[.014,.12],[.024,.66],[-.024,.66]]],['#c0a060',[[-.17,1.1],[.17,1.1],[.20,1.55],[-.20,1.55]]]];
const fountain=[['#e7b04d',[[0,0],[-.2,.55],[-.15,1],[.15,1],[.2,.55]]],['#b9822c',[[0,0],[.2,.55],[.15,1],[0,1]]],['#6d4a13',[[-.014,.12],[.014,.12],[.024,.52],[-.024,.52]]],['#26363a',[[-.17,.9],[.17,.9],[.29,1.6],[.29,4.4],[.2,4.7],[-.2,4.7],[-.29,4.4],[-.29,1.6]]],['#3d5a68',[[-.17,.9],[-.05,.9],[-.12,1.6],[-.12,4.7],[-.2,4.7],[-.29,4.4],[-.29,1.6]]],['#e7b04d',[[-.3,2.3],[.3,2.3],[.3,2.47],[-.3,2.47]]]];
const pencil=[['#ecd0a2',[[0,0],[-.25,.85],[-.25,1],[.25,1],[.25,.85]]],['#2a2a2a',[[0,0],[-.075,.26],[.075,.26]]],['#e0a43a',[[-.25,.8],[-.13,.92],[0,.8],[.13,.92],[.25,.8],[.25,4.12],[-.25,4.12]]],['#c48623',[[.10,.89],[.13,.92],[.25,.8],[.25,4.12],[.10,4.12]]],['#efbf62',[[-.25,.8],[-.13,.92],[-.10,.89],[-.10,4.12],[-.25,4.12]]],['#c26a66',[[-.25,4.45],[.25,4.45],[.25,4.85],[.17,4.97],[-.17,4.97],[-.25,4.85]]],['#9aa5a8',[[-.27,4.08],[.27,4.08],[.27,4.5],[-.27,4.5]]]];
const cursor=[['#26363a',[[-.02,.10],[-.13,-2.42],[.42,-1.96],[.73,-2.55],[1.30,-2.30],[1.02,-1.64],[1.72,-1.56]]],['#fffaf0',[[.06,-.20],[.02,-2.10],[.47,-1.72],[.80,-2.35],[1.10,-2.21],[.82,-1.52],[1.40,-1.46]]]];
const tool=(P,s)=>{const pos=[],col=[],uv=[],idx=[];P.forEach(([c,p],l)=>{const k=new THREE.Color(c),o=pos.length/3;for(const[x,y]of p){pos.push(x*s,y*s,.0035*l);col.push(k.r,k.g,k.b);uv.push(.5+x*s/2,.5+y*s/2.83)}for(const f of THREE.ShapeUtils.triangulateShape(p.map(q=>new THREE.Vector2(...q)),[]))idx.push(...f.map(i=>i+o))});
  const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(pos,3));g.setAttribute('color',new THREE.Float32BufferAttribute(col,3));g.setAttribute('uv',new THREE.Float32BufferAttribute(uv,2));g.setAttribute('normal',new THREE.Float32BufferAttribute(pos.map((_,i)=>i%3===2?1:0),3));g.setIndex(idx);return g};
const TOOLS=[[reed,.155],[quill,.165],[steel,.15],[fountain,.15],[pencil,.15],[cursor,.12]];
const WHO=[['c. 300 BC','Proof','Euclid',0xf0dfbd],['1600s and 1700s','Calculus','Newton, Leibniz, Euler',0xf3e5cb],['1800s','The explosion','Gauss, Galois, Riemann',0xf5ebd8],['1870s on','Formalization','Cantor, then Hilbert',0xf6eee0],['1930s and 40s','The computer','Turing, von Neumann',0xf7f2e9],['now','Computation','still being drawn',0xfbf8f2]];
export function eras({PW,PH}){
  const G=new THREE.Group();G.visible=false;const zf=(x,y)=>.02*Math.sin(y*1.7+x)+.02*x*x,D=Math.PI,GAR=0x9c2f36;
  const geo=new THREE.PlaneGeometry(PW,PH,8,10);{const q=geo.attributes.position;for(let i=0;i<q.count;i++)q.setZ(i,zf(q.getX(i),q.getY(i)));geo.computeVertexNormals()}
  const S=WHO.map(([date,name,line,tint],k)=>{const g=new THREE.Group(),bl={value:0},w=640,h=906,X=x=>(x/PW+.5)*w,Y=y=>(.5-y/PH)*h;
    const pic=tex(canvas(w,h,x=>{x.fillStyle='#fff';x.fillRect(0,0,w,h);x.textAlign='center';const dot=(p,r,c)=>{x.fillStyle=c;x.beginPath();x.arc(X(p[0]),Y(p[1]),r,0,7);x.fill()};
      if(k===1){x.strokeStyle='#33505f';x.lineWidth=2.5;x.globalAlpha=.55;x.beginPath();x.moveTo(X(-.92),Y(RC[1]));x.lineTo(X(.84),Y(RC[1]));x.moveTo(X(RC[0]),Y(.12));x.lineTo(X(RC[0]),Y(.92));x.stroke();x.globalAlpha=1;dot(RC,7,'#33505f')}if(k===3)for(let i=0;i<6;i++)for(let j=0;j<6;j++)dot(CD(i,j),i+j<6?8:5,i+j<6?'#33505f':'#b9c3c6');
      if(k===4){x.fillStyle='#8a979c';x.font='500 24px "IBM Plex Sans"';BITS.forEach((b,r)=>[...b].forEach((c,i)=>x.fillText(c,X(-.70+.175*(i+.5)),Y(BY(r)-.105))))}
      x.strokeStyle='#22302f';x.globalAlpha=.25;x.lineWidth=2;x.beginPath();x.moveTo(X(-.72),Y(-.46));x.lineTo(X(.72),Y(-.46));x.stroke();x.globalAlpha=1;
      x.fillStyle='#8f2f35';x.font='500 40px "IBM Plex Sans"';x.fillText(date,w/2,Y(-.66));x.fillStyle='#1e2b2a';x.font='500 74px "Source Serif 4"';x.fillText(name,w/2,Y(-.92));x.fillStyle='#44524f';x.font='400 41px "Source Serif 4"';x.fillText(line,w/2,Y(-1.14))}));pic.generateMipmaps=true;pic.minFilter=THREE.LinearMipmapLinearFilter;
    const m=new THREE.Mesh(geo,paper({slots:{tP:{value:pic},bl},body:'if(gl_FrontFacing&&bl<.5)ink*=mix(vec3(1.),texture2D(tP,z).rgb,.95);'}));m.castShadow=m.receiveShadow=true;m.frustumCulled=false;
    const pts=even([euclid,calculus,riemann,cantor,neumann,today][k]()).map(([x,y])=>[x,y,zf(x,y)+.012]),L=ink(pts,{color:GAR,width:.024,min:1.2,press:.25,near:0});g.add(m,L);G.add(g);return{g,m,L,pts,bl,tint:new THREE.Color(tint),tip:trail(pts,ERAS[k].d)}});
  const wood=paper({color:0xffffff,vertexColors:true,glow:.4,transparent:true}),kit=TOOLS.map(([p,z],k)=>{const m=new THREE.Mesh(tool(p,z),wood);m.castShadow=true;m.frustumCulled=false;m.renderOrder=9;m.rotation.order='ZXY';G.add(m);return m});const PAGE=new THREE.Color(0xfaf6ef),tp=V();
  // o: where the big page rests. k: how far everything has to shrink to fit. u: the sheets leave the pile, x: they gather again (both 0 to 1)
  return{G,update(T,t,{u,x,yaw,k,big,fin}){
    S.forEach((s,i)=>{const w0=ERAS[i],a=w0.a,z_=ERAS[i+1]?ERAS[i+1].a-BACK:ERAS_END-AWAY,f=smooth(a,a+FWD,T)*(1-smooth(z_,z_+AWAY,T))*(1-fin),at=s.tip((T-w0.s)/w0.d),d=i===5&&fin>.5?1:at.q,turn=mix(smooth(a-1,a+.35,T),1,fin),c=i%3,r=i/3|0;
      const dl=smooth(.10*i,.5+.10*i,u)*(1-smooth(.08*i,.55+.08*i,x)),n=x>0?i:5-i,sc=mix(big*(x>0?mix(1,1.04,x):1),k*.47,dl),z0=(x>0?i:5-i)*.03*(1-dl),sy=yaw-D*(1-turn),bk=Math.cos(sy)<0;s.bl.value=bk?1:0;s.m.rotation.y=bk?D:0;
      s.g.position.set(k*1.02*(c-1)*dl+z0*Math.sin(yaw),k*1.42*(.5-r)*dl+.02*Math.sin(t*.8+i*1.3)*dl,z0*Math.cos(yaw)+.25*Math.sin(D*dl)*(1+.2*n));
      const F=f*(1-smooth(0,.35,x));s.g.position.multiplyScalar(1);s.g.position.lerp(tp.set(0,.012*Math.sin(t*.8),.62),F);s.g.scale.setScalar(mix(sc,.93,F));
      s.g.rotation.set(.02*Math.sin(t*.6+i*2)*dl,sy+.03*Math.sin(t*.5+i*1.7)*dl,(i%2?.012:-.014)*dl*(1-F));
      s.m.material.color.copy(PAGE).lerp(s.tint,turn);const w=s.g.scale.x;s.L.u.to.value=d;s.L.u.w.value=.024*w;s.L.visible=d>0;s.L.u.o.value=(x>0?(i<5?1-smooth(0,.13,x):1):smooth(.62,.92,dl))*(i===5&&at.q<1?Math.abs(1-2*fin):1);s.L.visible=s.L.visible&&s.L.u.o.value>.01;
});
    // the tools. each one comes in from the right, touches the page, draws, and lifts off again. the tip follows the line, and the handle only leans a little
    kit.forEach((m,i)=>{const w=ERAS[i],s=S[i],r=T-w.s,q=r-w.d,now=i===5,here=smooth(-.95,-.02,r),gone=smooth(.06,now?1.5:1.05,q),on=smooth(-.95,-.55,r)*(1-smooth(now?.75:.55,now?1.5:1.05,q))*(1-smooth(0,.5,fin));
      m.visible=on>.004&&x<.05;if(!m.visible)return;const p=s.tip(r/w.d),away=1-here+gone,z=s.g.scale.x;
      m.position.set(p.x+(now?.75*gone+1.1*(1-here):1.1*away),p.y+(now?.75*gone+.45*(1-here):.45*away),p.z+.012+.34*Math.sin(Math.min(1,away)*Math.PI/2)).multiplyScalar(z).applyQuaternion(s.g.quaternion).add(s.g.position);
      m.rotation.set(now?-.10:.26,0,now?0:-(mix(.62,.26,smooth(.30,.95,p.x))+p.lean+.10*away));m.scale.setScalar(z*on)});}}}
/* A map in three columns. Folded, only the middle one shows. w: 0 folded, 1 open. */
export function foldmap({PW,PH,wave,slots,body}){
  const G=new THREE.Group();G.visible=false;const mat=paper({slots,body}),W=PW/3,P=[-1,0,1].map(s=>{const g=new THREE.PlaneGeometry(W,PH,4,12),q=g.attributes.position,uv=g.attributes.uv,z=[],px=s*W/2;for(let i=0;i<q.count;i++){const X=q.getX(i)+s*W,Y=q.getY(i);uv.setXY(i,X/PW+.5,Y/PH+.5);z.push(wave(X,Y));q.setX(i,X-px)}
    const m=new THREE.Mesh(g,mat);m.castShadow=m.receiveShadow=true;m.frustumCulled=false;const h=new THREE.Group();h.position.x=px;h.add(m);G.add(h);return{s,g,q,z,h}});let was=-1;
  return{G,open(w){if(w!==was){was=w;for(const c of P){for(let i=0;i<c.z.length;i++)c.q.setZ(i,c.z[i]*w);c.q.needsUpdate=true;c.g.computeVertexNormals()}}for(const c of P)if(c.s){const a=c.s<0?smooth(0,.80,w):smooth(.18,1,w);c.h.rotation.y=c.s*Math.PI*(c.s<0?.985:.970)*(1-a);c.h.position.z=0}}}}
