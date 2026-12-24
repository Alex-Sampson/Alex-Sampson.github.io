// A blank sphere, an atlas, and the pages between them. The pages fly out of the book until the sphere is covered;
// then two that overlap are peeled off, laid side by side, and compared. Everything is computed from the charts themselves.
// Page alpha is a stereographic projection. Page beta is plain longitude and latitude. The rest are stereographic too.
import {THREE,clip,mix,smooth,V,D,paper,ink,raw,tex,canvas} from './kit.js';import {ATLAS} from './pace.js';
const HB=38,B0=[16,-80],stereo=(a0,o0,half,roll=0)=>{const H=2*Math.tan(half/2*D),b=a0*D,cr=Math.cos(roll*D),sr=Math.sin(roll*D);return{
  to:(la,lo)=>{const a=la*D,l=(lo-o0)*D,k=2/Math.max(.02,1+Math.sin(b)*Math.sin(a)+Math.cos(b)*Math.cos(a)*Math.cos(l))/H,x=k*Math.cos(a)*Math.sin(l),y=k*(Math.cos(b)*Math.sin(a)-Math.sin(b)*Math.cos(a)*Math.cos(l));return[x*cr+y*sr,-x*sr+y*cr]},
  from:(u,v)=>{const x=(u*cr-v*sr)*H,y=(u*sr+v*cr)*H,r=Math.hypot(x,y)||1e-9,c=2*Math.atan(r/2);return[Math.asin(Math.max(-1,Math.min(1,Math.cos(c)*Math.sin(b)+y*Math.sin(c)*Math.cos(b)/r)))/D,o0+Math.atan2(x*Math.sin(c),r*Math.cos(b)*Math.cos(c)-y*Math.sin(b)*Math.sin(c))/D]}}};
const A=stereo(46,-98,33);
export const toA=A.to,fromA=A.from,toB=(la,lo)=>[(((lo-B0[1]+540)%360)-180)/HB,(la-B0[0])/HB],fromB=(x,y)=>[B0[0]+y*HB,B0[1]+x*HB];
// the other pages: centre, turn. Chosen so that together with alpha and beta nothing is left bare (checked at 60,000 points; most lie on two pages)
export const REST=[[-48,148,8],[30,4,8],[-36,-4,8],[24,100,8],[-48,-100,-14],[18,-180,-14],[72,92,-14],[-12,-20,-14],[-18,68,-14],[-12,-148,-14],[-72,76,8],[18,-12,-14],[0,132,8],[6,36,8],[30,172,-14],[6,-164,8]],HALF=37;
const inside=q=>Math.max(Math.abs(q[0]),Math.abs(q[1]))<1;
// seconds after arriving, on a clock that runs ATLAS times slower (pace.js). LEAVE: when each page leaves the book, FLY: how long it is in the air. the crossing repeats: [start, period]
export const FLY=1.5,FLY2=1.6,LEAVE=[2.65,2.98,3.31,3.82,4.15,4.48,5.17,5.5,5.83,6.7,7.03,7.54,7.87,8.25,8.53,8.86,9.76,10.66],MEET=12.02,CHART_LOOP=[4.9,9.6];
// each flight: how far it swings to one side, how far out, and how high it hangs before landing; first on wide screens, then on tall ones.
// Found by search, so that no page touches another, the book or the sphere
export const LANE=[[[-1.7,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2],[4.69,0,0.12],[0,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2],[-2.7,0.22,0.88],[-1,0.4,0.4],[1.7,0.4,1.2],[0,0.4,1.2],[-0.5,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2],[-0.5,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2]],[[-0.5,0.4,1.2],[0,0.4,1.2],[2.57,1.21,0.34],[-0.5,2.98,0.41],[-4.28,0,0.68],[0,0.4,1.2],[-1.05,0.16,0.48],[0,0.4,1.2],[2.82,2.72,0.96],[-0.5,0.4,1.2],[2.6,1.9,0.4],[0,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2],[0,0.4,1.2]]];
export function charts({map,globe,ll,GR,center,scene}){
  const G=new THREE.Group(),skin=new THREE.Group();scene.add(G);globe.add(skin);G.visible=skin.visible=false;
  const LIT={value:0},S=1.22,C_=h=>new THREE.Color(h),RED=C_(0xb4262f),BLUE=C_(0x1f5fa8),PURPLE=C_(0x6d2a9c),HUES=[0x3f8a66,0xc4922c,0x2f9296,0x8d9a3a,0x9a7f66].map(C_);
  /* the blank sphere */
  const ball=new THREE.Mesh(new THREE.SphereGeometry(GR,96,64),paper({color:0xfbf7ee,glow:.12,bump:.8}));ball.castShadow=ball.receiveShadow=true;skin.add(ball);ball.name='sphere';
  /* the atlas. x runs along the page from the spine, z toward the reader */
  const W=2.66,H=2.84,TH=.34,BD=.05,book=new THREE.Group(),R_=new THREE.Group(),L_=new THREE.Group();G.add(book);book.add(R_,L_);
  const cloth=new THREE.Color(0x7a2830),cover=tex(canvas(900,960,(x,w,h)=>{x.fillStyle='#7a2830';x.fillRect(0,0,w,h);for(let i=0;i<9000;i++){x.fillStyle=`rgba(${i%2?'255,220,200':'20,0,0'},.035)`;x.fillRect(Math.random()*w,Math.random()*h,i%3?14:2,i%3?2:14)}
    x.strokeStyle=x.fillStyle='#e9cf97';x.lineWidth=5;x.strokeRect(58,54,w-116,h-108);x.lineWidth=2;x.strokeRect(74,70,w-148,h-140);x.textAlign='center';x.font='600 132px "Source Serif 4",serif';x.letterSpacing='22px';x.fillText('ATLAS',w/2+11,300);x.letterSpacing='0px';
    x.lineWidth=5;const X=w/2,Y=590,r=190;x.beginPath();x.arc(X,Y,r,0,7);x.stroke();x.lineWidth=3;for(const k of[.34,.72]){x.beginPath();x.ellipse(X,Y,r*k,r,0,0,7);x.stroke()}x.beginPath();x.moveTo(X,Y-r);x.lineTo(X,Y+r);x.stroke();for(const k of[-.6,-.3,0,.3,.6]){const c=Math.sqrt(1-k*k)*r;x.beginPath();x.moveTo(X-c,Y+k*r);x.lineTo(X+c,Y+k*r);x.stroke()}}),true);
  const bm=paper({color:cloth,glow:0}),board=()=>new THREE.BoxGeometry(W+.10,H+.14,BD).translate((W+.10)/2,0,0),edgeX=paper({color:0xf3ead8,glow:0,body:'ink*=.74+.26*vn(vec3(z.x*34.,z.y*1.5,1.));'}),edgeY=paper({color:0xf3ead8,glow:0,body:'ink*=.74+.26*vn(vec3(z.x*1.5,z.y*34.,1.));'}),
    face=(flip)=>paper({color:0xfaf5ea,glow:0,body:`float s=${flip?'1.-z.x':'z.x'};ink*=1.-.50*exp(-s*${(W/.13).toFixed(1)});vec2 q=vec2(s*${W.toFixed(2)}-1.33,(z.y-.5)*${H.toFixed(2)});float f=max(abs(q.x),abs(q.y))-1.235;ink*=mix(vec3(1.),vec3(.70,.66,.60),(1.-smoothstep(.004,.012,abs(f)))*.8);`}),
    block=(top)=>{const f=face(top<0),m=new THREE.Mesh(new THREE.BoxGeometry(W,H,1).translate(W/2,0,.5*top),[edgeX,edgeX,edgeY,edgeY,f,f]);m.castShadow=m.receiveShadow=true;return m};
  const rb=new THREE.Mesh(board(),bm),lb=new THREE.Mesh(board(),[bm,bm,bm,bm,paper({map:cover,glow:0}),bm]),rt=block(1),lt=block(-1),spine=new THREE.Mesh(new THREE.BoxGeometry(.06,H+.14,1),bm);rb.position.z=-BD/2;lb.position.z=BD/2;for(const m of[rb,lb,spine])m.castShadow=m.receiveShadow=true;rb.name=lb.name='cover';rt.name=lt.name='block';spine.name='spine';R_.add(rb,rt);L_.add(lb,lt);book.add(spine);
  const ar_=new THREE.Object3D(),al_=new THREE.Object3D();al_.rotation.y=Math.PI;R_.add(ar_);L_.add(al_);
  // leaves on their way across the spine. A leaf is a curve; its two prints ride on it
  const NL=3,SG=14,lm=paper({color:0xfbf6ec,glow:.25}),leaves=[...Array(NL)].map(()=>{const m=new THREE.Mesh(new THREE.PlaneGeometry(W,H,SG,1),lm);m.receiveShadow=true;m.frustumCulled=false;m.visible=false;m.name='leaf';m.X=new Float32Array(SG+1);m.Z=new Float32Array(SG+1);book.add(m);return m});
  const LEAN=.16,bend=(m,k,z,v)=>{const a=mix(v,Math.PI-v,k),c=1.15*Math.sin(Math.PI*k),q=m.geometry.attributes.position;let x=0,y=z;for(let i=0;i<=SG;i++){m.X[i]=x;m.Z[i]=y;for(const j of[0,1])q.setXYZ(j*(SG+1)+i,x,j?-H/2:H/2,y);const h=a-c*(i/SG)*(1-.35*k);x+=Math.cos(h)*W/SG;y+=Math.max(-.02,Math.sin(h))*W/SG}q.needsUpdate=true;m.geometry.computeVertexNormals()};
  // side 1: printed on the front, seen before the leaf turns. side -1: on the back, seen after
  const ride=(q,m,side,M)=>{q.t=-1;q.put(k=>{const o=q.own[k],u=clip((1.33+side*o[0]*S)/W)*(SG-1e-3),i=Math.floor(u),f=u-i,dx=m.X[i+1]-m.X[i],dz=m.Z[i+1]-m.Z[i],l=Math.hypot(dx,dz)||1;return w.set(m.X[i]+dx*f-side*dz/l*.014,o[1]*S,m.Z[i]+dz*f+side*dx/l*.014).applyMatrix4(M)})};
  // o: how far open. f: the share of the pages that lie on the left
  const setBook=(o,f)=>{const a=Math.PI*o,tl=TH*f,tr=TH*(1-f),v=LEAN*smooth(.7,1,o);R_.rotation.y=-v;L_.rotation.y=-(a-v);L_.position.z=TH*(1-smooth(0,1,o))+.16*smooth(.01,.10,o)*(1-smooth(.5,1,o));rt.scale.z=Math.max(.001,tr);lt.scale.z=Math.max(.001,tl);lt.visible=tl>.004;ar_.position.set(1.33,0,tr+.022);al_.position.set(1.33,0,-tl-.022);const d=TH*(1-smooth(.1,.9,o))+2*BD;spine.scale.z=d;spine.position.set(-.02,0,d/2-BD)};
  const E=new THREE.Euler(),place=(x,y,z,rx,ry,rz,s,o)=>{book.position.set(x,y,z);book.rotation.set(rx,ry,rz);book.scale.setScalar(s);book.updateMatrix();book.translateX(-(1-o)*W/2*s)};
  const BIG=[center[0],center[1]-3.10,.30,-.07,0,0,1];
  setBook(1,.5);place(...BIG,1);G.updateMatrixWorld(true);const un=m=>{const p=V(),q=new THREE.Quaternion(),s=V();m.decompose(p,q,s);return new THREE.Matrix4().compose(p,q,V(1,1,1))},MA=un(al_.matrixWorld),MB=un(ar_.matrixWorld),on=(M,q,z=0)=>V(q[0]*S,q[1]*S,z).applyMatrix4(M);
  /* a page: its own straight grid, the map printed on it and, when asked, the overlap picked out */
  const FAR=()=>[9,9],sheet=(from,other,hue,n,only,r)=>{const N=(n+1)**2,uv=new Float32Array(N*2),c=new Float32Array(N*2),o=new Float32Array(N*2),dir=[],id=[],own=[],oth=[],lon=from(0,0)[1];
    for(let j=0;j<=n;j++)for(let i=0;i<=n;i++){const k=j*(n+1)+i,q=[2*i/n-1,2*j/n-1];let[la,lo]=from(...q);const t=other(la,lo);lo=lon+(((lo-lon+540)%360)+360)%360-180;uv.set([(lo+180)/360,(la+90)/180],2*k);c.set(q,2*k);o.set(t,2*k);dir.push(ll(la,lo,1));own.push(q);oth.push(t);if(i<n&&j<n)id.push(k,k+1,k+n+1,k+1,k+n+2,k+n+1)}
    const g=new THREE.BufferGeometry(),At=(k,a,m)=>g.setAttribute(k,new THREE.BufferAttribute(a,m));At('position',new Float32Array(N*3),3);At('normal',new Float32Array(N*3),3);At('uv',uv,2);At('cc',c,2);At('oc',o,2);g.setIndex(id);
    const slots={hue:{value:hue},hue2:{value:hue===BLUE?RED:BLUE},pur:{value:PURPLE},op:{value:1},only:{value:only?1:0},grid:{value:1},tint:{value:.05},fade:{value:.15},keep:{value:1},edge:{value:only?.045:hue===RED||hue===BLUE?.088:0},mark:{value:only?1:0},lit:LIT},m=new THREE.Mesh(g,paper({map,slots,glow:.1,bump:.5,head:'attribute vec2 cc,oc;varying vec2 vC,vO;',vert:'vC=cc;vO=oc;',body:`
      float mo=max(abs(vO.x),abs(vO.y)),mc=max(abs(vC.x),abs(vC.y)),lap=step(mo,1.)*mark,e=1.-mc+.024*(vn(vec3(vC*40.,2.))-.5)+.009*(vn(vec3(vC*120.,5.))-.5),torn=.026+.026*vn(vec3(vC*24.,9.))+.007*vn(vec3(vC*95.,4.));
      if(e<.004||(only>.5&&mo>1.))discard;
      vec3 pg=vec3(.95,.91,.83),own=mix(hue,pur,lap),mp=diffuseColor.rgb;
      // near the poles the map pinches; there, use a smoothed copy of it
      mp=mix(mp,texture2D(map,vUv,5.5).rgb,smoothstep(.40,.45,abs(vUv.y-.5)));
      // the painted map, a touch richer; the shared part stays bright, the rest steps back
      float lu=dot(mp,vec3(.3,.6,.1));mp=max(vec3(0.),mix(vec3(lu),mp,1.18));
      diffuseColor.rgb=mix(pg,mix(mp,own*(.45+1.1*lu),lap*tint),mix(1.-fade*mark,1.,lap)*keep);
      vec2 u=vC*4.,fg=abs(fract(u-.5)-.5)/max(fwidth(u),vec2(1e-5));float gr=1.-smoothstep(.5,1.5,min(fg.x,fg.y));
      diffuseColor.rgb=mix(diffuseColor.rgb,hue,gr*mix(.42,.72,lap)*grid);
      diffuseColor.rgb=mix(diffuseColor.rgb,hue2,lap*smoothstep(.930,.936,mo));
      // a coloured line on the two pages that are compared; then the tear: a pale, ragged rim where the printed layer came away
      if(edge>0.)diffuseColor.rgb=mix(hue,diffuseColor.rgb,smoothstep(edge,edge+.006,1.-mc));
      if(only<.5){float in_=smoothstep(torn,torn+.006,e);diffuseColor.rgb=mix(pg*(.93+.10*vn(vec3(vC*150.,7.)))*mix(.90,1.,smoothstep(.0,.012,abs(e-torn))),diffuseColor.rgb,in_);}
      if(!gl_FrontFacing)diffuseColor.rgb=mix(pg,hue,.22);
      diffuseColor.a*=op;totalEmissiveRadiance+=diffuseColor.rgb*lit;`,transparent:true}));
    const f=m.material.onBeforeCompile;m.material.onBeforeCompile=s=>{f(s);s.fragmentShader='varying vec2 vC,vO;'+s.fragmentShader};m.frustumCulled=false;m.receiveShadow=!only;
    // the page in its own frame, touching the sphere at its centre
    const d=ll(...from(0,0),1),e1=ll(...from(.01,0),1).sub(ll(...from(-.01,0),1)).normalize(),e2=V().crossVectors(d,e1),fr=new THREE.Matrix4().makeBasis(e1,e2,d),qf=new THREE.Quaternion().setFromRotationMatrix(fr),qi=qf.clone().invert(),crv=dir.map(v=>v.clone().sub(d).multiplyScalar(r).applyQuaternion(qi));
    const pos=g.attributes.position,put=fn=>{for(let k=0;k<N;k++){const v=fn(k);pos.array[3*k]=v.x;pos.array[3*k+1]=v.y;pos.array[3*k+2]=v.z}pos.needsUpdate=true;g.computeVertexNormals()};
    return{m,dir,own,oth,put,u:slots,d,qf,crv,r,t:-1}};
  const pages=REST.map(([a,b,t],i)=>sheet(stereo(a,b,HALF,t).from,FAR,HUES[(i*2)%5],18,false,GR*(1.008+.0018*i))),pa=sheet(fromA,toB,RED,40,false,GR*1.0385),pb=sheet(fromB,toA,BLUE,40,false,GR*1.0415),all=[...pages,pa,pb];
  all.forEach((q,i)=>{skin.add(q.m);q.m.renderOrder=1+i*.01;q.m.name='page '+(q===pa?'A':q===pb?'B':i);q.left=i%2===0;q.lane=[LANE[0][i],LANE[1][i]];q.lane2=q===pa?[.5,.3,1.2]:[-.5,.3,1.2];q.tw=(i%2?1:-1)*(.5+.13*(i%5))});pa.peel=q=>(1+.5*q[0]-.5*q[1])/2;pb.peel=q=>(1-.5*q[0]+.5*q[1])/2;
  // t=0: on the sphere. t=1: flat in the book. In between it lets go at one side, swings around the sphere and turns to face the reader
  const inv=new THREE.Matrix4(),lm4=new THREE.Matrix4(),bp=V(),bq=new THREE.Quaternion(),bs=V(),c=V(),q0=new THREE.Quaternion(),q1=new THREE.Quaternion(),ax=V(),w=V(),w2=V(),I_=new THREE.Quaternion(),Z=V(0,0,1);
  const arc=(p,q,s,out)=>{const o=Math.acos(Math.max(-1,Math.min(1,p.dot(q)))),n=Math.sin(o);return n<1e-4?out.copy(q):out.copy(p).multiplyScalar(Math.sin((1-s)*o)/n).addScaledVector(q,Math.sin(s*o)/n)},a0=V(),mid=V(),t1=V(),t2=V();
  let upright=0;const lay=(q,t,wild)=>{if(t===0&&q.t===0)return;q.t=t;if(t===0){q.put(k=>w.copy(q.dir[k]).multiplyScalar(q.r));return}
    lm4.multiplyMatrices(inv,(q.left?al_:ar_).matrixWorld).decompose(bp,bq,bs);const u=1-t,s=S*bs.x,run=smooth(.16,.82,u),down=smooth(.66,1,u),turn=smooth(.20,.74,u),h=Math.sin(Math.PI*turn),lane=wild?q.lane[upright]:q.lane2;
    // straight up off the page, around the sphere at a distance, then straight down onto it
    a0.copy(bp).addScaledVector(w.copy(Z).applyQuaternion(bq),1.35*smooth(0,.36,u));const r0=a0.length();a0.divideScalar(r0);
    ax.crossVectors(a0,q.d);if(ax.lengthSq()<1e-4)ax.set(0,1,0);ax.normalize();mid.copy(a0).add(q.d);if(mid.lengthSq()<.02)mid.copy(ax);mid.normalize().addScaledVector(ax,lane[0]).normalize();
    arc(a0,mid,run,t1);arc(mid,q.d,run,t2);arc(t1,t2,run,c).normalize().multiplyScalar(mix(r0,q.r+lane[2],run)+lane[1]*Math.sin(Math.PI*run)-lane[2]*down);
    q0.copy(bq).slerp(q.qf,turn);if(wild)q0.multiply(q1.setFromAxisAngle(Z,q.tw*h));
    q.put(k=>{const o=q.own[k],a=!wild?q.peel(o):1-.6*Math.hypot(o[0],o[1]),g=.30*(1-a)+(lane[2]<1?.12:0),f=smooth(g,g+.42,t);w.copy(q.crv[k]).lerp(w2.set(o[0]*s,o[1]*s,0),f);w.z+=h*(.10*Math.sin(o[0]*2.4+o[1]*1.3+t*8+q.tw*5)+.08*o[0]*o[0])+down*f*(wild?.1*lane[2]:.10+.75*Math.max(0,a-.25)**1.6);return w.applyQuaternion(q0).add(c)})};
  // prints on the fronts of the turning leaves; the first three pages to fly from the left arrive on their backs
  const rk=[0,0,0],fronts=[3,9,13].map((i,j)=>{const[a,b,t]=REST[i],q=sheet(stereo(a,b,HALF,t).from,FAR,HUES[(j*2+1)%5],18,false,GR);skin.add(q.m);q.m.renderOrder=.9;q.m.name='front '+j;return q});
  // what the overlap looks like on the sphere once the pages are off
  const bit=sheet(fromA,toB,RED,72,true,GR),lap=sheet(fromA,toB,RED,48,true,GR*1.040),gh=[sheet(fromA,FAR,RED,30,false,GR*1.036),sheet(fromB,FAR,BLUE,30,false,GR*1.038)];G.add(bit.m);bit.m.renderOrder=4;bit.m.name='overlap piece';[...gh,lap].forEach((q,i)=>{q.put(k=>w.copy(q.dir[k]).multiplyScalar(q.r));q.m.renderOrder=2+i*.1;skin.add(q.m)});lap.u.grid.value=0;gh.forEach(q=>q.u.keep.value=.30);
  // one trip that never leaves the overlap: Denver, Chicago, Tallahassee, Mexico City
  const leg=(a,b,n)=>{const p=ll(...a,1),q=ll(...b,1),o=p.angleTo(q);return[...Array(n)].map((_,i)=>{const s=i/n;return p.clone().multiplyScalar(Math.sin((1-s)*o)/Math.sin(o)).add(q.clone().multiplyScalar(Math.sin(s*o)/Math.sin(o)))})},TLH=[30.44,-84.28],STOPS=[[39.74,-104.99],[41.88,-87.63],TLH,[19.43,-99.13]],way=[...STOPS.slice(1).flatMap((q,i)=>leg(STOPS[i],q,40)),ll(...STOPS[3],1)],geo=way.map(v=>[Math.asin(clip((v.y+1)/2)*2-1)/D,Math.atan2(v.x,v.z)/D]);
  const GA=geo.map(q=>toA(...q)),GB=geo.map(q=>toB(...q));if(![...GA,...GB].every(q=>inside([q[0]*1.1,q[1]*1.1])))console.error('the route leaves the overlap');
  const dot=(parent,p,r,color)=>{const m=new THREE.Mesh(new THREE.SphereGeometry(r,20,14),new THREE.MeshBasicMaterial({color}));m.position.copy(p);m.visible=false;parent.add(m);return m},line=(P,parent)=>{const l=ink(P,{color:0x1e2b2a,width:.040,press:.1});l.visible=false;parent.add(l);const d=dot(parent,P[0],.050,0x1e2b2a);return{P,l,d,at:(u,o)=>{const n=P.length-1,k=clip(u)*(n-1e-3),i=Math.floor(k);l.visible=o>.01&&u>0;l.u.o.value=o;l.u.to.value=u>=1?1:k/n;d.visible=l.visible;d.position.copy(P[i]).lerp(P[i+1],k-i);d.scale.setScalar(Math.max(.01,o))}}};
  const tr=[line(way.map(v=>v.clone().multiplyScalar(GR*1.056)),skin),line(GA.map(q=>on(MA,q,.03)),G),line(GB.map(q=>on(MB,q,.03)),G),line(GA.map(q=>on(MA,q,.05)),G)],cr=tr[3];cr.l.renderOrder=6;
  // Tallahassee, on the sphere and on each page
  const here=[dot(skin,ll(...TLH,GR*1.058),.062,0x8f2f35),dot(G,on(MA,toA(...TLH),.035),.062,0x8f2f35),dot(G,on(MB,toB(...TLH),.035),.062,0x8f2f35)];
  // arrows, drawn by pen
  const X=center[0],Y=center[1],arrow=(a,b,c,color)=>{const p=[...Array(41)].map((_,i)=>{const t=i/40;return a.clone().multiplyScalar((1-t)**2).addScaledVector(b,2*t*(1-t)).addScaledVector(c,t*t)}),d=c.clone().sub(p[34]).setZ(0).normalize(),h=s=>V(c.x-.17*(d.x*Math.cos(s)-d.y*Math.sin(s)),c.y-.17*(d.y*Math.cos(s)+d.x*Math.sin(s)),c.z),o={color,width:.034,press:.15},l=ink(p,o),t=ink([h(.5),c,h(-.5)],o);G.add(l,t);return(k,op)=>{l.visible=k>.002&&op>.01;t.visible=k>.97&&op>.01;l.u.to.value=k;l.u.o.value=t.u.o.value=op}};
  const ar=[arrow(V(X-1.52,Y-.62,.75),V(X-2.25,Y-.85,.8),V(X-2.32,Y-1.55,.8),0x8f2f35),arrow(V(X+1.52,Y-.62,.75),V(X+2.25,Y-.85,.8),V(X+2.32,Y-1.55,.8),0x2f6f9c),arrow(V(X-1.35,Y-4.56,.8),V(X,Y-5.10,.8),V(X+1.35,Y-4.56,.8),0x1e2b2a)];
  // where the sphere and the book wait in the first scene
  const spot=tall=>tall?[X,8.0,-.3]:[X+1.66,7.62,-.8];
  // the finished globe, every page in place. the same one comes back whenever the talk needs a world. lit: how much it glows by itself, at night.
  const rest=lit=>{LIT.value=lit;for(const q of all){q.u.edge.value=0;q.u.grid.value=.6}skin.visible=true;G.visible=false;for(const q of all){q.m.visible=true;q.m.castShadow=false;q.u.op.value=1;q.u.mark.value=0;q.u.fade.value=.15;lay(q,0)}for(const q of[...fronts,...gh,lap,bit])q.m.visible=false;tr.forEach(q=>q.at(0,0));here.forEach(d=>d.visible=false)};
  return{G,skin,MA,MB,on,spot,rest,mid:(from,x=0,y=0,r=GR*1.09)=>{const v=ll(...from(x,y),r);return skin.localToWorld(v).toArray()},
    // p: raw film position between 5 and 9. T6, T: seconds since arriving at each of the two scenes
    update(p,T6,T,tall,t,pile){upright=+tall;LIT.value=0;for(const q of all){q.u.edge.value=q===pa||q===pb?.088:0;q.u.grid.value=1}skin.visible=p<9;const show=p>5.24&&p<6.95;G.visible=show;
      const gone=p>6.5,F=T6/ATLAS+(p<6?0:15*smooth(6.0,6.16,p)),cov=gone?99:F;
      // leaving early: pages in the air finish their flight, and the ones still in the book simply appear in place
      if(p<=6.0001)this.F0=T6/ATLAS;const early=p>6.0001&&!gone,F0=this.F0??99,air=early?F0+2.4*smooth(6,6.3,p):cov,fade=smooth(6.0,6.07,p);
      // the book: it drifts in closed, opens, slides under the sphere and grows, then closes and lands on the pile of paper
      if(show){const e=1-smooth(5.28,5.97,p),two=smooth(6.12,6.44,p),x=smooth(6.74,6.89,p),o=(early?Math.max(smooth(.35,1.6,F0),smooth(6,6.30,p)):smooth(.35,1.6,cov))*(1-smooth(6.75,6.85,p)),a=tall?[X,4.88,.98,-.72,0,0,.72]:[X-1.24,5.42,1.0,-.72,.14,.03,.70],v=a.map((q,i)=>mix(q,BIG[i],two));
        setBook(o,.5*smooth(.6,1,o));place(mix(v[0]+3.6*e,pile[0],x),mix(v[1]-4.6*e+.03*Math.sin(t*.8)*(1-two)*(1-smooth(1.4,2.4,cov)*(1-smooth(12.4,13.4,cov))),pile[1],x)+1.6*Math.sin(Math.PI*x),mix(v[2]-1.5*e,0,x),mix(v[3]-.5*e,-Math.PI/2,x),v[4]-1.3*e,v[5]+.8*e+.35*x,v[6]*(1-.35*e)*mix(1,.62,x),o);G.updateMatrixWorld(true);
        const f=.5*smooth(.6,1,o),ln=LEAN*smooth(.7,1,o),BM=lm4.multiplyMatrices(inv.copy(globe.matrixWorld).invert(),book.matrixWorld).clone();
        leaves.forEach((m,j)=>{const k=rk[j]=gone?1:early?Math.max(smooth(1.0+.34*j,2.0+.34*j,F0),smooth(6.05+.05*j,6.36+.05*j,p)):smooth(1.0+.34*j,2.0+.34*j,F);m.visible=fronts[j].m.visible=o>.10&&k<1&&(j===0||rk[j-1]>0);if(!m.visible)return;bend(m,k,mix(TH*(1-f)+.034*(NL-1-j),TH*f+.034*j,k)+.044,ln);ride(fronts[j],m,1,BM);if(k>0)ride(all[4-2*j],m,-1,BM)})}
      globe.updateMatrixWorld(true);inv.copy(skin.matrixWorld).invert();
      const La=clip((p-6.07)/.30)*(1-clip((p-6.565)/.19)),Lb=clip((p-6.19)/.30)*(1-clip((p-6.50)/.17));
      const late=i=>early&&LEAVE[i]>=F0,kk=i=>i<0||late(i)?1:clip((air-LEAVE[i])/(i<pages.length?FLY:FLY2)),rides=i=>i<=4&&i%2===0?rk[(4-i)/2]:1;
      // in the book only the top page of each side is drawn; the one beneath is there as soon as it lifts
      all.forEach((q,i)=>{const k=kk(i),off=q===pa?La:q===pb?Lb:0,r=rides(i),t=k<1?1-k-.07*Math.sin(2*Math.PI*k):off,up=i-2;
        const top=up<0?(i===0?r>0:rk[NL-1]>0):kk(up)>0||(i<=4&&i%2===0&&r>0&&rides(up)<1);q.m.visible=k>0||(show&&!gone&&top);if(!q.m.visible){q.t=-1;return}
        q.m.castShadow=t>.03&&k>0;q.m.userData.rest=t<1e-4;q.u.op.value=(k<=0?1:mix(.95,1,k<1?t:off))*(late(i)?fade:1);if(k<=0&&r<1)return;lay(q,t<1e-4?0:t,k<1)});
      const peel=smooth(6.12,6.36,p)*(1-smooth(6.58,6.78,p)),meet=gone?1:smooth(MEET-.35,MEET+.5,F),leave=1-smooth(6.5,6.56,p),two=p>6.03&&p<6.92,bye=1-smooth(6.80,6.92,p);
      // where the pages meet, each shows the other's edge; peeled off, the shared part stays bright and the rest steps back
      pa.u.mark.value=pb.u.mark.value=meet*bye;pa.u.fade.value=pb.u.fade.value=.15+.33*peel;
      lap.m.visible=peel>.01;lap.u.op.value=.92*peel;gh.forEach((q,i)=>{const o=.95*smooth(.05,.3,i?Lb:La);q.m.visible=o>.01;q.u.op.value=o});
      if(!two){bit.m.visible=false;tr.forEach(q=>q.at(0,0));here.forEach(d=>d.visible=false);ar.forEach(f=>f(0,0));return}
      const lp=T>CHART_LOOP[0]?CHART_LOOP[0]+(T-CHART_LOOP[0])%CHART_LOOP[1]:T;
      ar[0](smooth(.1,.9,T),leave);ar[1](smooth(.4,1.2,T),leave);ar[2](smooth(4.1,5.0,T),leave);
      const u=smooth(1.1,3.9,T);tr[0].at(u,leave);tr[1].at(u,leave);here.forEach((d,i)=>{const o=smooth(.5+.2*i,.9+.2*i,T)*leave;d.visible=o>.01;d.scale.setScalar(Math.max(.01,o))});
      // the overlap lifts off one page, bends as the transition map says, and lands on the other
      const n=lp-CHART_LOOP[0],s=smooth(.7,4.0,n),o=smooth(0,.5,n)*(1-smooth(8.4,9.4,n))*leave;bit.m.visible=o>.01;cr.at(o>.01?1:0,o);cr.d.visible=false;tr[2].at(1,smooth(3.9,4.1,n)*(1-smooth(8.6,9.4,n))*leave);if(o>.01){bit.u.op.value=o;const arc=Math.sin(Math.PI*s),h=.014+.02*smooth(0,.6,n);bit.put(k=>on(MA,bit.own[k],h).lerp(on(MB,bit.oth[k],h),s).add(w.set(0,.10*arc,.85*arc)));cr.l.set(GA.map((q,i)=>on(MA,q,h+.018).lerp(on(MB,GB[i],h+.018),s).add(w)))}}}}
