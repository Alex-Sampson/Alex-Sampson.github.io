import {THREE,V,clip,mix,smooth,rng,paper,ink} from './kit.js';
/* A hero's grave on a hill, in cut paper: a sword through old bones, a helmet and a shield. Then the light comes back and the field blooms.
   The origin is the ground at the foot of the sword. +z comes toward the viewer. */
const D=Math.PI,Q=new THREE.Quaternion(),E=new THREE.Euler(),M=new THREE.Matrix4(),S=V(),P=V(),UP=V(0,1,0);
const h1=(i,j)=>{const x=Math.sin(i*127.1+j*311.7)*43758.5453;return x-Math.floor(x)},vn=(x,y)=>{const i=Math.floor(x),j=Math.floor(y);let f=x-i,g=y-j;f=f*f*(3-2*f);g=g*g*(3-2*g);return mix(mix(h1(i,j),h1(i+1,j),f),mix(h1(i,j+1),h1(i+1,j+1),f),g)};
export const hill=(x,z)=>1.05*Math.exp(-(x*x/13+z*z/20))-1.05+.16*(vn(x*.7+20,z*.7+20)-vn(20,20))*smooth(.3,2,Math.hypot(x,z))-.10*Math.max(0,-z-7);
/* creased paper pieces: triangles with one color each */
const cut=()=>{const p=[],c=[],u=[];const o={tri(a,b,d,h){const k=new THREE.Color(h);for(const q of[a,b,d]){p.push(...q);c.push(k.r,k.g,k.b);u.push(q[0]*.7+.5,q[1]*.7+.3)}return o},quad(a,b,d,e,h,g=h){return o.tri(a,b,d,h).tri(a,d,e,g)},done(){const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(p,3));g.setAttribute('color',new THREE.Float32BufferAttribute(c,3));g.setAttribute('uv',new THREE.Float32BufferAttribute(u,2));g.computeVertexNormals();return g}};return o};
const shade=(h,k)=>new THREE.Color(h).multiplyScalar(k).getHex();
// a flower one unit tall. n petals, len long, wd wide, in rings [height, tilt, scale]
const flower=({n=10,len=.34,wd=.11,col,col2=col,eye,er=.09,rings=[[1,.95,1]],green=0x6f9a5a})=>{const o=cut();
  for(const a of[0,D/2]){const c=Math.cos(a)*.022,s=Math.sin(a)*.022;o.quad([-c,0,-s],[c,0,s],[c*.6,1,s*.6],[-c*.6,1,-s*.6],shade(green,.85))}
  for(const s of[-1,1])o.quad([0,.10,0],[s*.13,.30,.05],[s*.30,.40,.04],[s*.16,.20,-.05],green,shade(green,.82));
  rings.forEach(([y,tilt,k],r)=>{// the head faces up and toward the viewer
    const F=(a,d,w)=>{const x=d*Math.cos(a),v=d*Math.sin(a);return[x,y+v*Math.cos(tilt)+w*Math.sin(tilt),w*Math.cos(tilt)-v*Math.sin(tilt)]};
    for(let i=0;i<n;i++){const a=2*D*(i+r*.5)/n,b=wd*k/(len*k)*.9,L=len*k,h=i%2?col:col2;o.quad(F(a,.02,0),F(a-b,L*.62,.035),F(a,L,.0),F(a+b,L*.62,.035),h,shade(h,.90))}
    if(eye&&r===rings.length-1)for(let i=0;i<7;i++)o.tri(F(0,0,.07),F(2*D*i/7,er,.03),F(2*D*(i+1)/7,er,.03),i%2?eye:shade(eye,.88))});return o.done()};
const lupine=()=>{const o=cut(),g=0x6d9a63;for(const a of[0,D/2]){const c=Math.cos(a)*.022,s=Math.sin(a)*.022;o.quad([-c,0,-s],[c,0,s],[c*.5,1.15,s*.5],[-c*.5,1.15,-s*.5],shade(g,.85))}for(let i=0;i<6;i++){const a=2*D*i/6;o.quad([0,.22,0],[.16*Math.cos(a-.25),.32,.16*Math.sin(a-.25)],[.27*Math.cos(a),.30,.27*Math.sin(a)],[.16*Math.cos(a+.25),.30,.16*Math.sin(a+.25)],g,shade(g,.84))}
  for(let j=0;j<8;j++){const y=.48+.092*j,r=.135*(1-.075*j),h=[0x6f6bb8,0x837fc9,0x9a8fd2][j%3];for(let i=0;i<6;i++){const a=2*D*(i+j*.5)/6,c=Math.cos(a),s=Math.sin(a),n=.055;o.quad([c*.02,y,s*.02],[c*r*.7-s*n,y+.07,s*r*.7+c*n],[c*r,y+.045,s*r],[c*r*.7+s*n,y+.07,s*r*.7-c*n],h,shade(h,.86))}}return o.done()};
const tuft=(a,b)=>{const o=cut(),R=rng(5);for(let i=0;i<7;i++){const q=2*D*R(),l=.6+.4*R(),k=.16+.22*R(),c=Math.cos(q),s=Math.sin(q),w=.028,h=i%2?a:b;o.quad([-w,0,0],[w,0,0],[c*k*.35+w*.7,l*.6,s*k*.35],[c*k*.35-w*.7,l*.6,s*k*.35],h,shade(h,.92));o.tri([c*k*.35-w*.7,l*.6,s*k*.35],[c*k*.35+w*.7,l*.6,s*k*.35],[c*k,l,s*k],h)}return o.done()};
export function fallen(){
  const G=new THREE.Group();G.visible=false;const R=rng(41),time={value:0},br={value:-3},lit={value:0},mats=[];
  /* ground */
  const X0=-17,X1=13,Z0=7,Z1=-13,g=new THREE.PlaneGeometry(1,1,110,80),q=g.attributes.position,uv=g.attributes.uv;for(let i=0;i<q.count;i++){const u=uv.getX(i),v=uv.getY(i),x=mix(X0,X1,u),z=mix(Z0,Z1,v);q.setXYZ(i,x,hill(x,z),z)}g.computeVertexNormals();
  const ground=new THREE.Mesh(g,paper({color:0xffffff,slots:{br,lit},bump:.6,body:`vec2 w=vec2(mix(${X0}.,${X1}.,z.x),mix(${Z0}.,${Z1}.,z.y));float n=fb3(vec3(w*.55,2.)),r=length(w)+2.2*(n-.5),k=smoothstep(br,br-1.6,r);vec3 dead=mix(vec3(.50,.47,.46),vec3(.66,.61,.56),n),live=mix(vec3(.56,.72,.44),vec3(.78,.85,.55),n);ink*=mix(dead,live,k);`}));ground.receiveShadow=true;ground.frustumCulled=false;G.add(ground);
  /* ridges behind, each a cut sheet */
  const ridge=[[-15,-.95,.55,0x4b4d5c,0xa9cda0],[-19,-.35,.75,0x575a6b,0x9ccbc0],[-24,.35,1.0,0x646779,0xa8cfe0],[-30,1.15,1.3,0x72758a,0xc3dbec]].map(([z,y,a,dk,lt],j)=>{const s=new THREE.Shape(),W=34;s.moveTo(-W,-9);for(let i=0;i<=120;i++){const x=-W+2*W*i/120;s.lineTo(x,y+a*(vn(x*.16+j*9,j*3.3)*1.5+.35*vn(x*.6+j*4,1)-.6)+.03*(R()-.5))}s.lineTo(W,-9);const m=new THREE.Mesh(new THREE.ShapeGeometry(s),paper({color:dk,glow:.2}));m.position.z=z;m.frustumCulled=false;m.dk=new THREE.Color(dk);m.lt=new THREE.Color(lt);G.add(m);return m});
  /* the hero */
  const H=new THREE.Group();G.add(H);const mat=(c,o={})=>{const m=paper({color:c,...o});mats.push(m);return m},BONE=mat(0xe9e0cd),STEEL=mat(0xaeb6c2),DARK=mat(0x2b2f3c),GOLD=mat(0xb98f4c),RED=mat(0x8a3a40),add=(geo,m,x=0,y=0,z=0,a=0,b=0,c=0,to=H)=>{const o=new THREE.Mesh(geo,m);o.position.set(x,y,z);o.rotation.set(a,b,c);o.castShadow=o.receiveShadow=true;to.add(o);return o};
  const sword=new THREE.Group();sword.position.set(0,-.06,0);sword.rotation.set(-.05,.22,.085);H.add(sword);
  {const o=cut(),w=.105,d=.030,y0=-.25,y1=1.72,A=0xc3cad4,B=0x959eac;for(const s of[1,-1])o.quad([-w,y0,0],[0,y0,s*d],[0,y1,s*d],[-w,y1,0],s>0?A:B).quad([0,y0,s*d],[w,y0,0],[w,y1,0],[0,y1,s*d],s>0?B:A);const m=paper({color:0xffffff,vertexColors:true});mats.push(m);add(o.done(),m,0,0,0,0,0,0,sword);
   const bar=new THREE.CylinderGeometry(.045,.060,.44,6);for(const s of[-1,1])add(bar,GOLD,s*.21,1.745,0,0,0,s*(D/2-.10),sword);add(new THREE.OctahedronGeometry(.085),GOLD,0,1.74,0,0,0,0,sword);add(new THREE.CylinderGeometry(.042,.050,.40,8),RED,0,1.98,0,0,0,0,sword);for(let i=0;i<4;i++)add(new THREE.TorusGeometry(.048,.008,5,12),GOLD,0,1.84+.09*i,0,D/2,0,0,sword);add(new THREE.IcosahedronGeometry(.085,1),GOLD,0,2.25,0,0,0,0,sword)}
  const tube=(pts,r,n=20)=>new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts.map(p=>V(...p))),n,r,6);
  // the ribs lie on their back around the blade
  const cage=new THREE.Group();cage.position.set(.02,.0,.02);cage.rotation.set(.16,.20,.02);H.add(cage);
  add(tube([[-.86,.03,0],[-.4,.055,0],[.1,.06,0],[.62,.05,.02]],.040,30),BONE,0,0,0,0,0,0,cage);for(let i=0;i<13;i++)add(new THREE.BoxGeometry(.055,.075,.12),BONE,-.84+.118*i,.05,0,0,0,0,cage);
  for(let i=0;i<6;i++){const x=-.50+.165*i,k=[.74,.90,1,1,.92,.72][i],w=.33*k,y=.52*k;for(const s of[-1,1]){if(i===1&&s>0){add(tube([[x,.05,0],[x-.02,.10,w*.75],[x-.03,.24*k,w]],.024),BONE,0,0,0,0,0,0,cage);continue}add(tube([[x,.05,0],[x-.02,.09,s*w*.72],[x-.03,.28*k,s*w],[x+.01,.45*k,s*w*.70],[x+.05,y,s*.05]],.024),BONE,0,0,0,0,0,0,cage)}}
  add(tube([[-.42,.40,0],[-.1,.53,0],[.36,.42,0]],.030),BONE,0,0,0,0,0,0,cage);
  add(new THREE.TorusGeometry(.17,.045,6,14,D*1.25),BONE,-.95,.08,0,.9,.3,.2,cage);
  // an arm that still reaches for the sword
  const bone=(a,b,r)=>{const A=V(...a),B=V(...b),L=A.distanceTo(B),g=new THREE.Group();g.position.copy(A).lerp(B,.5);g.quaternion.setFromUnitVectors(UP,B.clone().sub(A).normalize());H.add(g);add(new THREE.CylinderGeometry(r*.72,r*.72,L,6),BONE,0,0,0,0,0,0,g);for(const s of[-1,1])for(const e of[-1,1])add(new THREE.IcosahedronGeometry(r*1.05,1),BONE,e*r*.62,s*L/2,0,0,0,0,g)};
  bone([.50,.12,.34],[.46,.03,.86],.034);bone([.44,.04,.90],[.10,.05,1.12],.028);for(let i=0;i<4;i++)add(tube([[.08,.05,1.10+.03*i],[-.03,.085,1.08+.055*i],[-.13+.012*i,.025,1.07+.07*i]],.012,8),BONE);
  bone([-1.02,.03,.12],[-1.62,.02,.50],.042);bone([-1.64,.02,.52],[-2.10,-.08,.30],.034);
  /* helmet, tipped on its side: a closed one, dark inside */
  const helm=new THREE.Group();helm.position.set(.98,.235,.24);helm.rotation.set(.10,-.50,-.42);H.add(helm);
  add(new THREE.LatheGeometry([[.19,-.27],[.235,-.20],[.245,0],[.235,.13],[.18,.25],[.09,.315],[0,.335]].map(p=>new THREE.Vector2(...p)),12),STEEL,0,0,0,0,0,0,helm);add(new THREE.BoxGeometry(.34,.032,.06),DARK,0,.055,.222,0,0,0,helm);add(new THREE.BoxGeometry(.035,.36,.035),GOLD,0,-.03,.248,0,0,0,helm);add(new THREE.BoxGeometry(.40,.030,.035),GOLD,0,.10,.238,0,0,0,helm);for(let i=0;i<6;i++)add(new THREE.CylinderGeometry(.014,.014,.05,6),DARK,(i%2?1:-1)*(.06+.045*(i>>1)),-.10,.232,D/2,0,0,helm);
  {const o=cut();for(let i=0;i<6;i++){const a=.12*i;o.quad([0,.30,-.02-.03*i],[.02,.34+.02*i,-.06-.05*i],[.05,.44-.03*i,-.22-.07*i],[-.03,.36-.04*i,-.18-.07*i],i%2?0x8a3a40:0xa34a50)}const m=paper({color:0xffffff,vertexColors:true});mats.push(m);add(o.done(),m,0,0,0,0,0,0,helm)}
  /* shield, half in the ground */
  const sh=new THREE.Shape();sh.moveTo(-.36,.40);sh.quadraticCurveTo(0,.50,.36,.40);sh.quadraticCurveTo(.38,-.10,0,-.52);sh.quadraticCurveTo(-.38,-.10,-.36,.40);const shield=new THREE.Group();shield.position.set(-1.18,.30,-.12);shield.rotation.set(-.42,.38,.30);H.add(shield);
  add(new THREE.ExtrudeGeometry(sh,{depth:.035,bevelEnabled:false}),GOLD,0,0,-.03,0,0,0,shield);const s2=add(new THREE.ShapeGeometry(sh,10),RED,0,.005,.012,0,0,0,shield);s2.scale.set(.87,.87,1);
  add(tube([[.13,.29,.02],[.06,.335,.02],[0,.26,.02],[0,0,.02],[0,-.22,.02],[-.06,-.30,.02],[-.13,-.25,.02]],.021,40),BONE,0,0,0,0,0,0,shield);
  /* a vine up the blade */
  const VT=5.2,vp=u=>[.125*Math.cos(VT*2*D*u*.5+.4),.02+1.66*u,.085*Math.sin(VT*2*D*u*.5+.4)],vine=new THREE.TubeGeometry(new THREE.CatmullRomCurve3([...Array(70)].map((_,i)=>V(...vp(i/69)))),160,.013,5),VN=vine.index.count,vm=paper({color:0x6f9a55});add(vine,vm,0,0,0,0,0,0,sword);
  const vleaf=new THREE.InstancedMesh(cut().quad([0,0,0],[.5,.45,.12],[0,1,0],[-.5,.45,.12],0x7faa5f,0x6b9550).done(),paper({color:0xffffff,vertexColors:true}),30);vleaf.frustumCulled=false;vleaf.castShadow=true;sword.add(vleaf);
  /* the flowers */
  const sway='{float a=sin(tm*1.3+instanceMatrix[3].x*1.7+instanceMatrix[3].z*2.3)+.5*sin(tm*2.7+instanceMatrix[3].x*5.);transformed.x+=.045*a*transformed.y*transformed.y;}',FM=()=>paper({color:0xffffff,vertexColors:true,slots:{tm:time},vert:sway,glow:.45});
  const kinds=[[flower({n:11,len:.36,wd:.10,col:0xf2c04c,col2:0xf6cf6b,eye:0xa9713a,er:.10}),300,.40],[flower({n:9,len:.34,wd:.15,col:0xe58aa0,col2:0xf0a9b6,eye:0xf7e6bd,er:.07,rings:[[.92,.8,1],[.95,.8,.62]]}),300,.32],[lupine(),260,.50],[flower({n:12,len:.32,wd:.085,col:0xfbf7ee,col2:0xf1ece2,eye:0xeab44a,er:.105}),320,.34],[flower({n:6,len:.30,wd:.16,col:0xd9574f,col2:0xe5716a,eye:0x5a3238,er:.07}),170,.36],[tuft(0x7fa95c,0x98bd6c),900,.34]];
  const spots=(n,near)=>{const o=[];while(o.length<n){const x=mix(-12,8,R()),z=mix(5.2,-8.5,R()**.85),r=Math.hypot(x,z);if(r<(near?.16:.34)||Math.abs(z-.2)<.36&&x>.70&&x<1.30||Math.abs(z)<.30&&x>-1.5&&x<-.85)continue;o.push([x,z,r])}return o};
  const F=kinds.map(([geo,n,s],k)=>{const m=new THREE.InstancedMesh(geo,FM(),n);m.castShadow=k<5;m.receiveShadow=true;m.frustumCulled=false;G.add(m);m.it=spots(n,k>2).map(([x,z,r])=>({x,z,r,y:hill(x,z)-.01,s:s*(.72+.62*R()),a:(R()-.5)*1.5,l:(R()-.5)*.24,d:R()}));return m});
  // a few come up right through the ribs
  [[-.36,.16,1,.40],[-.12,-.14,3,.44],[.24,.20,0,.48],[.40,-.10,1,.42],[-.62,.10,4,.38],[.12,.30,3,.36],[-.24,.34,0,.34],[1.32,.42,1,.36],[.72,.52,3,.34],[-.86,.42,0,.40],[-1.5,.34,4,.38]].forEach(([x,z,k,s],i)=>Object.assign(F[k].it[i],{x,z,r:Math.hypot(x,z)*.8,y:hill(x,z)-.01,s,a:0,l:0}));
  const dry=new THREE.InstancedMesh(tuft(0x8d8577,0x787267),FM(),420);dry.castShadow=true;dry.receiveShadow=true;dry.frustumCulled=false;G.add(dry);dry.it=spots(420,1).map(([x,z,r])=>({x,z,r,y:hill(x,z)-.01,s:.24+.20*R(),a:6.3*R(),l:(R()-.5)*.4,d:R()}));
  /* petals in the wind, and rain */
  const NP=110,pet=new THREE.InstancedMesh(cut().quad([0,-.5,0],[.32,.05,.10],[0,.5,0],[-.32,.05,.10],0xffffff,0xeeeeee).done(),paper({color:0xffffff,vertexColors:true,glow:.6}),NP),PI_=[...Array(NP)].map((_,i)=>{pet.setColorAt(i,new THREE.Color([0xf0a9b6,0xf6cf6b,0xfbf7ee,0xb0a6dd,0xe5716a][i%5]));return{x:R(),y:R(),z:mix(3.5,-6,R()),s:.055+.05*R(),d:R()}});pet.frustumCulled=false;pet.castShadow=true;G.add(pet);
  const NR=240,rain=new THREE.InstancedMesh(new THREE.PlaneGeometry(.011,.34),new THREE.MeshBasicMaterial({color:0xc3cde4,transparent:true,opacity:0,depthWrite:false,side:THREE.DoubleSide}),NR),RI=[...Array(NR)].map(()=>[mix(-11,8,R()),R(),mix(5,-8,R()),.8+.5*R()]);rain.frustumCulled=false;rain.renderOrder=6;G.add(rain);
  /* clouds: torn sheets, dark and then white. and the sun behind the hill */
  const cloud=(s,w)=>{const c=new THREE.Shape(),r=rng(s),n=60,b=[...Array(5)].map((_,i)=>[(i-2)*w*.24+.2*(r()-.5),.25*(r()-.2),w*(.20+.09*r())*(1-.13*Math.abs(i-2))]);for(let i=0;i<=n;i++){const a=2*D*i/n,x=Math.cos(a),y=Math.sin(a);let m=0;for(const[X,Y,q]of b){const e=X*x+Y*y,f=q*q-(X*X+Y*Y-e*e);if(f>0)m=Math.max(m,e+Math.sqrt(f))}m*=1+.03*(r()-.5);const Yy=y*m;c[i?'lineTo':'moveTo'](x*m,Yy<0?Yy*.45:Yy)}return new THREE.ShapeGeometry(c)};
  const clouds=[[-7,4.0,-17,4.2,3],[-1.5,5.2,-20,5.0,8],[4.6,4.2,-18,4.4,12],[9.5,5.6,-21,5.2,21],[1.6,6.6,-23,5.6,33],[-12,6.4,-22,5.4,45]].map(([x,y,z,w,s])=>{const m=new THREE.Mesh(cloud(s,w),paper({color:0x565a6c,glow:.25}));m.position.set(x,y,z);m.home=[x,y];m.frustumCulled=false;G.add(m);return m});
  const sunM=new THREE.Mesh(new THREE.CircleGeometry(1.25,56),paper({color:0xffd685,emissive:0xf2b04e,emissiveIntensity:.35,glow:.8}));sunM.frustumCulled=false;G.add(sunM);
  const cA=new THREE.Color(0x4a4e60),cB=new THREE.Color(0xfdfaf3),tmp=new THREE.Color();let last=-9;
  const put=(m,i,o,k)=>{Q.setFromEuler(E.set(o.l*.6,o.a,o.l));m.setMatrixAt(i,M.compose(P.set(o.x,o.y,o.z),Q,S.setScalar(Math.max(1e-4,o.s*k))))},pop=u=>{u=clip(u);return u<=0?0:u>=1?1:1+2.2*(u-1)**3+1.2*(u-1)**2};
  // B: how far the bloom has come, 0 to 1. L: how much light, 0 to 1. wet: the rain. blow: petals leaving upward
  return{G,H,sword,top:()=>sword.localToWorld(V(0,2.335,0)),update({t,B,L,wet,blow,tall,off=0}){time.value=t;
    // off: 1 out of sight, 0 in place. the far sheets come up from below one after another, and the clouds in from the sides
    ridge.forEach((m,j)=>m.position.y=-(5.5+2.6*j)*smooth(.06*j,1-.05*(3-j),off));const reach=B*13.5;br.value=reach-1.2;
    ridge.forEach(m=>m.material.color.copy(m.dk).lerp(m.lt,L));clouds.forEach((m,i)=>{m.material.color.copy(tmp.copy(cA).lerp(cB,L));m.position.x=m.home[0]+.35*Math.sin(t*.05+i)+(m.home[0]<0?-1:1)*(2.4*L+30*off*off);m.position.y=m.home[1]+.9*L-(tall?.4:0)});
    sunM.position.set(tall?1.35:2.9,mix(-2.6,tall?2.9:2.75,smooth(.05,1,L))-11*off,-16.5);sunM.visible=L>.02;
    if(Math.abs(B-last)>1e-5){last=B;F.forEach((m,k)=>{m.it.forEach((o,i)=>put(m,i,o,pop((reach-o.r-1.5*o.d)/1.7)));m.instanceMatrix.needsUpdate=true;m.visible=B>.001});dry.it.forEach((o,i)=>put(dry,i,o,1-.85*smooth(0,1.4,reach-o.r)));dry.instanceMatrix.needsUpdate=true;
      const v=clip((reach-.3)/5);vine.setDrawRange(0,Math.floor(v*VN/30)*30);for(let i=0;i<30;i++){const u=(i+.8)/31,p=vp(u),a=VT*D*u+.4;Q.setFromEuler(E.set(.5*Math.sin(i*2.1),D/2-a+(i%2?.7:-.7),(i%2?-1:1)*1.05,'YXZ'));vleaf.setMatrixAt(i,M.compose(P.set(...p),Q,S.setScalar(Math.max(1e-4,.13*pop((v-u)*7)))))}vleaf.instanceMatrix.needsUpdate=true;vleaf.visible=v>.01}
    pet.visible=B>.12;if(pet.visible){const k=smooth(.12,.5,B);PI_.forEach((o,i)=>{const u=(o.x+t*(.020+.016*o.d))%1,x=mix(-10,8.5,u),y=-.5+3.6*((o.y+.03*Math.sin(t*.4+o.d*20))%1)+.18*Math.sin(t*.9+i)+blow*(3+5*o.d);Q.setFromEuler(E.set(t*.7+o.d*20,t*.5+i,t*.35+o.y*9));pet.setMatrixAt(i,M.compose(P.set(x,y,o.z),Q,S.setScalar(Math.max(1e-4,o.s*k*(1+.5*blow)*smooth(1,.75,blow)*smooth(0,.06,u)*smooth(1,.94,u)))))});pet.instanceMatrix.needsUpdate=true}
    rain.visible=wet>.01;if(rain.visible){rain.material.opacity=.34*wet;Q.setFromEuler(E.set(0,0,-.16));RI.forEach(([x,y,z,v],i)=>{const u=((y-t*v*.50)%1+1)%1;rain.setMatrixAt(i,M.compose(P.set(x+1.2*u,-1.4+7*u,z),Q,S.setScalar(1)))});rain.instanceMatrix.needsUpdate=true}}}}
