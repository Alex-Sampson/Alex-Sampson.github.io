import {THREE,clip,mix,paper} from './kit.js';
// A greyhound that runs. Three drawings (gathered, striding, stretched) are the only given poses.
// Every curve of the animal (back, underline, four legs) moves between them along an elastic geodesic:
// for an edge of length r and direction a, z=sqrt(r)exp(iLa) is interpolated linearly, L=a/(2b) for the metric that charges a for bending and b for stretching.
const W=1774,H=350,Y0=255,L=.22,UNIT=300,MID=[[215,392],[742,384],[1415,384]];
const T=[// top of the animal: tail tip to nose
 [[10,471],[442,427],[1092,398]],[[45,481],[490,418],[1150,385]],[[72,445],[545,402],[1205,378]],[[92,393],[592,365],[1254,361]],[[110,364],[627,341],[1290,346]],[[165,331],[680,322],[1345,336]],[[215,320],[730,314],[1395,334]],[[270,331],[790,325],[1450,338]],[[318,332],[846,322],[1524,324]],[[352,310],[885,304],[1575,309]],[[378,293],[914,297],[1610,301]],[[405,283],[945,283],[1645,292]],[[437,298],[978,300],[1677,308]],[[478,327],[1022,328],[1718,340]]];
const U=[// underline: rump to chin
 [[92,418],[580,392],[1247,376]],[[172,378],[684,384],[1338,399]],[[204,404],[706,395],[1392,402]],[[233,438],[742,420],[1432,427]],[[268,447],[800,435],[1482,437]],[[312,430],[850,421],[1540,414]],[[331,408],[887,398],[1583,396]],[[338,388],[884,374],[1580,362]],[[362,362],[906,349],[1602,350]],[[390,330],[925,336],[1624,342]],[[420,326],[960,327],[1662,337]],[[463,336],[1005,337],[1702,348]]];
const X=[// details that ride along: ear, eye, ribs, haunch, shoulder
 [[355,287],[897,286],[1593,293],9],[[388,275],[925,276],[1622,284],10],[[433,301],[976,303],[1675,313],12],[[220,378],[752,368],[1432,376],6],[[128,388],[622,374],[1287,372],4],[[306,384],[860,368],[1552,364],8]];
const LEG={// joints and half widths for each drawing; the last number says how far down the leg the drawing shows it
 farFore:{ride:5,z:-.030,j:[[[300,400,20],[280,452,16],[306,482,13],[275,513,10],[251,524,9]],[[835,385,22],[783,448,17],[745,527,12],[708,547,11],[683,561,9]],[[1560,375,20],[1590,410,10],[1686,420,9],[1724,440,9],[1746,454,8]]],ok:[1,1,1]},
 farHind:{ride:4,z:-.040,j:[[[118,402,25],[165,455,20],[168,508,11],[212,555,11],[248,579,12]],[[645,385,30],[665,428,24],[585,473,12],[613,508,10],[624,537,9]],[[1290,385,25],[1250,445,14],[1158,462,12],[1113,497,11],[1087,512,11]]],ok:[1,1,1]},
 nearFore:{ride:5,z:.024,j:[[[312,380,36],[248,432,17],[224,512,11],[200,520,10],[181,520,8]],[[862,365,34],[866,445,17],[962,500,12],[1000,526,12],[1026,538,10]],[[1556,358,34],[1562,432,16],[1682,442,12],[1728,460,11],[1758,463,9]]],ok:[.72,1,1]},
 nearHind:{ride:4,z:.036,j:[[[125,385,48],[203,440,30],[138,512,13],[200,566,12],[232,582,11]],[[620,372,44],[612,440,29],[510,478,13],[463,525,12],[438,556,10]],[[1282,368,45],[1258,438,28],[1143,444,13],[1090,478,12],[1059,493,11]]],ok:[1,1,1]}};
const RIM=[[430,440],[430,408],[500,404],[560,380],[600,335],[640,315],[730,300],[790,310],[846,306],[880,290],[888,268],[930,262],[960,270],[1000,290],[1034,320],[1030,345],[1000,350],[960,340],[925,350],[893,378],[889,402],[868,416],[846,424],[800,438],[756,430],[712,404],[690,390],[668,393],[640,398],[600,398],[586,388],[560,404],[520,430]];
const pol=P=>{const r=[],a=[];for(let i=1;i<P.length;i++){const x=P[i][0]-P[i-1][0],y=P[i][1]-P[i-1][1];r.push(Math.sqrt(Math.hypot(x,y)));let t=Math.atan2(y,x);if(i>1){const b=a[i-2];t+=2*Math.PI*Math.round((b-t)/(2*Math.PI))}a.push(t)}return{r,a}};
const geo=(P,Q,t,anchor=0)=>{const A=pol(P),B=pol(Q);const k=2*Math.PI*Math.round((A.a[anchor]-B.a[anchor])/(2*Math.PI)),o=[[0,0]];for(let i=0;i<A.r.length;i++){const a=A.a[i]*L,b=(B.a[i]+k)*L,x=mix(A.r[i]*Math.cos(a),B.r[i]*Math.cos(b),t),y=mix(A.r[i]*Math.sin(a),B.r[i]*Math.sin(b),t),l=x*x+y*y,d=Math.atan2(y,x)/L,q=o[i];o.push([q[0]+l*Math.cos(d),q[1]+l*Math.sin(d)])}return o};
const at=(P,Q,C,k,t)=>{const x=mix(P[k][0],Q[k][0],t)-C[k][0],y=mix(P[k][1],Q[k][1],t)-C[k][1];return C.map(c=>[c[0]+x,c[1]+y])};
const loc=(p,i)=>[p[0]-MID[i][0],p[1]-MID[i][1]];
export function greyhound(col,alpha){
  // landmarks in body coordinates, one list per drawing
  const N=T.length+U.length+X.length,all=[0,1,2].map(i=>[...T,...U,...X].map(p=>loc(p[i],i)));
  const marks=(i,j,t)=>{const a=all[i],b=all[j],n=T.length,m=U.length,top=at(a.slice(0,n),b.slice(0,n),geo(a.slice(0,n),b.slice(0,n),t,5),7,t),un=at(a.slice(n,n+m),b.slice(n,n+m),geo(a.slice(n,n+m),b.slice(n,n+m),t,3),4,t);
    const rest=X.map((x,k)=>{const r=x[3],p=a[n+m+k],q=b[n+m+k];return[top[r][0]+mix(p[0]-a[r][0],q[0]-b[r][0],t),top[r][1]+mix(p[1]-a[r][1],q[1]-b[r][1],t)]});return[...top,...un,...rest]};
  // body: a grid over the middle drawing, carried by its landmarks (moving least squares)
  const inside=(x,y)=>{let c=false;for(let i=0,j=RIM.length-1;i<RIM.length;j=i++){const [a,b]=RIM[i],[e,f]=RIM[j];if(b>y!==f>y&&x<(e-a)*(y-b)/(f-b)+a)c=!c}return c},rim=(x,y)=>{let d=1e9;for(let i=0,j=RIM.length-1;i<RIM.length;j=i++){const [a,b]=RIM[j],[e,f]=RIM[i],t=clip(((x-a)*(e-a)+(y-b)*(f-b))/((e-a)**2+(f-b)**2));d=Math.min(d,Math.hypot(x-a-t*(e-a),y-b-t*(f-b)))}return inside(x,y)?d:-d};
  const G=8,gx=Math.ceil(620/G),gy=Math.ceil(200/G),id=new Int32Array((gx+1)*(gy+1)).fill(-1),V=[],uv=[[],[],[]],ed=[],ok=[],zz=[],ix={body:[]};
  for(let j=0;j<=gy;j++)for(let i=0;i<=gx;i++){const x=424+i*G,y=258+j*G,d=rim(x,y);if(d>-G*1.5){id[j*(gx+1)+i]=V.length;V.push([x-MID[1][0],y-MID[1][1]]);ed.push(clip(d/7+.15),0);ok.push(1,1,1);zz.push(0)}}
  for(let j=0;j<gy;j++)for(let i=0;i<gx;i++){const k=j*(gx+1)+i,a=id[k],b=id[k+1],c=id[k+gx+1],d=id[k+gx+2];if(a>=0&&b>=0&&c>=0&&d>=0)ix.body.push(a,c,b,b,c,d)}
  const nb=V.length,P=all[1],pre=V.map(v=>{const w=P.map(p=>1/Math.pow((p[0]-v[0])**2+(p[1]-v[1])**2+6,1.35)),s=w.reduce((a,b)=>a+b);let cx=0,cy=0;w.forEach((q,i)=>{w[i]=q/s;cx+=w[i]*P[i][0];cy+=w[i]*P[i][1]});let mu=0;const b=P.map((p,i)=>{const x=p[0]-cx,y=p[1]-cy;mu+=w[i]*(x*x+y*y);return[w[i]*x,-w[i]*y]});return{w,b,x:(v[0]-cx)/mu,y:(v[1]-cy)/mu}});
  const carry=Qs=>pre.map(({w,b,x,y})=>{let qx=0,qy=0,sx=0,sy=0;for(let i=0;i<N;i++){const X=Qs[i][0],Y=Qs[i][1];qx+=w[i]*X;qy+=w[i]*Y;sx+=b[i][0]*X-b[i][1]*Y;sy+=b[i][0]*Y+b[i][1]*X}return[qx+sx*x-sy*y,qy+sx*y+sy*x]});
  [0,1,2].forEach(i=>{const c=i===1?V:carry(all[i]);c.forEach(p=>uv[i].push((p[0]+MID[i][0])/W,1-(p[1]+MID[i][1]-Y0)/H))});
  // legs: strips along each limb
  const S=8,legs=Object.entries(LEG).map(([name,l])=>{const c=l.j.map((J,i)=>{let p=[];for(let k=0;k<4;k++)for(let s=0;s<S;s++)p.push(J[k].map((v,q)=>mix(v,J[k+1][q],s/S)));p.push(J[4]);for(let r=0;r<2;r++)p=p.map((v,k)=>k&&k<p.length-1?v.map((x,q)=>(p[k-1][q]+2*x+p[k+1][q])/4):v);return p.map(v=>[...loc(v,i),v[2]])}),o={name,l,c,o:V.length,n:c[0].length};ix[name]=[];
    const side=P=>P.map((p,k)=>{const a=P[Math.max(0,k-1)],b=P[Math.min(P.length-1,k+1)],d=Math.hypot(b[0]-a[0],b[1]-a[1])||1;return[-(b[1]-a[1])/d,(b[0]-a[0])/d]});o.side=side;
    const sd=c.map(side);for(let k=0;k<o.n;k++)for(const e of [-1,0,1]){V.push([0,0]);zz.push(l.z*clip(k/6));[0,1,2].forEach(i=>uv[i].push((c[i][k][0]+MID[i][0]+sd[i][k][0]*e*c[i][k][2])/W,1-(c[i][k][1]+MID[i][1]+sd[i][k][1]*e*c[i][k][2]-Y0)/H));const near=l.z>0?clip((k-1)/7):1;ed.push(near,e);[0,1,2].forEach(i=>ok.push(l.ok[i]<1?clip((l.ok[i]-k/(o.n-1))/.1+.02):1))}
    for(let k=0;k<o.n-1;k++)for(let e=0;e<2;e++){const a=o.o+3*k+e;ix[name].push(a,a+1,a+3,a+1,a+4,a+3)}return o});
  const index=[...ix.farHind,...ix.farFore,...ix.body,...ix.nearFore,...ix.nearHind],nv=V.length;
  const shape=(i,j,t)=>{const Q=marks(i,j,t),o=new Float32Array(nv*3),put=(k,x,y,z)=>{o[3*k]=x/UNIT;o[3*k+1]=-y/UNIT;o[3*k+2]=z};carry(Q).forEach((p,k)=>put(k,p[0],p[1],0));
    legs.forEach(g=>{const A=g.c[i],B=g.c[j],C=geo(A,B,t,0),r=T.length+U.length+g.l.ride,ox=Q[r][0]+mix(A[0][0]-all[i][r][0],B[0][0]-all[j][r][0],t),oy=Q[r][1]+mix(A[0][1]-all[i][r][1],B[0][1]-all[j][r][1],t);const D=C.map(p=>[p[0]+ox,p[1]+oy]),sd=g.side(D);D.forEach((p,k)=>{const w=mix(A[k][2],B[k][2],t);[-1,0,1].forEach((e,q)=>put(g.o+3*k+q,p[0]+sd[k][0]*e*w,p[1]+sd[k][1]*e*w,zz[g.o+3*k+q]))})});return o};
  const FR=26,film=[];for(let s=0;s<3;s++)for(let f=0;f<FR;f++)film.push(shape(s,(s+1)%3,f/FR));
  const share={};[['uvA',0],['uvB',1],['uvC',2]].forEach(([n,i])=>share[n]=new THREE.Float32BufferAttribute(uv[i],2));share.ed=new THREE.Float32BufferAttribute(ed,2);share.ok=new THREE.Float32BufferAttribute(ok,3);share.uv=share.uvB;const nor=new Float32Array(nv*3);for(let i=0;i<nv;i++)nor[3*i+2]=1;share.normal=new THREE.BufferAttribute(nor,3);
  const HEAD='attribute vec2 uvA,uvB,uvC,ed;attribute vec3 ok;varying vec2 a_,b_,c_,e_;varying vec3 o_;',VERT='a_=uvA;b_=uvB;c_=uvC;e_=ed;o_=ok;';
  const FRAG=`vec3 g=wt*o_;g/=max(1e-3,g.x+g.y+g.z);vec3 A=vec3(texture2D(ta,a_).r,texture2D(ta,b_).r,texture2D(ta,c_).r);float cov=dot(g,A)*smoothstep(0.,.55,e_.x)*(1.-smoothstep(.86,1.,abs(e_.y)));float cw=max(fwidth(cov),.02),ca=clamp((cov-cut)/cw+.5,0.,1.);if(ca<=.02)discard;g*=A+.02;g/=g.x+g.y+g.z;vec3 pic=texture2D(tc,a_).rgb*g.x+texture2D(tc,b_).rgb*g.y+texture2D(tc,c_).rgb*g.z;`;
  // one dog. tint: paper colour, shade: how much of the drawing shows
  const make=({tint=0xffffff,shade=1,wash=.8,glow=.2}={})=>{const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(film[0].slice(),3));for(const k in share)g.setAttribute(k,share[k]);g.setIndex(index);
    const u={tc:{value:col},ta:{value:alpha},wt:{value:new THREE.Vector3(1,0,0)},cut:{value:.46},shade:{value:shade},wash:{value:wash},show:{value:1}};
    const mat=paper({color:tint,slots:u,glow,bump:.5,head:HEAD,vert:VERT,body:FRAG+`diffuseColor.a=ca;float w1=fbm(vec3(b_*vec2(26.,6.),2.)),w2=fbm(vec3(b_*vec2(60.,13.),7.));vec3 coat=mix(vec3(1.,.90,.74),vec3(.86,.88,.95),smoothstep(.25,.75,w1));coat=mix(coat,vec3(.96,.78,.62),smoothstep(.40,.85,w2)*.7);float li=dot(pic,vec3(.33));pic=mix(pic,pow(pic,vec3(1.35)),.6);ink*=mix(vec3(1.),pic*mix(vec3(1.),coat,wash*smoothstep(.15,.6,li)),shade);float n9=vn(vec3(b_*vec2(90.,18.),3.));if(n9>show*1.05)discard;`});
    const f=mat.onBeforeCompile;mat.onBeforeCompile=s=>{f(s);s.fragmentShader='varying vec2 a_,b_,c_,e_;varying vec3 o_;'+s.fragmentShader};
    const m=new THREE.Mesh(g,mat);mat.alphaToCoverage=true;m.frustumCulled=false;m.castShadow=true;m.receiveShadow=true;m.u=u;
    const dm=new THREE.MeshDepthMaterial({depthPacking:THREE.RGBADepthPacking,side:THREE.DoubleSide});dm.onBeforeCompile=s=>{Object.assign(s.uniforms,u);s.vertexShader=HEAD+'\n'+s.vertexShader.replace('#include <begin_vertex>','#include <begin_vertex>\n'+VERT);s.fragmentShader='uniform sampler2D tc,ta;uniform vec3 wt;uniform float cut;varying vec2 a_,b_,c_,e_;varying vec3 o_;\n'+s.fragmentShader.replace('void main() {','void main() {'+FRAG)};m.customDepthMaterial=dm;
    // phase 0 gathered, 1 striding, 2 stretched, then back to 0
    m.run=ph=>{ph=((ph%3)+3)%3;const x=ph*FR,i=Math.floor(x)%film.length,j=(i+1)%film.length,q=x-Math.floor(x),a=film[i],b=film[j],p=g.attributes.position;for(let k=0;k<a.length;k++)p.array[k]=a[k]+(b[k]-a[k])*q;p.needsUpdate=true;const s=Math.floor(ph),t=ph-s,w=[0,0,0],e=t*t*(3-2*t);w[s]=1-e;w[(s+1)%3]+=e;u.wt.value.set(...w)};m.run(0);return m};
  return{make,shape,nv}}
