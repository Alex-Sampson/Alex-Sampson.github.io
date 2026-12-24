import * as THREE from 'three';
export {THREE};
export const clip=x=>Math.min(1,Math.max(0,x)),mix=(a,b,t)=>a+(b-a)*t,V=(x=0,y=0,z=0)=>new THREE.Vector3(x,y,z),D=Math.PI/180;
export const smooth=(a,b,x)=>{const t=clip((x-a)/(b-a));return t*t*(3-2*t)};
export const rng=s=>()=>(s=s*16807%2147483647)/2147483647;
// a value that follows film time: kf(p,[[0,1],[2,5],...]). It comes to rest at the talk's stops and flows through every moment in between.
export const isRest=q=>q%1===0||q===6.5||q===13.5||q===14.5;
// one smooth curve through the listed values: no kink at a key, no overshoot between keys
export const flow=(p,q,v,k)=>{const h=q[k]-q[k-1],u=clip((p-q[k-1])/h),n=v[k].length,o=new Array(n);const sl=(i,j)=>(v[i][j]-v[i-1][j])/(q[i]-q[i-1]),tg=(i,j)=>{if(i<=0||i>=q.length-1||isRest(q[i]))return 0;const a=sl(i,j),b=sl(i+1,j);if(a*b<=0)return 0;const w1=2*(q[i+1]-q[i])+q[i]-q[i-1],w2=q[i+1]-q[i]+2*(q[i]-q[i-1]);return(w1+w2)/(w1/a+w2/b)},u2=u*u,u3=u2*u;for(let j=0;j<n;j++)o[j]=(2*u3-3*u2+1)*v[k-1][j]+(3*u2-2*u3)*v[k][j]+h*((u3-2*u2+u)*tg(k-1,j)+(u3-u2)*tg(k,j));return o};
export const kf=(p,k)=>{const n=k.length,ar=Array.isArray(k[0][1]),out=v=>ar?v.slice():v;if(p<=k[0][0])return out(k[0][1]);for(let i=1;i<n;i++)if(p<=k[i][0]){const c=k.t||(k.t=[k.map(x=>x[0]),k.map(x=>ar?x[1]:[x[1]])]),o=flow(p,c[0],c[1],i);return ar?o:o[0]}return out(k[n-1][1])};
export const NOISE=`
float h1(vec3 p){p=fract(p*.1031);p+=dot(p,p.zyx+31.32);return fract((p.x+p.y)*p.z);}
float vn(vec3 p){vec3 i=floor(p),f=fract(p);f=f*f*(3.-2.*f);return mix(mix(mix(h1(i),h1(i+vec3(1,0,0)),f.x),mix(h1(i+vec3(0,1,0)),h1(i+vec3(1,1,0)),f.x),f.y),mix(mix(h1(i+vec3(0,0,1)),h1(i+vec3(1,0,1)),f.x),mix(h1(i+vec3(0,1,1)),h1(i+vec3(1,1,1)),f.x),f.y),f.z);}
float fbm(vec3 p){float a=.5,s=0.;for(int i=0;i<5;i++){s+=a*vn(p);p=mat3(.0,.8,.6,-.8,.36,-.48,-.6,-.48,.64)*p*2.03+1.7;a*=.5;}return s;}
float fb3(vec3 p){float a=.55,s=0.;for(int i=0;i<3;i++){s+=a*vn(p);p=mat3(.0,.8,.6,-.8,.36,-.48,-.6,-.48,.64)*p*2.03+1.7;a*=.5;}return s;}`;
export const RES={value:new THREE.Vector2(1,1)};
export const raw=h=>new THREE.Color().setHex(h,THREE.LinearSRGBColorSpace);
// Paper: a matte sheet with fibres that glows a little when the light is behind it.
// slots: extra pictures multiplied onto the sheet. body: more GLSL that edits "ink" (a multiplier) or "paper".
export function paper({map=null,color=0xfaf6ef,slots={},body='',vert='',head='',bump=1,defs='',side=THREE.DoubleSide,alpha=false,glow=.30,...more}={}){
  const m=new THREE.MeshStandardMaterial({color,map,roughness:1,metalness:0,side,...more});m.defines={USE_UV:''};m.u=slots;if(alpha)m.alphaTest=.5;
  m.customProgramCacheKey=()=>body+vert+head+bump+glow;
  m.onBeforeCompile=s=>{Object.assign(s.uniforms,slots);
    const un=Object.entries(slots).map(([k,v])=>`uniform ${v.value===null||v.value?.isTexture?'sampler2D':v.value?.isVector4?'vec4':v.value?.isVector3?'vec3':v.value?.isColor?'vec3':'float'} ${k};`).join('');
    s.vertexShader=un+head+'\n'+s.vertexShader.replace('#include <begin_vertex>','#include <begin_vertex>\n'+vert);
    s.fragmentShader=un+NOISE+'\n'+s.fragmentShader.replace('#include <map_fragment>',`#include <map_fragment>
      {float fb=vn(vec3(vUv*vec2(310.,430.),3.)),fc=fb3(vec3(vUv*vec2(38.,900.),7.));diffuseColor.rgb*=.965+.03*fb+.03*fc;vec3 ink=vec3(1.);vec2 z=vUv;${body}
      diffuseColor.rgb*=pow(ink,vec3(2.2));}`)
     .replace('#include <normal_fragment_maps>',`#include <normal_fragment_maps>
      normal=normalize(normal+${bump.toFixed(2)}*.075*(vec3(vn(vec3(vUv*vec2(240.,340.),1.)),vn(vec3(vUv*vec2(340.,240.),9.)),.5)-.5));`)
     .replace('#include <lights_fragment_end>',`#include <lights_fragment_end>
      #if NUM_DIR_LIGHTS > 0
      reflectedLight.directDiffuse+=diffuseColor.rgb*directionalLights[0].color*max(dot(-normal,directionalLights[0].direction),0.)*${glow.toFixed(2)}*RECIPROCAL_PI*vec3(1.,.95,.88);
      #endif`)};
  return m}
// Ink: a pen line with a width in world units, pressure that varies, and a moving end.
export function ink(pts,{color=0x1e2b2a,width=.02,min=1.1,opacity=1,closed=false,order=5,press=.35,depth=true,dash=0,near=.0006}={}){   // near: how far the line is pulled toward the camera, so that it never sinks into its paper
  const n=pts.length,pos=new Float32Array(n*6),nxt=new Float32Array(n*6),prv=new Float32Array(n*6),sd=new Float32Array(n*2),al=new Float32Array(n*2),idx=[],g=new THREE.BufferGeometry();
  const G=(p,i)=>Array.isArray(p[i])?p[i]:[p[i].x,p[i].y,p[i].z];
  const fill=p=>{let L=0,o=G(p,0),tot=0;const Ls=[0];for(let i=1;i<n;i++){const q=G(p,i);tot+=Math.hypot(q[0]-o[0],q[1]-o[1],(q[2]||0)-(o[2]||0));Ls.push(tot);o=q}
    for(let i=0;i<n;i++){const a=G(p,i),b=i<n-1?G(p,i+1):closed?G(p,1):a.map((v,k)=>2*v-G(p,i-1)[k]),c=i?G(p,i-1):closed?G(p,n-2):a.map((v,k)=>2*v-G(p,1)[k]);for(let k=0;k<2;k++){const j=(2*i+k)*3;pos[j]=a[0];pos[j+1]=a[1];pos[j+2]=a[2]||0;nxt[j]=b[0];nxt[j+1]=b[1];nxt[j+2]=b[2]||0;prv[j]=c[0];prv[j+1]=c[1];prv[j+2]=c[2]||0;sd[2*i+k]=k?1:-1;al[2*i+k]=Ls[i]/(tot||1)}}m.uniforms.len.value=tot};
  const m=new THREE.ShaderMaterial({transparent:true,depthTest:depth,depthWrite:false,side:THREE.DoubleSide,polygonOffset:true,polygonOffsetFactor:-2,polygonOffsetUnits:-2,uniforms:{c:{value:raw(color)},w:{value:width},mn:{value:min},res:RES,o:{value:opacity},from:{value:0},to:{value:1},len:{value:1},press:{value:press},dash:{value:dash}},
    vertexShader:NOISE+`attribute vec3 nxt,prv;attribute float side,along;uniform float w,mn,len,press;uniform vec2 res;varying float s,a,hw,fd;void main(){mat4 M=projectionMatrix*modelViewMatrix;vec4 p=M*vec4(position,1.),q=M*vec4(nxt,1.),r=M*vec4(prv,1.);
      vec2 d1=normalize((q.xy/max(q.w,.01)-p.xy/max(p.w,.01))*res+1e-6),d2=normalize((p.xy/max(p.w,.01)-r.xy/max(r.w,.01))*res+1e-6),t=normalize(d1+d2+1e-5);float pr=1.-press+2.*press*vn(vec3(along*len*5.,1.,2.));
      float px=w*pr*projectionMatrix[1][1]*res.y*.5/max(p.w,.01),f=max(px,mn);fd=min(1.,px/f+.25);hw=f*.5+1.;p.xy+=vec2(-t.y,t.x)*side*hw*2./res*p.w;p.z-=${near.toFixed(6)}*p.w;s=side*hw;a=along;gl_Position=p;}`,
    fragmentShader:`uniform vec3 c;uniform float o,from,to,dash,len;varying float s,a,hw,fd;void main(){if(a<from||a>to||o<.004)discard;if(dash>0.&&fract(a*len/dash)>.55)discard;float e=1.-smoothstep(hw-1.6,hw,abs(s));gl_FragColor=vec4(c,o*e*fd);}`});
  for(let i=0;i<n-1;i++)idx.push(2*i,2*i+1,2*i+2,2*i+1,2*i+3,2*i+2);
  fill(pts);g.setAttribute('position',new THREE.BufferAttribute(pos,3));g.setAttribute('nxt',new THREE.BufferAttribute(nxt,3));g.setAttribute('prv',new THREE.BufferAttribute(prv,3));g.setAttribute('side',new THREE.BufferAttribute(sd,1));g.setAttribute('along',new THREE.BufferAttribute(al,1));g.setIndex(idx);
  const mesh=new THREE.Mesh(g,m);mesh.frustumCulled=false;mesh.renderOrder=order;mesh.u=m.uniforms;mesh.set=p=>{fill(p);for(const k of ['position','nxt','prv','along'])g.attributes[k].needsUpdate=true};return mesh}
// One dropped request should not stop the film: try each file up to four times.
export const again=async f=>{for(let i=0;;i++)try{return await f(i?'?'+i:'')}catch(e){if(i>2)throw Error('(a picture is missing)');await new Promise(r=>setTimeout(r,400*(i+1)))}};
export const picture=u=>again(async q=>{const i=new Image();i.src=(window.ROOT||'')+'media/'+u+q;await i.decode();return i});
export const tex=(img,srgb=false)=>{const t=new THREE.Texture(img);t.colorSpace=srgb?THREE.SRGBColorSpace:THREE.NoColorSpace;t.anisotropy=8;t.needsUpdate=true;return t};
export const canvas=(w,h,f)=>{const c=document.createElement('canvas');c.width=w;c.height=h;const x=c.getContext('2d');f(x,w,h);return c};
// Fold a sheet the way a hand does: each fold cuts the paper along a line and turns one side over.
export function dart(w,h){
  const T=h/2,cut=(poly,nx,ny,c)=>{const A=[],B=[];for(let i=0;i<poly.length;i++){const p=poly[i],q=poly[(i+1)%poly.length],a=p.f[0]*nx+p.f[1]*ny-c,b=q.f[0]*nx+q.f[1]*ny-c;if(a>=-1e-7)A.push(p);if(a<=1e-7)B.push(p);if(a*b<0&&Math.abs(a)>1e-7&&Math.abs(b)>1e-7){const t=a/(a-b),L=(u,v)=>u.map((x,k)=>x+(v[k]-x)*t),m={o:L(p.o,q.o),f:L(p.f,q.f)};A.push(m);B.push(m)}}return[A,B]};
  let P=[-1,1].map(s=>({s,k:[],v:[[0,T],[0,-T],[s*w/2,-T],[s*w/2,T]].map(p=>({o:p,f:p}))}));
  // creases: line through (0,T) at an angle; paper outside the line folds in
  const crease=(P,ang,id)=>P.flatMap(q=>{const nx=q.s*Math.cos(ang),ny=Math.sin(ang),[A,B]=cut(q.v,nx,ny,T*Math.sin(ang)),o=[];if(B.length>2)o.push({...q,v:B});if(A.length>2){o.push({...q,k:[...q.k,id],v:A.map(p=>{const d=p.f[0]*nx+p.f[1]*ny-T*Math.sin(ang);return{o:p.o,f:[p.f[0]-2*d*nx,p.f[1]-2*d*ny]}})})}return o});
  P=crease(P,45*D,0);P=crease(P,22.5*D,1);const wing=.20;
  P=P.flatMap(q=>{const [A,B]=cut(q.v,q.s,0,wing),o=[];if(A.length>2)o.push({...q,k:[...q.k,2],v:A});if(B.length>2)o.push({...q,v:B});return o});
  const tri=[];P.forEach(q=>{for(let i=1;i<q.v.length-1;i++)tri.push([q,q.s>0?[q.v[0],q.v[i],q.v[i+1]]:[q.v[0],q.v[i+1],q.v[i]]])});
  const g=new THREE.BufferGeometry(),pos=new Float32Array(tri.length*9),uv=new Float32Array(tri.length*6);tri.forEach(([q,t],i)=>t.forEach((p,j)=>{uv[6*i+2*j]=p.o[0]/w+.5;uv[6*i+2*j+1]=p.o[1]/h+.5}));
  g.setAttribute('position',new THREE.BufferAttribute(pos,3));g.setAttribute('uv',new THREE.BufferAttribute(uv,2));
  const rot=(p,ang,s,a)=>{const nx=s*Math.cos(ang),ny=Math.sin(ang),d=p[0]*nx+p[1]*ny-T*Math.sin(ang);const c=Math.cos(a),k=Math.sin(a);return[p[0]+nx*d*(c-1),p[1]+ny*d*(c-1),p[2]*c+d*k]};
  // a: how far each fold has gone, 0 to 1. [centre crease, corners, corners again, body, wings]
  g.fold=([crs,c1,c2,body,wings])=>{tri.forEach(([q,t],i)=>t.forEach((v,j)=>{let p=[v.o[0],v.o[1],0];
      if(q.k.includes(0))p=rot(p,45*D,q.s,Math.PI*c1*.994);if(q.k.includes(1))p=rot(p,22.5*D,q.s,Math.PI*c2*.99);
      if(q.k.includes(0))p[2]+=.004*c1;if(q.k.includes(1))p[2]+=.004*c2;
      if(q.k.includes(2)){const d=p[0]*q.s-wing,a=-wings*82*D;p=[q.s*(wing+d*Math.cos(a)-p[2]*Math.sin(a)*1),p[1],p[2]*Math.cos(a)+d*Math.sin(a)]}
      const b=(body*84+crs*26)*D,x=p[0]*q.s;p=[q.s*(x*Math.cos(b)-p[2]*Math.sin(b)),p[1],x*Math.sin(b)+p[2]*Math.cos(b)];
      pos.set(p,9*i+3*j)}));g.attributes.position.needsUpdate=true;g.computeVertexNormals()};
  g.fold([0,0,0,0,0]);return g}
// A strip of paper: torn at the two ends, cut clean along its length (rough = 1 tears those edges too). u: the size of the lettering it carries.
// Gives two outlines, the whole strip and, inside a pale rim, the part whose surface is still there.
export function torn(w,h,seed,u,rough=0){const r=rng(7919*(seed%997)+13),T=[...Array(64)].map(r),n=(x,o)=>{x+=o;const i=Math.floor(x),f=x-i,g=f*f*(3-2*f);return mix(T[(i%64+64)%64],T[((i+1)%64+64)%64],g)};
  const A=Math.min(.55*u,w*.12),a=.085*u*rough,lean=[(r()-.5)*.5*u,(r()-.5)*.5*u];
  const end=(y,o)=>A*(.62*n(y/(.62*u),o)+.38*n(y/(.17*u),o+9)),side=(x,o)=>a*(.6*n(x/(2.6*u),o)+.4*n(x/(.30*u),o+5)),rim=(t,o,b,c)=>b+c*n(t/(.34*u),o);
  const ring=q=>{const P=[],dx=Math.max(1.5,.13*u),nx=Math.ceil(w/dx),ny=Math.ceil(h/Math.max(1.2,.09*u)),L=y=>end(y,3)+Math.max(0,lean[0]*(y/h-.5)+Math.abs(lean[0])/2)+q*rim(y,21,.05*u,.20*u),R=y=>w-end(y,33)-Math.max(0,lean[1]*(y/h-.5)+Math.abs(lean[1])/2)-q*rim(y,41,.05*u,.20*u),Tp=x=>side(x,13)+q*rough*rim(x,51,.012*u,.050*u),B=x=>h-side(x,43)-q*rough*rim(x,11,.012*u,.050*u),x0=L(0),x1=R(0),x2=R(h),x3=L(h);
    for(let i=0;i<=nx;i++){const x=mix(x0,x1,i/nx);P.push([x,Tp(x)])}for(let i=1;i<ny;i++){const y=h*i/ny;P.push([R(y),Math.max(Tp(w),Math.min(B(w),y))])}for(let i=0;i<=nx;i++){const x=mix(x2,x3,i/nx);P.push([x,B(x)])}for(let i=1;i<ny;i++){const y=h*(1-i/ny);P.push([L(y),y])}return P};
  return[ring(0),ring(1)]}
