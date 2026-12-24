import {THREE,clip,mix,rng,paper,tex,canvas,NOISE} from './kit.js';
// The covers. The talk opens with the front of a clothbound book, which fills the whole screen, and ends with its back.
// The book takes the proportions of the screen it is shown on. side -1: hinged on the left (front cover). side 1: hinged on the right (back cover).
// The plane z=0 is where the first page lies.
export const shape=asp=>{const a=clip(asp/2.2)*2.2,H=Math.max(3.2,2.3/a);return[H*a,H]};
const TH=.34,GARNET=0x74303a;
// the hills and their contour lines are shared with the loading screen: see opening.js
const{hills,trace,width}=window.GROUND,contours=(x,w,h,flip,lw)=>{trace(w/h,flip).forEach((S,k)=>{x.lineWidth=lw?lw*(k%4===0?1.7:1):h*width(w/h,k);x.beginPath();for(const[p,q]of S){x.moveTo(p[0]*h,p[1]*h);x.lineTo(q[0]*h,q[1]*h)}x.stroke()})};
// where the outermost line is, at each place across the cover
const skyline=(A,flip)=>{const f=hills(A);return u=>{let v=.42;while(v<1&&f(flip?A-u:u,v)<.14)v+=.002;return v}};
// the meadowlark again, stamped: x and y as fractions of its length
export const BIRD=[[[1,.13],[.845,.105],[.80,.06],[.70,.02],[.60,.045],[.555,.11],[.55,.17],[.36,.40],[.14,.70],[0,.88],[.045,.90],[.16,.80],[.30,.79],[.46,.765],[.62,.68],[.73,.52],[.775,.34],[.765,.225],[.835,.165]],[[.47,.76],[.50,.93],[.44,.95],[.60,.95],[.525,.93],[.50,.76]]],CUTS=[[[.735,.285],[.69,.255],[.645,.47],[.665,.60],[.70,.50]],[[.50,.30],[.36,.46],[.14,.75],[.30,.66],[.47,.52],[.545,.36]]];
const bird=(x,X,Y,s,flip)=>{const D=L=>{x.beginPath();L.forEach(([a,b],i)=>x[i?'lineTo':'moveTo'](X+(flip?1-a:a)*s,Y+b*s));x.closePath()};x.save();x.globalCompositeOperation='destination-out';x.lineWidth=.11*s;x.lineJoin='round';D(BIRD[0]);x.stroke();x.restore();x.fillStyle='#fff';BIRD.forEach(L=>{D(L);x.fill()});x.save();x.globalCompositeOperation='destination-out';CUTS.forEach(L=>{D(L);x.fill()});x.beginPath();x.arc(X+(flip?1-.735:.735)*s,Y+.085*s,.016*s,0,7);x.fill();x.restore()};
/* How the stamp sits in the cloth. A hot die presses the foil down, so its edge is a short slope, and the cloth around it sinks a little toward it.
   Worked out once from the drawing. in each pixel: the slope of the cloth across and up, and how far it has sunk. the crisp edge itself is worked out in the shader. */
const press=(mask,H)=>{const w=mask.width>>1,h=mask.height>>1,px=h/H,src=canvas(w,h,x=>x.drawImage(mask,0,0,w,h)).getContext('2d').getImageData(0,0,w,h).data,A=new Float32Array(w*h),T=new Float32Array(w*h);for(let i=0;i<w*h;i++)A[i]=src[4*i]*src[4*i+3]/65025;
  // three running averages in each direction come very close to a smooth blur
  const blur=(a,r)=>{let p=a.slice(),q=T;for(let n=0;n<3;n++)for(const[L,M,dl,dm]of[[h,w,w,1],[w,h,1,w]]){const k=1/(2*r+1);for(let l=0;l<L;l++){const o=l*dl;let v=0;for(let j=-r;j<=r;j++)v+=p[o+dm*Math.min(M-1,Math.max(0,j))];for(let m=0;m<M;m++){q[o+dm*m]=v*k;v+=p[o+dm*Math.min(M-1,m+r+1)]-p[o+dm*Math.max(0,m-r)]}}const t=p;p=q;q=t===a?new Float32Array(w*h):t}return p.slice()};
  const wide=blur(A,Math.max(2,Math.round(.013*px))),o=new Uint8Array(4*w*h),z=v=>Math.max(1,Math.min(255,Math.round(128+v*127)));
  for(let y=0;y<h;y++)for(let x=0;x<w;x++){const i=y*w+x,j=4*((h-1-y)*w+x);o[j]=z(-.011*px/2*(wide[y*w+Math.min(w-1,x+1)]-wide[y*w+Math.max(0,x-1)]));o[j+1]=z(-.011*px/2*(wide[Math.max(0,y-1)*w+x]-wide[Math.min(h-1,y+1)*w+x]));o[j+2]=255*wide[i];o[j+3]=255}
  const t=new THREE.DataTexture(o,w,h);t.generateMipmaps=true;t.minFilter=THREE.LinearMipmapLinearFilter;t.magFilter=THREE.LinearFilter;t.anisotropy=8;t.needsUpdate=true;return t};
// wide and tall: the title, broken for a wide cover and for a tall one. foot: small lines under it
export function book({side,asp,wide,tall,foot=[],env}){
  const G=new THREE.Group(),R=rng(17),back=side>0,[BW,BH]=shape(asp),A=BW/BH,big=innerWidth>=700,N=big?3.4e6:1.5e6,h=Math.round(Math.sqrt(N/A)),w=Math.round(h*A),bin=[];let rise=0;
  // everything stamped in gold is drawn once, as a mask. the cloth itself is woven in the shader, so it stays sharp up close
  const mask=canvas(w,h,x=>{x.strokeStyle=x.fillStyle='#fff';x.lineCap='round';const flip=back&&A<1,top=skyline(A,flip),box=[],lines=A>=1?wide:tall,m=(A>=1?.085*w:.10*w);
    const face=(z,wt,f)=>x.font=`${wt} ${z}px ${f}`,S='"Source Serif 4",Georgia,serif',P='"IBM Plex Sans",sans-serif',fit=(L,wt,f,z,W)=>{face(100,wt,f);return Math.min(z,100*W/Math.max(...L.map(l=>x.measureText(l).width)))};
    x.textAlign='left';let z=fit(lines,400,S,A>=1?.150*h:Math.min(.175*w,.085*h),w-2*m),y=(A>=1?.13*h:.115*h)+z*.78;face(z,400,S);x.letterSpacing=-.02*z+'px';for(const l of lines){x.fillText(l,m-.04*z,y);box.push([m+x.measureText(l).width,y+.22*z]);y+=z*1.08}
    if(foot.length){x.letterSpacing='0px';let q=fit(foot,500,P,A>=1?.030*h:Math.min(.040*w,.0215*h),w-2*m);y+=q*.4;foot.forEach((l,i)=>{face(q,i?400:500,P);x.fillText(l,m,y);box.push([m+x.measureText(l).width,y+.25*q]);y+=q*1.55})}
    // the hills keep clear of the lettering, and so does the bird
    let d=0;for(const[r,yb]of box)for(let u=m;u<=r;u+=w/60)d=Math.max(d,yb/h+.035-top(u/h));d=Math.min(d,.22);x.save();x.translate(0,d*h);contours(x,w,h,flip);rise=d;x.restore();
    if(!back){const fx=(A>=1?.76:.72)*A,g=(top(fx)+d)*h;let s=A>=1?Math.min(.27*h,.31*w):Math.min(.19*h,.31*w);const hits=()=>box.some(([r,yb])=>r+.035*w>fx*h-.5*s&&yb+.012*h>g-.935*s);while(s>.10*h&&hits())s*=.97;bird(x,fx*h-.50*s,g-.935*s,s,true)}});
  const mk=tex(mask);mk.generateMipmaps=true;mk.minFilter=THREE.LinearMipmapLinearFilter;mk.anisotropy=16;const pr=press(mask,BH);bin.push(mk,pr);
  const cloth=gold=>{const m=new THREE.MeshStandardMaterial({color:GARNET,envMap:env,envMapIntensity:1.25,emissive:0x1c0a0c,emissiveIntensity:.5,side:THREE.DoubleSide});m.defines={USE_UV:''};m.customProgramCacheKey=()=>'cloth'+gold+side;const u={mk:{value:gold?mk:null},pr:{value:gold?pr:null},sz:{value:new THREE.Vector2(BW,BH)}};
    // LX, LY: the cover's own two directions, as the camera sees them. the light comes from the upper left
    m.onBeforeCompile=s=>{Object.assign(s.uniforms,u);s.vertexShader='varying vec3 LX,LY;\n'+s.vertexShader.replace('#include <begin_vertex>','#include <begin_vertex>\nLX=normalize(normalMatrix*vec3(1.,0.,0.));LY=normalize(normalMatrix*vec3(0.,1.,0.));');
      s.fragmentShader=(gold?'uniform sampler2D mk,pr;':'')+'uniform vec2 sz;varying vec3 LX,LY;\n'+NOISE+'\n'+s.fragmentShader.replace('#include <map_fragment>',`vec2 cq=vUv*sz;float far=smoothstep(.55,.12,fwidth(cq.y)*95.),jx=${gold?(back?'(1.-vUv.x)*sz.x':'vUv.x*sz.x'):'9.'},gd=0.,dip=0.,shade=0.,sheen=0.,soft=0.,lit=0.,rim=0.;vec2 slope=vec2(0.);
      ${gold?`{vec2 e=max(vec2(.0021),fwidth(cq)*.75)/sz;float m0=texture2D(mk,vUv).r,l=texture2D(mk,vUv-vec2(e.x,0.)).r,r=texture2D(mk,vUv+vec2(e.x,0.)).r,b=texture2D(mk,vUv-vec2(0.,e.y)).r,t=texture2D(mk,vUv+vec2(0.,e.y)).r;vec4 q=texture2D(pr,vUv);
        gd=smoothstep(.14,.86,m0);dip=q.b;vec2 g=vec2(l-r,b-t);slope=((q.rg*255.-128.)/127.*.45+g*.25*step(0.,dot(-g,vec2(-.64,.77))))*(1.-gd)+g*.16*gd;
        // sunk below the cloth: the upper left wall throws its shadow onto the foil, and the cloth at the lower right catches the light
        vec2 toL=vec2(-.64,.77);float th=mix(.30,1.,smoothstep(.22,.62,q.b));shade=0.;for(int i=1;i<=5;i++)shade+=clamp(m0-texture2D(mk,vUv+toL*(.0046*float(i))*th/sz).r,0.,1.)*.2;
        soft=clamp(1.6*(q.b-texture2D(pr,vUv+toL*.030*th/sz).b),0.,1.);lit=dot(-(q.rg*255.-128.)/127.,toL);rim=dot(-g,toL);if(gd>.001)sheen=.5+.5*sin(cq.x*1.25-cq.y*1.05+2.6*vn(vec3(cq*vec2(.8,.6),2.))+5.*dot(normalize(vViewPosition),normalize(LX)));}`:''}
      float wv=(.5+.25*sin(cq.x*620.)*cos(cq.y*310.)+.25*sin(cq.y*620.)*cos(cq.x*310.))*far+.5*(1.-far),sl=vn(vec3(cq*vec2(26.,240.),1.))*.5+vn(vec3(cq*vec2(240.,26.),2.))*.5,gv=exp(-pow((jx-.20)/.030,2.));
      float hgt=.0016*wv*(1.-.86*gd)-.016*gv;diffuseColor.rgb*=.80+.20*wv+.26*(sl-.5)+.10*fb3(vec3(cq*1.3,4.));diffuseColor.rgb*=1.-.42*gv;
      diffuseColor.rgb*=mix(clamp(1.+.45*max(lit,0.)+1.1*max(rim,0.),1.,1.75),1.,gd);
      // the foil lies at the bottom
      diffuseColor.rgb=mix(diffuseColor.rgb,mix(vec3(.66,.40,.16),vec3(.80,.56,.26),sheen)*(.95+.10*sl)*mix(vec3(1.),vec3(.20,.11,.09),pow(shade,.85))*(1.-.12*soft),gd);`)
     .replace('#include <roughnessmap_fragment>','float roughnessFactor=mix(.95,.36+.10*sl,gd);').replace('#include <metalnessmap_fragment>','float metalnessFactor=.80*gd;')
     .replace('#include <normal_fragment_maps>',`{vec3 sx=dFdx(-vViewPosition),sy=dFdy(-vViewPosition);vec3 r1=cross(sy,normal),r2=cross(normal,sx);float dt=dot(sx,r1);normal=normalize(abs(dt)*normal-sign(dt)*(dFdx(hgt)*r1+dFdy(hgt)*r2));
      // the pressed edge, and foil that is never perfectly flat, so its shine drifts across the cover
      vec2 wa=vec2(0.);if(gd>.001)wa=gd*vec2(vn(vec3(cq*vec2(1.5,1.1),5.))-.5,vn(vec3(cq*vec2(1.1,1.7),8.))-.5)*.20;normal=normalize(normal-(slope.x+wa.x)*normalize(LX)-(slope.y+wa.y)*normalize(LY));}`)};bin.push(m);return m};
  const face=cloth(1),plain=cloth(0),keep=m=>{bin.push(m);if(m.map)bin.push(m.map);return m};
  // endpaper: pale blue with the same hills
  const blue=flip=>keep(paper({map:tex(canvas(Math.round(900*A),900,(x,w,h)=>{x.fillStyle='#cddde2';x.fillRect(0,0,w,h);x.strokeStyle='#9bb9c5';contours(x,w,h,flip,2.4)}),true),color:0xffffff}));
  const mesh=(g,m,cast=true)=>{const o=new THREE.Mesh(g,m);o.castShadow=cast;o.receiveShadow=true;bin.push(g);return o};
  const cover=new THREE.Group(),board=mesh(new THREE.BoxGeometry(BW,BH,.045),plain),art=mesh(new THREE.PlaneGeometry(BW-.004,BH-.004),face,false),inn=mesh(new THREE.PlaneGeometry(BW-.10,BH-.10),blue(!back),false);
  cover.position.set(side*BW/2,0,.014);board.position.set(-side*BW/2,0,.0225);art.position.set(-side*BW/2,0,.0465);inn.position.set(-side*BW/2,0,-.0012);inn.rotation.y=Math.PI;cover.add(board,art,inn);G.add(cover);
  const far=mesh(new THREE.BoxGeometry(BW,BH,.045),plain);far.position.z=-TH-.034;G.add(far);
  // spine: a gently rounded strip of cloth
  const sp=mesh(new THREE.CylinderGeometry(.30,.30,BH,18,1,true,-.70,1.40),plain);sp.rotation.y=side*Math.PI/2;sp.position.set(side*(BW/2-.225),0,-TH/2-.006);G.add(sp);
  // the pages: a block with ruled edges. in front, its first page is the endpaper; at the back, the last page holds the small square that ends a proof
  const ruled=turn=>{const t=tex(canvas(64,512,(x,w,h)=>{x.fillStyle='#efe6d4';x.fillRect(0,0,w,h);for(let i=0;i<60;i++){x.fillStyle=`rgba(110,86,60,${.10+.22*R()})`;x.fillRect(w*R(),0,.8+R(),h)}}),true);if(turn)t.rotation=Math.PI/2;return keep(paper({map:t,color:0xffffff}))},pg=keep(paper({color:0xfaf5ea})),ex=ruled(0),ey=ruled(1);
  const last=()=>keep(paper({map:tex(canvas(Math.round(900*A),900,(x,w,h)=>{x.fillStyle='#faf5ea';x.fillRect(0,0,w,h);x.fillStyle='#1e2b2a';x.fillRect(w/2-20,h/2-20,40,40)}),true),color:0xffffff}));
  const block=mesh(new THREE.BoxGeometry(BW-.12,BH-.11,TH),[ex,ex,ey,ey,back?last():blue(back),pg]);block.position.set(side*.03,0,-TH/2-.006);G.add(block);
  G.traverse(o=>o.frustumCulled=false);
  return{G,rise,W:BW,H:BH,asp,top:BH/2,open(k){cover.rotation.y=side*2.80*k},free(){bin.forEach(o=>o.dispose())}}}
