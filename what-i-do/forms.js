import {THREE,clip,mix,smooth,again,tex,canvas} from './kit.js';
// The space of shapes. One closed surface M; every location (x, z) of the world is one way for M to sit in space.
// The heart, the hand and the greyhound are three locations. Everything else is filled in continuously, so neighbors always look alike.
const NR=28,NA=192,RHO=[...Array(NR)].map((_,i)=>1-Math.pow(1-i/(NR-1),1.55));
export async function forms(heartPic,handPic,{heart:HP,hand:NP,dog:DP}){
  const raw=await again(async q=>{const r=await fetch((window.ROOT||'')+'media/forms.bin'+q);if(!r.ok)throw 0;return new Int16Array(await r.arrayBuffer())}),AW=900,AH=660;
  const atlas=tex(canvas(AW,AH,x=>{x.fillStyle='#f3e9da';x.fillRect(0,0,AW,AH);x.drawImage(heartPic,0,0,440,660);x.globalCompositeOperation='multiply';x.drawImage(handPic,450,0,450,606)}),true);
  // a coarser or finer copy of the surface: ring by ring, front then back, with a shared rim
  const lod=(dr,da)=>{const rings=[];for(let r=NR-1;r>0;r-=dr)rings.unshift(r);const n=NA/da,m=rings.length,V=[[0,0,1]];for(const r of rings)for(let k=0;k<n;k++)V.push([r,k*da,1]);const b0=V.length;V.push([0,0,-1]);for(const r of rings.slice(0,-1))for(let k=0;k<n;k++)V.push([r,k*da,-1]);
    const f=(i,k)=>1+i*n+(k+n)%n,b=(i,k)=>i===m-1?f(i,k):b0+1+i*n+(k+n)%n,id=[];for(let k=0;k<n;k++){id.push(0,f(0,k+1),f(0,k),b0,b(0,k),b(0,k+1));for(let i=0;i<m-1;i++)id.push(f(i,k),f(i+1,k+1),f(i+1,k),f(i,k),f(i,k+1),f(i+1,k+1),b(i,k),b(i+1,k),b(i+1,k+1),b(i,k),b(i+1,k+1),b(i,k+1))}
    const N=V.length,T=[0,1,2].map(q=>new Float32Array(N*3)),S=new Float32Array(N*3),U=[new Float32Array(N*2),new Float32Array(N*2)],back=[.7,.8,1];V.forEach(([r,k,s],i)=>{for(let q=0;q<3;q++){const o=3*(q*NR*NA+r*NA+k);T[q][3*i]=raw[o]/12000;T[q][3*i+1]=raw[o+1]/12000;T[q][3*i+2]=raw[o+2]/12000*(s>0?1:-back[q])}
      const th=RHO[r]*Math.PI/2,a=k/NA*2*Math.PI;S[3*i]=Math.sin(th)*Math.sin(a);S[3*i+1]=Math.sin(th)*Math.cos(a);S[3*i+2]=Math.cos(th)*s;
      for(let q=0;q<2;q++){const o=3*(q*NR*NA+Math.min(r,NR-4)*NA+k),x=raw[o]/12000,y=raw[o+1]/12000;U[q][2*i]=q?(450+450*(x/1.62+.5))/AW:440*(x/1.3333+.5)/AW;U[q][2*i+1]=1-(q?606*(.47-y/2.25):660*(.5-y/2))/AH}});return{N,id,T,S,U}};
  const kern=(x,z,[a,b],r0,r1)=>1-smooth(r0,r1,Math.hypot(x-a,z-b));
  const zero={h:0,n:0,d:0,b:0,far:0,l5:0,l3:0,l4:0,st:0,wa:0,tw:0,bd:0,fl:0,cin:0,gap:0},lerp=(p,q,t)=>Object.fromEntries(Object.keys(zero).map(k=>[k,mix(p[k]||0,q[k]||0,t)]));
  // the route: heart straight into hand, every point of one moving to its partner on the other
  const route=r=>{const m=smooth(.05,.95,r);return{...zero,h:1-m,n:m}};
  const RT=[...Array(33)].map((_,i)=>{const a=i/32;return[mix(HP[0],NP[0],a),mix(HP[1],NP[1],a)-1.7*Math.sin(Math.PI*a),a]});
  const at=(x,z)=>{let bd=1e9,ba=0;for(const [a,b,r] of RT){const d=Math.hypot(a-x,b-z);if(d<bd){bd=d;ba=r}}const w=.8*(1-smooth(1.2,4.8,bd))*smooth(.02,.2,ba);const q=at0(x,z);return w>0?lerp(q,route(ba),w):q};
  const at0=(x,z)=>{const dH=Math.hypot((x-HP[0])*.86,(z-HP[1])*(z>HP[1]?.34:1));let h=Math.pow(1-smooth(1.8,15,dH),1.5),n=kern(x,z,NP,.6,7.2),d=kern(x,z,DP,.6,6.6);n*=n;d*=d;const s=h+n+d;if(s>1){h/=s;n/=s;d/=s}
    const far=smooth(2.4,14,dH),l=Math.sin(x*.47-z*.52+1.2),b=1-h-n-d;
    return{h,n,d,b,far,l5:Math.max(0,l)**1.3*.46*far,l3:Math.max(0,-l)**1.3*.42*far,l4:Math.max(0,Math.sin(x*.55+z*.38+2.4))**1.5*.50*far,st:.46*Math.sin(z*.61-x*.21+2.1)*far,wa:.66*Math.max(0,Math.sin(x*.36+z*.63+.3))*far,tw:1.5*Math.cos(x*.33-z*.47)*far,bd:.42*Math.sin(x*.58+z*.21+1)*far,fl:.30*Math.max(0,l)*far}};
  // a waist that closes. every finite n is a surface; the limit is not. gap: what the limit would have to look like
  const pinch=(n,gap=0)=>({...zero,h:1,cin:.985*(1-Math.pow(.58,n)),gap});
  const put=(q,L,out,o=0)=>{const {N,T,S}=L,H=T[0],K=T[1],D=T[2],{h,n,d,b,l5,l3,l4,st,wa,tw,bd,fl,cin=0,gap=0}=q,sy=Math.exp(st),sx=1/Math.sqrt(sy);let lo=9;
    for(let i=0;i<N;i++){const j=3*i;let X=0,Y=0,Z=0;if(b>.001){const x=S[j],y=S[j+1],z=S[j+2],rh=Math.hypot(x,y),a=Math.atan2(x,y);let r=.80*(1+l5*rh**4*Math.cos(5*a)+l3*rh**3*Math.cos(3*a)+l4*(x**4+y**4+z**4-.6)*1.6);const w=1-wa*Math.exp(-((y*1.0)**2)/.10),py=y*r*sy;let px=x*r*sx*w,pz=z*r*sx*w*(1-fl);const c=Math.cos(tw*py),s=Math.sin(tw*py);X=(px*c+pz*s+bd*(py*py-.3))*b;Y=py*b;Z=(pz*c-px*s)*b}
      if(h){X+=h*H[j];Y+=h*H[j+1];Z+=h*H[j+2]}if(n){X+=n*K[j];Y+=n*K[j+1];Z+=n*K[j+2]}if(d){X+=d*D[j];Y+=d*D[j+1];Z+=d*D[j+2]}if(cin||gap){const u=(Y+.10)/.34,c=1-cin*Math.exp(-u*u);X=(X-.02)*c+.02;Z*=c;Y+=gap*Math.tanh((Y+.10)*9)}out[o+j]=X;out[o+j+1]=Y;out[o+j+2]=Z;if(Y<lo)lo=Y}
    for(let i=0;i<N;i++)out[o+3*i+1]-=lo+1};
  const col=c=>[(c>>16&255)/255,(c>>8&255)/255,(c&255)/255].map(v=>v**2.2),P5=[0xa9cdf0,0xf3b3b0,0xf8d88f,0xb0dcc4,0xcdbdf0].map(col),cr=col(0xfff6ea);
  const tint=(x,z,q)=>{const u=(.5+.5*Math.sin(x*.34+z*.26+.6))*4,i=Math.min(3,u|0),f=u-i,k=clip(1.25*(1-q.h-q.n));return P5[i].map((v,c)=>mix(cr[c],mix(v,P5[i+1][c],smooth(0,1,f)),k))};
  return{atlas,lod,at,pinch,put,tint,route,mixOf:q=>q.n/Math.max(1e-6,q.h+q.n),ink:q=>smooth(.45,.95,q.h+q.n)}}
