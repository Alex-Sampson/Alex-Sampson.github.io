// Every instrument in the talk. Nothing is recorded: each note is worked out once, before it is needed, and kept.
// All of it is wood, string, skin or voice. There is no metal and no glass, so nothing pings.
export const SR=44100,hz=m=>440*2**((m-69)/12),clip=(x,a=0,b=1)=>Math.max(a,Math.min(b,x)),mix=(a,b,t)=>a+(b-a)*t,TAU=2*Math.PI;
export const rng=s=>()=>{s|=0;s=s+0x6D2B79F5|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296};
const buf=(sec,f)=>{const n=Math.round(sec*SR),b=new AudioBuffer({length:n,numberOfChannels:1,sampleRate:SR});f(b.getChannelData(0),n);return b};
// one ringing partial: frequency, strength, how long it rings, where it starts
const tone=(o,N,f,a,tau,ph=0)=>{if(f>SR*.45)return;const n=Math.min(N,Math.round(tau*9*SR)),w=TAU*f/SR,c=2*Math.cos(w),k=Math.exp(-1/tau/SR);let y1=Math.sin(ph-w),y2=Math.sin(ph-2*w),e=a;for(let i=0;i<n;i++){const y=c*y1-y2;y2=y1;y1=y;o[i]+=y*e;e*=k}};
const edge=(o,n,at,rel)=>{const A=Math.round(at*SR),L=Math.round(rel*SR);for(let i=0;i<A&&i<n;i++)o[i]*=.5-.5*Math.cos(Math.PI*i/A);for(let i=0;i<L&&i<n;i++)o[n-1-i]*=i/L};
const level=(o,v)=>{let p=0;for(const x of o)p=Math.max(p,Math.abs(x));if(p)for(let i=0;i<o.length;i++)o[i]*=v/p};
const click=(o,R,sec,v,lp)=>{let l=0,q=0;const n=Math.round(sec*7*SR);for(let i=0;i<n&&i<o.length;i++){const x=R()*2-1;l+=(x-l)*lp;q+=(l-q)*.05;o[i]+=(l-q)*v*Math.exp(-i/SR/sec)}};

// a guitar: a string plucked at a point along its length, heard through a wooden box
const box=f=>(1+.9*Math.exp(-(((f-112)/30)**2))+.75*Math.exp(-(((f-218)/48)**2))+.35*Math.exp(-(((f-410)/95)**2)))/(1+(f/3400)**2);
const pluck=(sec,{at,roll,ring,tap,nail})=>(m,R)=>buf(sec,(o,n)=>{const f=hz(m),T=ring*mix(1.15,.42,clip((m-38)/45));
  for(let k=1;k<=26&&f*k<7000;k++){const a=Math.sin(k*Math.PI*at)/k**roll*box(f*k),t=T/(1+.17*(k-1)+.006*k*k),F=f*k*Math.sqrt(1+.00005*k*k);tone(o,n,F,a,t,0);if(k<9)tone(o,n,F*1.0005,a*.30,t*1.8,.6)}
  for(const[F,a,t]of[[104,.16,.040],[207,.12,.028],[388,.05,.016]])tone(o,n,F,a*tap,t,0);click(o,R,.0022,nail,.55);edge(o,n,.0022,.5);level(o,.8)});
// a hollow block of wood, struck. size stretches how long it rings
const block=(size,parts)=>(m,R)=>buf(.42*size,(o,n)=>{const f=hz(m);for(const[r,a,t]of parts)tone(o,n,f*r,a,t*size,r*1.3);tone(o,n,f*.985,.30,.016*size,.5);click(o,R,.0011,.55,.7);edge(o,n,.0007,.05);level(o,.8)});

// [lowest note, highest note, semitones between drawings, how to draw one]
export const VOICES={
  pick:[38,88,3,pluck(2.8,{at:.23,roll:1.28,ring:1.05,tap:1,nail:.05})],
  strum:[38,79,3,pluck(3.4,{at:.15,roll:1.10,ring:1.30,tap:.55,nail:.09})],
  lute:[50,88,3,pluck(1.7,{at:.10,roll:.86,ring:.62,tap:.4,nail:.14})],
  bass:[28,55,3,m=>buf(2.2,(o,n)=>{const f=hz(m);[[1,1,.62],[2,.55,.42],[3,.30,.26],[4,.16,.15],[5,.09,.10],[7,.04,.05]].forEach(([k,a,t])=>tone(o,n,f*k,a,t,0));tone(o,n,96,.18,.03);edge(o,n,.006,.4);level(o,.8)})],
  knock:[62,98,3,block(1,[[1,1,.040],[1.52,.22,.020],[2.41,.30,.013],[3.86,.12,.007]])],
  temple:[45,76,3,block(1.7,[[1,1,.052],[1.58,.30,.026],[2.52,.24,.013],[4.1,.08,.006]])],
  // a piano with a strip of felt between hammer and string
  felt:[33,90,3,(m,R)=>buf(3.8,(o,n)=>{const f=hz(m),T=mix(2.4,.70,clip((m-36)/54));for(let k=1;k<=10;k++){const F=f*k*Math.sqrt(1+.0003*k*k),a=Math.exp(-.62*(k-1))/(1+(F/1500)**2),t=T/(1+.5*(k-1));tone(o,n,F*.9998,a,t,R()*6);tone(o,n,F*1.0003,a*.6,t*1.5,R()*6)}for(const[F,a]of[[86,.10],[142,.07]])tone(o,n,F,a,.03);edge(o,n,.010,.6);level(o,.8)})],
  drum:[36,48,4,(m,R)=>buf(1.5,(o,n)=>{const f=hz(m);let ph=0;for(let i=0;i<n;i++){const t=i/SR;ph+=TAU*f*(1+.20*Math.exp(-t/.030))/SR;o[i]=Math.sin(ph)*Math.exp(-t/.30)}[[1.59,.45,.17],[2.14,.32,.12],[2.65,.22,.08],[3.6,.14,.05]].forEach(([r,a,t])=>tone(o,n,f*r,a,t,r));click(o,R,.006,.25,.10);edge(o,n,.005,.4);level(o,.8)})],
  // a wooden stamp coming down on a page on a desk
  thud:[40,40,1,(m,R)=>buf(.7,(o,n)=>{[[78,1,.070],[131,.8,.050],[214,.65,.034],[347,.42,.020],[602,.20,.010]].forEach(([f,a,t],i)=>tone(o,n,f,a,t,i*.7));click(o,R,.004,.6,.25);edge(o,n,.0015,.1);level(o,.8)})],
  // the meadowlark: one steady, clear whistle with a soft start and end. long and short
  ...Object.fromEntries([['lark',.34,.013,.10],['chirp',.13,.006,.055]].map(([k,sec,a,b])=>[k,[76,100,4,m=>buf(sec,(o,n)=>{const f=hz(m);for(let i=0;i<n;i++){const t=i/SR,w=TAU*f*t+.10*Math.sin(TAU*6.5*t);o[i]=(Math.sin(w)+.10*Math.sin(2*w)+.035*Math.sin(3*w))*(1-.25*t/sec)}edge(o,n,a,b);level(o,.8)})]])),
  // the two sounds of a heart: valves closing. the higher parts are what a phone can play
  lub:[40,40,1,()=>buf(.32,(o,n)=>{[[46,1,.060],[71,.9,.050],[104,.75,.040],[158,.5,.026],[236,.18,.014]].forEach(([f,a,t],i)=>tone(o,n,f,a,t,i*.4));edge(o,n,.012,.1);level(o,.8)})],
  dub:[40,40,1,()=>buf(.24,(o,n)=>{[[58,.8,.040],[92,1,.034],[141,.8,.026],[214,.45,.016],[310,.14,.010]].forEach(([f,a,t],i)=>tone(o,n,f,a,t,i*.4));edge(o,n,.008,.08);level(o,.8)})],
  drop:[69,93,4,m=>buf(.24,(o,n)=>{let ph=0;const f=hz(m);for(let i=0;i<n;i++){const t=i/SR;ph+=TAU*f*(1+.30*clip(t/.055)**1.3)/SR;o[i]=Math.sin(ph)*Math.exp(-t/.030)*clip(t/.0025)}edge(o,n,.001,.05);level(o,.8)})],
  // a cricket, a long way off: three or four soft pulses
  cricket:[96,96,1,()=>buf(.26,(o,n)=>{for(let j=0;j<4;j++){const s=Math.round((.012+j*.046)*SR),L=Math.round(.026*SR);for(let i=0;i<L;i++){const t=i/SR;o[s+i]+=Math.sin(TAU*3900*t)*Math.sin(Math.PI*i/L)**2*(.7+.1*j)}}level(o,.8)})]};
// how loud each one is asked to play, so that a strength of 1 means about the same for all of them
export const LOUD={pick:.50,strum:.34,lute:.36,bass:.52,knock:.40,temple:.52,felt:.36,drum:.80,thud:.76,lark:.17,chirp:.16,lub:.80,dub:.60,drop:.55,cricket:.05};

// drawn a little at a time, so that the picture never waits for it
const wait=()=>new Promise(r=>setTimeout(r,4));let made=null;
export const prepare=()=>made||(made=(async()=>{const R=rng(7),B={};for(const k in VOICES){const[a,b,d,draw]=VOICES[k];B[k]=[];for(let m=a;m<=b;m+=d){B[k].push([m,draw(m,R)]);await wait()}}return B})());

// The room, drawn at the rate this device plays at.
export const hall=rate=>{const R=rng(5),n=Math.round(rate*2.6),b=new AudioBuffer({length:n,numberOfChannels:2,sampleRate:rate});for(let c=0;c<2;c++){const o=b.getChannelData(c);let l=0,h=0,e=0;const hp=1-Math.exp(-TAU*170/rate);for(let i=0;i<n;i++){const t=i/rate,k=mix(.46,.06,clip(t/1.5))*SR/rate;l+=((R()*2-1)-l)*k;h+=(l-h)*hp;o[i]=(l-h)*Math.exp(-t/.66)*clip(t/.014);e+=o[i]*o[i]}e=1/Math.sqrt(e);for(let i=0;i<n;i++)o[i]*=e}return b};
