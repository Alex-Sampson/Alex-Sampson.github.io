// The sound effects. The rules, and the reason for each sound, are in _design/what-i-do/sound-plan.md:
// only the important moments sound, and most of them are a strum. woodblock is kept for the steps toward pi, the hops toward the hole, the computer, and the map pages landing on the globe.
// every note is taken from the chord the music is playing at that moment. there is no metal and no glass.
import {SOLO} from './words.js';import {ERAS,S0,ST,PLAY,ATLAS} from './pace.js';import {clip,mix,TAU} from './instruments.js';
// the meadowlark's song: five clear whistles, then a quick run down. [seconds, length, step of the chord]. the bird on screen opens its bill to the same list
export const SONG={at:2.0,len:2.0,notes:[[0,.24,5],[.32,.15,4],[.54,.30,6],[.92,.15,3],[1.13,.22,4],[1.42,.07,6],[1.50,.07,5],[1.58,.07,4],[1.66,.07,3],[1.74,.20,2]]};
const span=(n,f)=>[...Array(n)].map((_,i)=>f(i,n>1?i/(n-1):0)),ease=x=>x*x*(3-2*x);

/* ---- pitch ---- C(d,base): the d-th note of the current chord, counting up from base. S(d,base): the same in the current scale */
const walk=(pcs,d,b)=>{let m=b;const has=x=>pcs.includes(((x%12)+12)%12);while(!has(m))m++;for(;d>0;d--)do m++;while(!has(m));for(;d<0;d++)do m--;while(!has(m));return m};
const C=(d,b=62)=>ch=>walk(ch[1].map(x=>x%12),d,b),S=(d,b=62)=>ch=>walk(ch[2],d,b);
const root=(f,y,a,b)=>{for(let i=0;i<40;i++){const m=(a+b)/2;f(m)<y?a=m:b=m}return a};

/* ---- the score ----  a note is [seconds since arriving, instrument, pitch, strength, left to right (-1 to 1), more] */
const strum=(t,v,p=0,o={})=>[t,'chord',null,v,p,{slow:.030,...o}],up=(t,v,p=0,o={})=>strum(t,v,p,{how:'U',slow:.028,...o}),roll=(t,v,p=0,o={})=>strum(t,v,p,{slow:.085,...o});
const pick=(t,d,v=.5,p=0,b=62)=>[t,'pick',C(d,b),v,p],drum=(t,v,p=0,o)=>[t,'drum',38,v,p,o];
const bow=(t,m,len,v,p=0)=>[t,'bow',m,v,p,{len}];
const SING=(t0,v,pan)=>SONG.notes.map(([t,d,s])=>[t0+t,d>.1?'lark':'chirp',C(s,74),v*(d>.1?1:.85),pan]);
// red pen: when each score is written on the homework (from the page's own drawing order)
const SCORES=[2.29,8.12,12.44];
// the machine's page: the stamp lands at 2.0, and the pen starts at 3.55. the times come from the page's own drawing order (aipage.html prints them). ROWS: when each new layer of dots is complete
const WP=t=>3.55+t*1.127,ROWS=[1.47,2.22,3.12,4.17];
const TALE=(k,a)=>S0+ST*k+PLAY[0]+(PLAY[1]-PLAY[0])*a;   // the four stories, on the clock in jobs.js. k: which one. a: how far along, 0 to 1
const ERA=(k,u=0)=>ERAS[k].s+u*ERAS[k].d;                 // the eras, on the clock in eras.js. u: how much of drawing k is done, 0 to 1
// the word MATH in the computer's own code, as it is on the card: a knock for every 1. the line runs back and forth
const BITS=[...'MATH'].flatMap((c,r)=>[...c.charCodeAt(0).toString(2).padStart(8,'0')].map((b,i)=>[b,(r*8+(r%2?7-i:i)+.5)/32,r])).filter(b=>b[0]==='1');
// the flight on the signatures page: the same curve the picture draws
const FLY=u=>{const a=TAU*1.3*u-1.25;return[-1.08+2.12*u+.17*Math.sin(2*a+.4),.86+.47*Math.sin(a)+.24*(u-.5)]};
// the atlas: when each page touches the globe, on the clock in charts.js. sixteen pages, then the red one and the blue one
const LAND=[2.65,2.98,3.31,3.82,4.15,4.48,5.17,5.5,5.83,6.7,7.03,7.54,7.87,8.25,8.53,8.86].map(t=>(t+1.42)*ATLAS);
// a journey between cities: a strum at each stop
const TRIP=(t0,len,n)=>span(n,(i,u)=>strum(t0+u*len,.44+.12*u,mix(.35,.05,u),{slow:.045}));
// toward pi: the light jumps 1 mark, then 4, then 1, then 5
const PI=[1,4,1,5].flatMap((d,i)=>span(d,j=>[1.4*i+.5+.7*root(ease,(j+1)/d,0,1)-(j===d-1?.03:0),'knock',()=>[69,74,79,83][i]+(j===d-1?0:-2),j===d-1?.95:.52,mix(-.25,.5,(j+1)/10)]));

// at: scenes, by film position. loop: [first second, length], and then what happens in round n. a picture that repeats is only heard `most` times
const at={
 0:{ev:[roll(.25,.50)]},
 2:{ev:SCORES.map(t=>strum(t,.56,.25)).concat([roll(13.16,.60,.2)])},
 5:{ev:[...span(10,(i,u)=>{const[x,y]=FLY(u);return pick(.3+5.6*u,Math.round((y-.32)*8.5),.50,clip(x*.65,-.8,.8),55)}),strum(6.3,.44,.1,{slow:.05}),strum(6.7,.46,.35,{slow:.05,top:4}),strum(7.1,.52,-.3,{slow:.06})]},
 // every page is a block of wood as it lands on the globe, and the row climbs as the globe is covered. the red page and the blue page are what it was for
 6:{ev:[...LAND.map((t,i)=>[t,'knock',C([0,2,1,3,1,3,2,4,2,4,3,5,3,5,4,6][i],67),.60+.016*i,.18+.14*Math.sin(i*2.4)]),[11.28*ATLAS,'temple',C(0,55),.80,.05],[12.18*ATLAS,'temple',C(2,55),.90,.4],strum(11.28*ATLAS,.58,.05,{slow:.045}),strum(12.18*ATLAS,.68,.4,{slow:.045})]},
 // the piece lifts from the left page, crosses, and settles on the right one: same notes, same order, bent
 6.5:{loop:[4.9,9.6],most:2,round:()=>[...span(4,i=>pick(.75+i*.24,i,.58,-.7+.08*i,57)),...[0,2,3,5].map((d,i)=>pick(3.35+i*.24,d,.58,.45+.08*i,57)),strum(4.30,.42,.6,{top:4})]},
 // seven strips set off together, and lie flat on the far side
 7:{ev:[roll(.3,.46,-.5),strum(7.5,.54,.6,{slow:.05})]},
 // one tone, and one more overtone of it for each wave that is added, until it is a bowed string. then the greyhound
 8:{ev:[1,2,3,4,5,6,8,10,12,16].map((k,i)=>[i?.5+8*((Math.max(k,1.4)-1)/59)**(1/2.3):.45,'wave',k,1/k**1.05,0]).concat([roll(8.6,.66,.2)])},
 9:{ev:[strum(.35,.56,-.6),strum(1.22,.56,.6)]},
 // the heart becomes a hand
 13:{ev:[roll(9.15,.60,.55,{slow:.11})]},
 // the digits of pi. then the open fifth, hollow in the middle, where pi should be
 13.5:{ev:[...PI,bow(6.3,45,5,.55),bow(6.3,52,5,.42)]},
 // hops that shrink, heard once. where the last should land, there is only something low
 14:{loop:[.8,12],most:1,round:()=>[...[1,2,3,4,5,6].map(n=>[1+6.2*root(u=>6*u*u*(2-u),n-.03,0,1),n<4?'temple':'knock',S(Math.round(7*(1-.6**n)),57),.66*.90**n,mix(.6,-.1,1-.5**n)]),bow(7.4,38,3.2,.60,-.15),bow(7.4,45,3.2,.34,-.15)]},
 // a scale that goes down for ever and never gets lower: each step sounds in several octaves, and the loud ones are always in the middle
 14.5:{ev:[],loop:[1.6,11.29],soft:.88,round:()=>span(7,i=>{const p=walk([0,2,4,5,7,9,10],-i,81);return[0,1,2,3].map(o=>{const m=p-12*o;return[i*1.613,'felt',()=>m,.80*Math.exp(-(((m-59)/12)**2)),.12]}).filter(e=>e[3]>.03)}).flat()},
 15:{ev:TRIP(.35,5.45,2)},
 17:{loop:[.8,19],most:1,round:()=>[0,9.5].map(t=>strum(t+6.45,.56,.3,{slow:.045}))},
 // same start, same finish, different middle
 18:{loop:[1,14],most:1,round:()=>[0,7.84].flatMap(t=>[strum(t,.44,0),strum(t+6.16,.54,0,{slow:.045})])},
 19:{ev:TRIP(.35,7.45,4)},
 // one strum more at each milestone; then the bird sings
 20:{ev:[strum(.35,.78,.2),...SING(SONG.at,1,.35)]},
 21:{ev:[strum(.35,.66,.1),strum(.90,.78,.25),...SING(SONG.at,1,.35)]},
 22:{ev:[strum(.30,.60,.05),strum(.80,.68,.15),strum(1.30,.82,.25,{slow:.045}),...SING(SONG.at,1,.35)]},
 23:{ev:[strum(.12,.62,.1),drum(.12,.46,.1)]},
 // the last page to turn gold is the one that matters
 25:{ev:[roll(9.7,.60,.1)]},
 // the stamp. then "why?", and a light strum as each new layer of dots is complete, and the reason
 27:{ev:[[2.0,'thud',40,1,.35],drum(2.0,.55,.35),...span(3,i=>pick(WP(.17+.24*i),i*2,.60,.1,59)),...ROWS.map((t,i)=>up(WP(t),.34+.03*i,.35,{slow:.05})),roll(WP(11.2),.72,.15)]},
 // the hill: thunder, far away, on the drum
 27.3:{ev:[1.6,8.4].flatMap((t0,k)=>span(13,(i,u)=>drum(t0+2.3*u+.05*Math.sin(i*7),(.50-.10*k)*Math.sin(Math.PI*(.12+.88*u))**1.2+.05,.5-.6*u,{far:1})))},
 // the bloom goes outward from the sword, one string for each ring of flowers. then the bird sings
 27.6:{ev:span(15,(i,u)=>pick(.10+5.0*u**1.15,[0,1,2,2,3,4,3,4,5,5,6,7,6,7,8][i],.50-.06*u,(i%2?1:-1)*(.08+.60*u),55)).concat([roll(5.5,.70,0),...SING(SONG.at,1,.25)])},
 // six eras, each in its own voice
 28:{ev:[
   ...[50,62,57,55,62].map((m,i)=>[ERA(0,.06+.20*i),'pick',()=>m,.70,.1]),                                                  // one string, stopped at a half, two thirds, three quarters
   ...span(9,(i,u)=>[ERA(1,.05+.88*u),'lute',S([0,2,4,2,5,4,3,5,7][i],69),.44,mix(0,.4,u)]),                                  // a lute, running
   ...span(12,(i,u)=>[ERA(2,.04+.90*u),'felt',C([0,1,2,3,4,5,6,5,4,5,6,8][i],45),.56+.16*Math.sin(Math.PI*u),mix(-.1,.4,u)]),   // a piano, sweeping
   ...[[0,4],[.34,3],[.67,5]].map(([u,d])=>bow(ERA(3,.02+u),C(d,50),1.45,.50,.2)),                                            // strings, very strict
   ...BITS.map(([b,u,r])=>[ERA(4,.09+.80*u),'knock',C([4,2,3,0][r],72),.46,mix(-.1,.5,u)]),                                   // the ones in the code
   ...span(5,(i,u)=>pick(ERA(5,.06+.80*u),[0,2,4,5,7][i],.52,mix(0,.5,u),57)),roll(ERA(5,1)+.15,.62,.3)]},
 // two routes that wander, cross, and end together. guitar for Alex, cello for Scott
 30:{ev:[...span(9,(i,u)=>pick(.45+7.9*u,[0,2,4,3,5,3,4,6,5][i],.52,.35+.32*Math.sin(i*2.5),62)),...(SOLO?[]:span(9,(i,u)=>bow(.62+7.6*u,C([4,3,5,2,3,1,4,3,2][i],50),.86,.42,.35-.32*Math.sin(i*2.5+.6)))),strum(8.85,.78,.4,{slow:.045})]},
 // the jobs chart: the tallest bar stops growing
 30.3:{ev:[strum(2.66,.66,.45,{slow:.045})]},
 // four stories, and one sound for the moment each is about: the clue, the check mark, the picture coming clear, the lock
 30.6:{ev:[roll(TALE(0,.68),.56,.1),strum(TALE(1,.93),.56,.2,{slow:.045}),roll(TALE(2,.90),.56,.1,{slow:.06}),[TALE(3,.79),'thud',40,.66,.05],strum(TALE(3,.79)+.04,.60,.1)]},
 // everything has smoothed out
 31:{loop:[.4,9.5],most:2,round:()=>[roll(7.7,.52,.2,{slow:.06})]},
 // the question from the title, answered
 32:{ev:[drum(.5,.40),roll(.5,.70),...SING(SONG.at+1.6,1,.25)]}};
for(const k in at)if(at[k].ev)at[k].ev.sort((a,b)=>a[0]-b[0]);

// on the way: [film position, ...the same, forward only?]. scrolling back plays them backwards. only the big moves are here
const run=(a,b,base,ds=[0,1,2,3,4],v=.34)=>ds.map((d,i)=>pick(mix(a,b,i/(ds.length-1)),d,v+.03*i,mix(-.4,.4,i/(ds.length-1)),base)),only=e=>{e[6]=1;return e};   // a very slow strum
const way=[
 // the cover opens, and the first page lifts out
 only(drum(.43,.38,-.4)),...run(.61,.92,57),
 // the stack of pages comes to rest
 only(drum(3.93,.50,.25)),
 // the greyhound leaps off the page
 ...run(9.05,9.72,57,[0,2,4,5,4,2,1],.42),
 // night falls. later, the ground is cut away
 only(bow(11.15,38,4.5,.60,-.2)),only(bow(11.17,45,4.5,.40,.2)),only(bow(14.14,38,3.5,.55)),
 // morning
 ...run(15.40,15.86,57),
 // it takes off
 ...run(22.42,22.92,50,[0,1,2,3,4,5,6,7,8,9]),
 // the hill comes up, dark. then the sun, and the first flowers
 only(drum(27.14,.46,0,{far:1})),...run(27.40,27.575,50,[0,1,2,3,4,5,6,7,8]),
 // the map opens
 ...run(29.16,29.80,57,[0,1,2,3,4,5,6]),strum(29.88,.48,.2),
 // the back cover
 only(drum(31.835,.50))].sort((a,b)=>a[0]-b[0]);

/* ---- the player ---- H: how to play things, from sound.js */
export function cues(ctx,H){
  const LA=.09,seen={},R=(s=>()=>{s=s*16807%2147483647;return s/2147483647})(23);let f0=null,g0=null,t0=null,bus=null,solo=null,where=null,next={};
  const hit=([,I,p,v,pan=0,o={}],t,to=H.fx)=>{const ch=H.chordAt(t),d=o.far?H.far:to;
    if(I==='chord'){H.strum(ch,t,v,{...o,p:pan,to:d});return}
    if(I==='wave'){const a=v*.105,x=ctx.createOscillator(),g=ctx.createGain(),end=Math.max(t+1.5,(next.wave||t)+9.2);x.frequency.value=146.83*p;const l=ctx.createOscillator(),m=ctx.createGain();l.frequency.value=5.1;m.gain.setValueAtTime(0,t);m.gain.linearRampToValueAtTime(9,end-1);l.connect(m);m.connect(x.detune);g.gain.setValueAtTime(0,t);g.gain.linearRampToValueAtTime(a,t+.45);g.gain.setValueAtTime(a,end-.6);g.gain.linearRampToValueAtTime(0,end+1.6);x.connect(g);g.connect(to);for(const y of[x,l]){y.start(t);y.stop(end+1.7)}return}
    const m=typeof p==='function'?p(ch):p;
    if(I==='bow'){H.arco(m,t,o.len||3,v*1.05,{p:pan,to:to===H.fx||!solo?(H.solo||(H.solo=H.cello(H.fx))):solo,at:.35});return}
    H.play(I,m,t,v,{p:pan,to:d})};
  const every=(k,now,lo,hi)=>{if(!next[k]||next[k]<now-1)next[k]=now+lo*.4;if(next[k]>now+LA)return false;next[k]+=lo+(hi-lo)*R();return true};
  return{step(){},
    // now: seconds on the audio clock. t: film seconds. f: film position. tau(x): seconds since arriving at x. gait: where the dog is in its stride, 0 to 3
    frame(now,t,f,tau,gait){
      const df=f0===null?0:f-f0,dt=t0===null?0:t-t0;
      if(df&&Math.abs(df)<.15)for(const e of way)if(df>0?e[0]>f0&&e[0]<=f:!e[6]&&e[0]<=f0&&e[0]>f)hit(e,now+.012);
      // the scene we are at has its own volume knob, so that leaving early fades what it had begun
      let key=null;for(const k in at)if(Math.abs(f-k)<.012)key=k;
      if(key!==null&&key!==where){if(bus){const b=bus;setTimeout(()=>b.disconnect(),2500)}bus=ctx.createGain();bus.connect(H.fx);solo=H.cello(bus);where=key}
      else if(where!==null&&Math.abs(f-where)>.12&&bus){const b=bus;b.gain.setTargetAtTime(0,now,.45);if(!ctx.startRendering)setTimeout(()=>b.disconnect(),3000);bus=null;solo=null;where=null}
      if(key!==null&&bus){const Q=at[key],first=seen[key]===undefined&&key==='0',T=first?(next.t0=t,0):key==='0'?t-next.t0:tau(+key);let a=seen[key]??(T<.6?-1:T);if(a>T+.3)a=-1;else if(T-a>.6&&a>=0)a=T;const b=T+LA;
        if(key==='8'&&a<.45&&b>=.45)next.wave=now;
        for(const e of Q.ev||[])if(e[0]>a&&e[0]<=b)hit(e,now+Math.max(.004,e[0]-T),bus);
        if(Q.loop){const[s,L]=Q.loop;for(let n=Math.max(0,Math.floor((a-s)/L));n<=Math.min((Q.most||1e9)-1,Math.floor((b-s)/L));n++){const v=Math.max(.45,(Q.soft||.82)**n);for(const e of Q.round(n)){const x=s+n*L+e[0];if(x>a&&x<=b)hit([0,e[1],e[2],e[3]*v,e[4],e[5]],now+Math.max(.004,x-T),bus)}}}
        seen[key]=b}
      if(dt>0&&dt<.3){
        // the heart, on the pulse the picture beats to
        const Hb=f>10.93&&f<12.4?(Math.abs(f-11)<.012?clip((tau(11)-.3)/1.2)*mix(1,.72,clip((tau(11)-9)/6)):clip((f-10.93)/.04)*clip((12.4-f)/1.1)):0;
        if(Hb>.03)for(const[x,I,v]of[[.075,'lub',1],[.285,'dub',.8]]){const ph=y=>y*1.15-x,k=Math.floor(ph(t+LA));if(k>Math.floor(ph(t0+LA)))hit([0,I,40,v*Hb,.22],now+Math.max(.004,(k+x)/1.15-t))}
        // the dog's four footfalls, in its long low stride
        const G=f>9.8&&f<10.35?clip((f-9.8)/.15)*clip((10.35-f)/.2)*(f>9.99?mix(1,.5,clip((tau(10)-5)/5)):1):0;
        if(G>.03&&g0!==null&&gait!==undefined)for(const[x,m,v]of[[1.62,38,.42],[1.86,38,.28],[2.36,45,.38],[2.60,45,.26]]){const y=(gait+1.9*.05)%3,z=(g0+1.9*.05)%3;if(y>=z?x>z&&x<=y:x>z||x<=y)hit([0,'drum',m,v*G,m>40?.42:.25],now+.05)}
        // night: crickets, a long way off, each keeping its own time
        const Z=f>11.5&&f<15.2?clip((f-11.5)/.3)*clip((15.2-f)/.3):0;
        if(Z>.05)for(const[k,lo,hi,m,p]of[['c1',1.02,1.10,96,-.75],['c2',1.33,1.45,94.6,.8],['c3',2.3,3.6,97.2,.2]])if(every(k,now,lo,hi)&&Math.sin(t*.21+m)>-.35)hit([0,'cricket',m,Z*(.6+.4*R()),p,{far:1}],now+.03);
        // paint: as many drops as are in the air
        const c17=Math.max(0,tau(17)-.8)%19,c18=(Math.max(0,tau(18)-1)%14)/14,hump=x=>x>0&&x<1?Math.sin(Math.PI*x):0;
        const Q=Math.abs(f-17)<.02?hump(c17/6.5)+hump((c17-9.5)/6.5):Math.abs(f-18)<.02&&tau(18)>1?.6*(hump(c18/.44)+hump((c18-.56)/.44)):Math.abs(f-16)<.02?.8*hump((tau(16)-.3)/4.3):0;
        if(Q>.02&&R()<1-Math.exp(-dt*8*Q))hit([0,'drop',C(R()*7|0,74),.40+.40*R(),Math.abs(f-18)<.02?.25+.65*R():R()*1.1-.2],now+.01+R()*.04)}
      f0=f;t0=t;g0=gait},
    get list(){return{at,way}}}}
