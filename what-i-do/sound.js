// The music: one small acoustic group and one tune, which changes with the story. The plan is in _design/what-i-do/sound-plan.md.
// The instruments are in instruments.js. The effects are in cues.js, and take their notes from the chord played here.
// The music clock is the film clock, at 69 beats a minute, which is also the pulse of the heart on screen.
import {cues} from './cues.js';import {LOUD,hall,hz,clip,rng,TAU} from './instruments.js';
export {prepare} from './instruments.js';
const BEAT=1/1.15,STEP=BEAT/4;

/* ---- harmony ---- name:[bass, the strings of the guitar from low to high]. night chords are in D minor */
const DAY=[1,2,4,6,7,9,11],NIGHT=[0,2,4,5,7,9,10];
const C={D:[38,[38,45,50,57,62,66]],D9:[38,[38,45,50,57,62,64]],Ac:[37,[49,52,57,61,64]],Bm:[35,[47,54,57,62,66]],G:[31,[43,50,55,59,66]],Gt:[31,[43,50,55,59,67]],Ga:[31,[43,50,57,59,62]],GD:[38,[38,50,55,59,66]],Df:[42,[42,50,57,62,66]],Em:[40,[40,47,52,55,62]],As:[33,[45,52,57,62,64]],A:[33,[45,52,57,61,64]],Fm:[42,[42,49,52,57,61]],F7:[42,[42,49,52,58,61]]};
const N={dm:[38,[38,45,53,57,62,65]],dm9:[38,[45,53,57,62,64]],dmC:[36,[48,53,57,62,65]],dmF:[41,[41,50,57,62,65]],Bb:[34,[46,53,57,62,65]],Bt:[34,[46,53,58,62,65]],Ft:[41,[41,48,57,60,65]],F:[41,[41,48,57,60,64]],C:[36,[48,55,60,62,64]],C7:[36,[48,55,58,60,64]],gm:[43,[43,50,58,62,65]],ed:[40,[40,46,55,58,62]],as:[33,[45,52,57,62,64]],a7:[33,[45,52,55,61,64]]};
for(const k in C)C[k].push(DAY);for(const k in N){N[k].push(NIGHT);C['n'+k]=N[k]}

/* ---- the tunes ---- [eighth, midi, length] */
const TUNES={
  // eight bars of four. it goes up like a question, and ends on one
  ask:{len:64,at:[[0,66,3],[3,69,1],[4,71,3],[7,69,1],[8,69,2],[10,64,4],[14,66,1],[15,67,1],[16,66,3],[19,69,1],[20,74,3],[23,73,1],[24,71,6],[32,67,3],[35,71,1],[36,74,2],[38,71,2],[40,69,3],[43,66,1],[44,69,4],[48,67,2],[50,66,2],[52,64,3],[55,62,1],[56,64,8]]},
  // the same, but the question is answered
  tell:{len:64,at:[[0,66,3],[3,69,1],[4,71,3],[7,69,1],[8,69,2],[10,64,4],[14,66,1],[15,67,1],[16,66,3],[19,69,1],[20,74,3],[23,73,1],[24,71,6],[32,67,3],[35,71,1],[36,74,2],[38,76,2],[40,78,3],[43,74,1],[44,69,4],[48,71,2],[50,69,2],[52,67,2],[54,64,2],[56,62,8]]},
  // in minor, in three: the nocturne
  night:{len:48,at:[[0,65,3],[3,69,1],[4,70,2],[6,69,4],[10,65,2],[12,72,3],[15,69,1],[16,72,2],[18,67,6],[24,70,3],[27,74,1],[28,70,2],[30,69,4],[34,65,2],[36,67,2],[38,65,2],[40,62,2],[42,64,6]]},
  // the same, for a slow waltz
  waltz:{len:48,at:[[0,69,4],[4,72,2],[6,76,3],[9,74,1],[10,72,2],[12,74,4],[16,69,2],[18,70,6],[24,72,4],[28,69,2],[30,70,2],[32,74,2],[34,70,2],[36,67,4],[40,64,2],[42,65,6]]},
  // in minor, at half the weight and twice the length: the lament
  lament:{len:64,at:[[0,65,3],[3,69,1],[4,70,1],[5,69,3],[8,69,3],[11,67,1],[12,65,4],[16,65,3],[19,69,1],[20,74,4],[24,69,6],[30,67,2],[32,70,4],[36,67,4],[40,69,4],[44,65,4],[48,67,3],[51,65,1],[52,64,4],[56,61,8]]}};
const HOME=['D','Ac','Bm','G','Gt','Df','Em','A'],BACK=['D','Ac','Bm','G','Em','Df','A','D'],NOX=['ndm','nBb','nF','nC','ngm','ndmF','ned','na7'];
/* ---- patterns, one mark for each sixteenth ----
   pick: which string, 0 is the lowest. strum: D down, d softly down, U up. wood: X x */
const P={open:'0.3.2.4.0.3.4.2.',roll:'0.2.3.4.3.2.4.3.',fast:'0243234202342432',three:'0..2..3..4..3.2.',trip:'0..3.4..1..3.4..',milonga:'0..3.41..2.41.3.',gallop:'0.120.230.340.43',nox:'0.1.2.3.4.3.',nox2:'0...2...3...',drops:'0.....3...4.....',five:'0132413204231'};
const S={gallop:'D.uuD.uuD.uuDuuu',warm:'D.....d.u.D...u.',soft:'D.......d.......',full:'D..uD.uuD..uD.uU',waltz:'....d...d...',lively:'D..uD.u.D..uD.uu'};
const W={soft:'..x...x...x...x.',walk:'x...x...x...x...',motor:'X.xxx.xxX.xxx.x.',pair:'....x.......x.x.'};
/* ---- the talk ---- each stretch of film, from the film position where it starts.
   c chords. m sixteenths in a bar. pad how much string section, and br how bright it is. bass. pick, strum [pattern, strength]. felt the same on piano.
   wood [pattern, strength, note]. tune [instrument, strength, octave, which]. in: bars before a part comes in. */
const SCENE=[
 {f:-1,c:HOME,pad:.20,br:900,bass:.25,pick:['drops',.30],tune:['pick',.86,0,'ask']},
 {f:.45,c:['D','G','Em','As'],pad:.25,br:900,bass:.50,pick:['open',.42]},
 {f:1.4,c:['Bm','G','D','As'],pad:.28,br:850,bass:.45,pick:['open',.34]},                                              // the red pen
 {f:2.3,c:['D','G','Bm','A'],pad:.45,br:1100,bass:.60,pick:['fast',.36],strum:['soft',.30]},                              // pages everywhere
 {f:3.7,c:['Gt','Df','Em','As'],pad:.35,br:900,bass:.50,pick:['open',.42],tune:['arco',.30,-12,'ask']},
 {f:4.5,c:['Bm','G','D','As'],pad:.40,br:1000,bass:.45,pick:['three',.32]},
 {f:5.5,c:['G','D','Em','A'],pad:.42,br:1100,bass:.55,pick:['roll',.38]},
 {f:6.56,c:['Em','Ga','D','As'],pad:.45,br:900,bass:.40,pick:['drops',.30]},
 {f:7.5,c:['G','A','Bm','Df'],pad:.35,br:1000,bass:.50,pick:['trip',.38]},
 {f:7.98,c:['D9','GD'],pad:.12,br:600,bass:.20},                                                                          // waves: the picture makes the sound here
 {f:8.4,c:['D9','GD','Bm','As'],pad:.35,br:900,bass:.35,pick:['drops',.34]},
 {f:9.3,c:['Bm','G','D','A'],pad:.30,br:1100,bass:.70,pick:['gallop',.30],strum:['gallop',.34]},                          // the greyhound
 {f:10.45,c:['D','Bm','Ga','As'],pad:.75,br:900,bass:.35},                                                                // the heart has the floor
 {f:11.16,c:['ndm9','nBb'],m:12,pad:.70,br:480,bass:.45,felt:['nox2',.30],night:1},                                       // the sky goes dark
 {f:11.7,c:NOX,m:12,pad:.55,br:520,bass:.42,felt:['nox',.40],tune:['felt',.52,0,'night'],night:1},                        // the nocturne
 {f:12.6,c:NOX,m:12,pad:.55,br:520,bass:.42,felt:['nox',.40],tune:['arco',.44,-12,'night'],night:1},
 {f:13.2,c:['ndm9','nBb'],m:12,pad:.62,br:460,bass:.25,night:1},                                                          // room for the knocks
 {f:13.75,c:['ngm','ned','nBb','na7'],m:12,pad:.85,br:430,bass:.45,felt:['nox2',.24],night:1},
 {f:14.25,c:['ndm9','nBb'],m:12,pad:.90,br:460,bass:.60,night:1},                                                         // the well
 {f:14.62,c:['nF','nF','nBb','nBt','nF','ngm','nC7','nFt'],m:12,pad:.42,br:620,bass:.55,strum:['waltz',.22],tune:['felt',.48,0,'waltz'],night:1},   // Vienna
 {f:15.25,c:['D','Ac','Bm','G'],pad:.55,br:950,bass:.45,pick:['roll',.32],tune:['arco',.52,-12,'ask']},                    // morning, and Scott's cello
 {f:16.6,c:['G','D','Em','A'],pad:.60,br:950,bass:.50,pick:['three',.32]},
 {f:17.4,c:['Bm','Gt','D','A'],pad:.40,br:950,bass:.55,pick:['trip',.36],tune:['arco',.34,-12,'ask']},
 {f:18.4,c:['Bm','Em','F7','Bm','G','Em','F7','Bm'],pad:.25,br:850,bass:0,pick:['milonga',.56]},                          // Cordoba
 {f:19.4,c:HOME,pad:.40,br:950,bass:.50,pick:['open',.36],tune:['pick',.72,0,'ask']},                                      // three milestones, a voice more at each
 {f:20.45,c:HOME,pad:.50,br:1050,bass:.60,pick:['open',.34],strum:['soft',.34],tune:['pick',.72,0,'ask']},
 {f:21.45,c:HOME,pad:.65,br:1200,bass:.65,pick:['roll',.34],strum:['warm',.34],tune:['arco',.50,0,'ask']},
 {f:22.3,c:BACK,pad:.90,br:1700,bass:.80,pick:['fast',.26],strum:['full',.46],tune:['arco',.62,0,'tell']},                 // it takes off
 // math and AI: a quiet machine of woodblock and muted strings. it starts here and keeps running under everything that follows, except on the hill
 {f:23.4,c:['Bm','G','Em','Fm'],pad:.35,br:700,bass:.60,pick:['fast',.26],cut:.07,wood:['motor',.34,77]},
 {f:24.4,c:['Bm','D','Em','G'],pad:.60,br:850,bass:.50,pick:['fast',.24],cut:.07,wood:['motor',.30,77],felt:['drops',.55]},   // worried, hopeful
 {f:25.2,c:['Bm','Bm','G','G'],pad:.70,br:430,bass:.80,pick:['fast',.28],cut:.07,wood:['motor',.34,74]},                   // darker
 {f:26.3,c:HOME,pad:.35,br:750,bass:.40,pick:['fast',.18],cut:.07,wood:['motor',.22,77],tune:['pick',.90,0,'ask']},        // a person plays over it
 {f:27.06,c:['ndm','ndmC','nBb','nas','ngm','ndmF','ned','na7'],pad:.62,br:400,bass:.45,tune:['arco',.62,-12,'lament'],night:1},   // the hill
 {f:27.385,c:['As','As','A','As'],pad:.95,br:900,bass:.40,pick:['drops',.40]},                                             // the chord hangs, and the light comes
 {f:27.485,c:BACK,pad:1,br:1900,bass:.75,pick:['roll',.46],tune:['arco',.74,0,'tell'],strum:['warm',.58],in:{strum:2,tune:0}},     // everything in flower
 {f:27.70,c:['G','D','Em','As'],pad:.40,br:900,bass:.45,pick:['fast',.15],cut:.07,wood:['motor',.19,77]},                   // the machine again, in a major key, under the eras
 {f:28.55,c:['Bm','Bm','Fm','Fm'],pad:.30,br:600,bass:.50,pick:['fast',.24],cut:.07,wood:['motor',.30,77]},               // one narrow way
 {f:29.15,c:['D','Ac','Bm','G'],pad:.60,br:1100,bass:.55,pick:['fast',.18],cut:.07,wood:['motor',.21,77],strum:['soft',.28]},   // the map opens
 {f:30.12,c:['G','Df','Em','A'],pad:.40,br:950,bass:.60,pick:['fast',.22],cut:.07,wood:['motor',.25,77],strum:['soft',.24]},
 {f:30.42,c:['D','G','A','Bm'],pad:.45,br:1100,bass:.65,pick:['fast',.22],cut:.07,wood:['motor',.26,77],strum:['soft',.32]},
 {f:30.74,c:['D','G','Bm','A'],pad:.40,br:950,bass:.50,wood:['motor',.21,77],relay:['pick','arco','felt','lute']},         // one figure, four instruments
 {f:31.4,c:BACK,pad:.70,br:1300,bass:.60,pick:['open',.36],strum:['soft',.36],tune:['pick',.84,0,'tell'],in:{strum:4}}];
P.walk='0...0...0...0...';
const FIG=[[0,0],[2,1],[3,2],[4,3],[6,2],[7,1]];   // the figure in the relay: [eighth, which note of the chord]

export function sound(ctx,B){
  const g=(v,to)=>{const n=ctx.createGain();n.gain.value=v;n.connect(to);return n},lim=ctx.createDynamicsCompressor();lim.threshold.value=-15;lim.knee.value=12;lim.ratio.value=4;lim.attack.value=.006;lim.release.value=.25;lim.connect(ctx.destination);
  const out=g(0,lim),room=ctx.createConvolver();room.normalize=false;room.buffer=hall(ctx.sampleRate);room.connect(g(.52,out));const music=g(.70,out),send=g(.42,room),fx=g(.70,out);music.connect(send);fx.connect(g(.24,room));
  const lp=ctx.createBiquadFilter();lp.type='lowpass';lp.frequency.value=900;lp.Q.value=.3;lp.connect(music);const far=g(.9,room);far.connect(g(.22,fx));
  // bowed strings: one wave shape, worked out once. a solo adds vibrato and the body of a cello
  const wave=soft=>{const n=18,re=new Float32Array(n+1),im=new Float32Array(n+1);for(let k=1;k<=n;k++)im[k]=k**-(soft?1.35:1.15)*(k%2?1:.8);return ctx.createPeriodicWave(re,im)},SEC=wave(1),SOLO=wave(0);
  const cello=(to)=>{let n=to;for(const[f,q,d]of[[2100,.7,-7],[620,1.2,3],[270,1.1,4]]){const e=ctx.createBiquadFilter();e.type='peaking';e.frequency.value=f;e.Q.value=q;e.gain.value=d;e.connect(n);n=e}const l=ctx.createBiquadFilter();l.type='lowpass';l.frequency.value=2300;l.Q.value=.4;l.connect(n);return l},soloM=cello(music);
  const past=[],chordAt=t=>{let c=past[0]?.[1]||C.D;for(const[a,h]of past)if(a<=t+.02)c=h;return c};
  const R=rng(11),pan=(n,p)=>{if(!ctx.createStereoPanner)return n;const s=ctx.createStereoPanner();s.pan.value=clip(p,-1,1);n.connect(s);return s};
  // one drawn note. cut: stop the string with the hand after this many seconds
  const play=(k,m,t,v,{p=0,to=music,cut=0}={})=>{const L=B[k];if(L.length>1){while(m>L[L.length-1][0]+3)m-=12;while(m<L[0][0]-3)m+=12}let q=L[0];for(const e of L)if(Math.abs(e[0]-m)<Math.abs(q[0]-m))q=e;v*=LOUD[k]*(.92+.16*R());if(v<.002)return;
    const s=ctx.createBufferSource(),e=ctx.createGain();s.buffer=q[1];s.playbackRate.value=2**((m-q[0])/12);e.gain.setValueAtTime(v,t);if(cut)e.gain.setTargetAtTime(0,t+cut,.035);s.connect(e);pan(e,p).connect(to);s.start(t);if(cut)s.stop(t+cut+.4)};
  // a strum: every string of the chord, one after another. how: D down, d softly down, U up. slow: seconds between strings
  const strum=(ch,t,v,{how='D',slow=.017,p=0,to=music,cut=0,up=0,top=0}={})=>{let s=ch[1];if(how==='U'||how==='u')s=s.slice(-3).reverse();else if(how==='d')s=s.slice(-4);if(top)s=ch[1].slice(-top);const n=s.length;s.forEach((m,i)=>play('strum',m+up,t+i*slow*(1-.35*i/n)+R()*.003,v*(how==='U'||how==='u'?.62-.08*i:.78+.22*i/n),{p:p+(i-n/2)*.03,to,cut}))};
  // a solo string note: slow to speak, with vibrato that arrives late
  const arco=(m,t,len,v,{p=.12,to=soloM,at=.14}={})=>{const e=ctx.createGain(),o=ctx.createOscillator(),o2=ctx.createOscillator(),l=ctx.createOscillator(),d=ctx.createGain(),a=Math.min(at,len*.4);v*=.115*2**((62-m)/40);e.gain.setValueAtTime(0,t);e.gain.linearRampToValueAtTime(v*.8,t+a);e.gain.linearRampToValueAtTime(v,t+a+Math.min(.5,len*.4));e.gain.setTargetAtTime(0,t+len*.96,.11);
    for(const[x,c]of[[o,-1.5],[o2,2.5]]){x.setPeriodicWave(SOLO);x.frequency.value=hz(m);x.detune.value=c;d.connect(x.detune);x.connect(e)}l.frequency.value=4.9+R()*.5;d.gain.setValueAtTime(0,t);d.gain.linearRampToValueAtTime(len>.7?9:3,t+Math.min(len,.9));l.connect(d);pan(e,p).connect(to);for(const x of[o,o2,l]){x.start(t);x.stop(t+len+.9)}};
  // the string section: a held chord, slow to arrive
  const hold=(ch,t,len,v)=>{const s=ch[1].slice(-4);s.forEach((m,i)=>[-5,4].forEach(c=>{const o=ctx.createOscillator(),e=ctx.createGain();o.setPeriodicWave(SEC);o.frequency.value=hz(m-(m>62?12:0));o.detune.value=c+(i-1.5);e.gain.setValueAtTime(0,t);e.gain.linearRampToValueAtTime(v*.020,t+len*.40);e.gain.setValueAtTime(v*.020,t+len*.85);e.gain.linearRampToValueAtTime(0,t+len*1.35);o.connect(e);e.connect(lp);o.start(t);o.stop(t+len*1.4)}))};
  const E=cues(ctx,{play:(k,m,t,v,o)=>play(k,m,t,v,{to:fx,...o}),strum:(ch,t,v,o)=>strum(ch,t,v,{to:fx,...o}),arco,cello,far,fx,chordAt});
  let k=null,off=null,sc=SCENE[0],bar0=0,beat=-1,first=true;
  function stepAt(q,t,f){                                   // one sixteenth
    if(q%4===0){let i=0;while(i<SCENE.length-1&&SCENE[i+1].f<=f)i++;if(SCENE[i]!==sc){sc=SCENE[i];bar0=q}}
    const M=sc.m||16,r=q-bar0,b=Math.floor(r/M),ch=C[sc.c[Math.max(0,b)%sc.c.length]],s=((r%M)+M)%M,LEN=M*STEP,has=x=>b>=(sc.in?.[x]||0);
    if(s===0||!past.length||past[past.length-1][1]!==ch){past.push([t,ch]);if(past.length>4)past.shift()}
    if(s===0){hold(ch,t,LEN,sc.pad);if(sc.bass)play('bass',ch[0],t,sc.bass)}else if(s===10&&M===16&&sc.bass>.5)play('bass',ch[0]+(b%2?7:0),t,sc.bass*.6);
    if(sc.pick){const p=P[sc.pick[0]],c=p[(sc.pick[0]==='five'?r:s)%p.length];if(c!=='.'){const g=ch[1],i=Math.min(+c,g.length-1);play('pick',g[i],t+R()*.008,sc.pick[1]*(s%4===0?1.08:.80)*(i?1:1.1),{p:-.26+i*.05,cut:sc.cut||0})}}
    if(sc.felt){const p=P[sc.felt[0]],c=p[s%p.length];if(c!=='.'){const g=ch[1],i=Math.min(+c,g.length-1);play('felt',g[i],t+R()*.010,sc.felt[1]*(s===0?1.1:.82),{p:-.15+i*.05})}}
    if(sc.strum&&has('strum')){const c=S[sc.strum[0]][s];if(c&&c!=='.')strum(ch,t,sc.strum[1]*(c==='D'?1:c==='d'?.75:c==='U'?.9:.62),{how:c,p:.20})}
    if(sc.wood){const c=W[sc.wood[0]][s%16];if(c!=='.')play('knock',sc.wood[2]+(c==='X'?-5:s%8===6?3:0),t,sc.wood[1]*(c==='X'?1.2:.85),{p:.34})}
    if(sc.tune&&r%2===0&&has('tune')){const[I,v,o,w]=sc.tune,T=TUNES[w],e=((r/2-(sc.in?.tune||0)*M/2)%T.len);for(const[i,m,L]of T.at)if(i===e){const c=ch[1].map(x=>x%12);let q=m;if(L>1&&sc.c!==HOME&&sc.c!==BACK&&sc.c!==NOX&&w==='ask'&&!c.includes(q%12))for(const d of[-1,1,-2,2])if(c.includes((q+d+12)%12)&&ch[2].includes((q+d+12)%12)){q+=d;break}
      if(I==='arco')arco(q+o,t,L*BEAT/2,v*(i%8===0?1.05:.95));else play(I,q+o,t+R()*.012,v*(i%8===0?1.08:.94),{p:I==='felt'?.10:.02})}}
    if(sc.relay&&r%2===0){const e=(r/2)%8,I=sc.relay[b%4];for(const[i,d]of FIG)if(i===e){const n=ch[1].slice(-4)[d]+(I==='lute'?12:0);I==='arco'?arco(n,t,BEAT*.55,.42,{at:.05}):play(I,n,t,{pick:.62,felt:.60,lute:.44}[I],{p:[-.4,.4,-.2,.3][b%4]})}if(e===0&&b%4===0&&b)strum(ch,t,.20,{how:'d',p:.1})}
    E.step(q,t,f);
  }
  return{ctx,music,fx,
    // now: seconds on the audio clock. t: film seconds. f: film position. tau(x): seconds since arriving at x. gait: where the dog is in its stride
    frame(now,t,f,tau,gait){
      const o=now-t;if(off===null||Math.abs(o-off)>.18){off=o;k=Math.ceil((t+.05)/STEP);if(first)first=false,k+=(4-k%4)%4,bar0=k;else if(bar0>k)bar0=k-k%4}else off+=(o-off)*.04;
      while(k*STEP+off<now+.16){stepAt(k,Math.max(now+.005,k*STEP+off),f);k++}
      E.frame(now,t,f,tau,gait);
      if(sc.br!==beat){beat=sc.br;lp.frequency.setTargetAtTime(sc.br,now,sc.br>1500?2.2:1.1);send.gain.setTargetAtTime(sc.night?.62:.42,now,1.2)}
    },
    level(v,now,tc=.5){out.gain.cancelScheduledValues(now);out.gain.setTargetAtTime(v,now,tc)}};
}
export{SCENE,STEP,BEAT};
