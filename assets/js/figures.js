/* Shared numerical routines. The tests use the same functions as the drawings. */
(() => {
  'use strict';
  const {sin,cos,PI,abs,max,min} = Math, tau=2*PI;
  const list=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
  const time=(t,a)=>t+a*sin(t);
  function outline(t,b) {
    const r=1+.21*cos(3*t+.5)+.08*sin(2*t)+b*.21*cos(2*t-.6);
    return [100*r*cos(t),-84*r*sin(t)];
  }
  const runge=x=>1/(1+25*x*x);
  function interpolator(n,cheb) {
    const nodes=list(n+1,i=>cheb?-cos(PI*i/n):2*i/n-1);
    const w=nodes.map((x,i)=>1/nodes.reduce((p,y,j)=>i===j?p:p*(x-y),1));
    const values=nodes.map(runge);
    function at(x) {
      let a=0,b=0;
      for(let j=0;j<=n;j++){
        if(x===nodes[j])return values[j];
        const q=w[j]/(x-nodes[j]);
        a+=q*values[j]; b+=q;
      }
      return a/b;
    }
    return {nodes,at};
  }
  const cost=(n,b,c)=>1+b*n*n+c*n**4;
  const curvature=v=>cos(v)/(.8*(2+.8*cos(v)));
  if(typeof document==='undefined'){
    module.exports={time,outline,runge,interpolator,cost,curvature};return;
  }
  const $=(el,s)=>el.querySelector(s);
  const rad=d=>d*PI/180;
  const reduce=matchMedia('(prefers-reduced-motion: reduce)');
  const caption=(r,t)=>{const el=$(r,'figcaption');if(el.textContent!==t)el.textContent=t};
  const set=(r,...vals)=>r.querySelectorAll('output').forEach((o,i)=>o.value=vals[i]);
  const path=(pts,style='')=>'<path class="'+style+'" d="M'+pts.map(([x,y])=>x.toFixed(2)+','+y.toFixed(2)).join('L')+'"/>';
  const label=(x,y,s)=>'<text x="'+x+'" y="'+y+'">'+s+'</text>';
  const dot=([x,y],k=3)=>'<circle cx="'+x+'" cy="'+y+'" r="'+k+'"/>';
  function add(parent,tag,cls,txt=''){
    const el=document.createElement(tag);el.className=cls;el.textContent=txt;parent.append(el);return el;
  }
  // Parameter grids are fixed. The GPU evaluates the actual surface and normal
  // at each vertex, including the tube around the planar curve.
  function material(canvas,isRing){
    const gl=canvas.getContext('webgl2',{alpha:true,antialias:true,preserveDrawingBuffer:true});
    if(!gl)return null;
    const program=gl.createProgram();
    function shader(type,src){
      const s=gl.createShader(type);
      gl.shaderSource(s,'#version 300 es\nprecision highp float;\n'+src);
      gl.compileShader(s);
      if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));
      gl.attachShader(program,s);
    }
    shader(gl.VERTEX_SHADER,`
      layout(location=0) in vec2 uv;
      uniform vec4 params;
      uniform bool ring;
      out vec3 normal;
      out vec3 pos;
      out vec2 coord;
      vec2 curve(float t,float b){
        float r=1.+.21*cos(3.*t+.5)+.08*sin(2.*t)+b*.21*cos(2.*t-.6);
        return r*vec2(100.*cos(t),84.*sin(t));
      }
      vec3 turn(vec3 p,float a){
        return vec3(p.x, sin(a)*p.y+cos(a)*p.z, -cos(a)*p.y+sin(a)*p.z);
      }
      void main(){
        coord=uv;
        float u=uv.x*6.2831853, v=uv.y*6.2831853;
        if(ring){
          float a=u+params.y;
          vec3 e=vec3(cos(a),sin(a),0.);
          vec3 n=cos(v)*e+vec3(0.,0.,sin(v));
          normal=turn(n,params.x);
          pos=turn(2.*e+.8*n,params.x);
          gl_Position=vec4(pos.xy*params.z/vec2(560.,385.),-pos.z*.25,1.);
        }else{
          vec2 tangent=normalize(curve(u+.001,params.y)-curve(u-.001,params.y));
          normal=vec3(tangent.y,-tangent.x,0.)*cos(v)+vec3(0.,0.,sin(v));
          pos=vec3(curve(u,params.y),0.)+9.*normal;
          gl_Position=vec4((pos.xy+vec2(params.x-320.,10.))/vec2(320.,170.),-.05*pos.z,1.);
        }
      }`);
    shader(gl.FRAGMENT_SHADER,`
      in vec3 normal;
      in vec3 pos;
      in vec2 coord;
      uniform bool ring;
      uniform vec4 params;
      uniform vec3 mode;
      out vec4 pixel;
      void main(){
        vec3 n=normalize(normal);
        vec3 view=vec3(0.,0.,1.);
        vec3 key=normalize(vec3(-.55,.85,.6));
        vec3 rim=normalize(vec3(.95,.42,-.22));
        vec3 teal=vec3(.12,.67,.71), amber=vec3(1.,.51,.22);
        float x=cos(coord.y*6.2831853);
        vec3 base=mix(teal,amber,mode.x);
        if(ring){
          base=mix(vec3(.18,.58,.71),vec3(.34,.83,.72),.5+.5*normal.y);
          base=mix(base,mix(amber,teal,smoothstep(-.045,.045,x)),mode.z);
        }
        float ao=ring?(.68+.32*smoothstep(-1.,.2,x)):1.;
        float fres=pow(1.-max(0.,n.z),3.);
        float lit=max(0.,dot(key,n));
        float warm=max(0.,dot(rim,n));
        float spec=pow(max(dot(normalize(key+view),n),0.),54.);
        vec3 color=base*(.19+.82*lit+.14*n.z)*ao+vec3(.04,.04,.095);
        color+=vec3(1.,.65,.37)*pow(warm,3.)*.85;
        color+=vec3(.68,.96,1.)*(.73*spec+.13*pow(lit,5.));
        color+=fres*(.23+.45*lit)*vec3(.65,.94,1.);
        if(ring){
          vec2 grid=coord*vec2(36.,16.);
          vec2 dist=abs(fract(grid+.5)-.5)/max(fwidth(grid),vec2(.0001));
          float line=1.-smoothstep(.05,1.35,min(dist.x,dist.y));
          color=mix(color,vec3(.03,.135,.175),line*.57*mode.y*smoothstep(.02,.33,n.z));
          float mer=abs(fract(coord.x+.75)-.5)/max(fwidth(coord.x),.00001);
          color=mix(color,vec3(1.,.88,.61),.96*(1.-smoothstep(1.,3.,mer)));
        }else{
          float lag=fract(params.w-coord.x+1.);
          color+=vec3(1.,.89,.69)*exp(-lag*28.)*.8;
        }
        pixel=vec4(color,1.);
      }`);
    gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    const nu=isRing?192:256,nv=isRing?92:32,grid=[],tri=[];
    for(let i=0;i<=nu;i++)for(let j=0;j<=nv;j++){
      grid.push(i/nu,j/nv);
      if(i<nu&&j<nv){const a=i*(nv+1)+j,b=a+nv+1;tri.push(a,b,a+1,a+1,b,b+1)}
    }
    function buffer(target,arr){gl.bindBuffer(target,gl.createBuffer());gl.bufferData(target,arr,gl.STATIC_DRAW)}
    buffer(gl.ARRAY_BUFFER,new Float32Array(grid));gl.enableVertexAttribArray(0);gl.vertexAttribPointer(0,2,gl.FLOAT,false,0,0);
    buffer(gl.ELEMENT_ARRAY_BUFFER,new Uint16Array(tri));
    const uniform=s=>gl.getUniformLocation(program,s);
    const params=uniform('params'),mode=uniform('mode');
    gl.uniform1i(uniform('ring'),isRing?1:0);
    gl.enable(gl.DEPTH_TEST);gl.viewport(0,0,canvas.width,canvas.height);
    return (p,m,clear=true)=>{
      if(clear)gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      gl.uniform4fv(params,p);gl.uniform3fv(mode,m);
      gl.drawElements(gl.TRIANGLES,tri.length,gl.UNSIGNED_SHORT,0);
    };
  }
  function scene(fig,ring){
    const canvas=add(fig,'canvas','sculpture');canvas.setAttribute('aria-hidden','true');
    canvas.width=ring?1120:1280;canvas.height=ring?770:680;
    let paint;
    const init=()=>{try{paint=material(canvas,ring)}catch(e){console.warn('Using flat illustration',e.message);paint=null}};
    init();
    canvas.addEventListener('webglcontextlost',e=>{e.preventDefault();paint=null;fig.dispatchEvent(new Event('repaint'))});
    canvas.addEventListener('webglcontextrestored',()=>{init();fig.dispatchEvent(new Event('repaint'))});
    return ()=>paint;
  }
  function studio(id,title,setup){
    const r=document.getElementById(id);if(!r)return;
    const tools=$(r,'.tools'),fig=$(r,'figure'),reset=$(tools,'button');
    const fields=Array.from(tools.querySelectorAll('input,select'));
    if(id==='curves'){
      $(r,'p').textContent='Follow the two points as they travel around the curves. Change the timing of the second point, then bend its path. The small dots mark equal steps in time. Which change gives you a new shape?';
      fields[0].parentElement.firstChild.textContent='Timing  ';
    }
    if(id==='surfaces')$(r,'p').textContent='Drag to rotate the torus. Move along the gold meridian from the outer rim to the inner rim. Where does the Gaussian curvature change sign?';
    const screen=add(fig,'div','viewport');fig.prepend(screen);
    screen.append($(fig,'svg,canvas'));
    const ribbon=add(fig,'div','ribbon');fig.prepend(ribbon);
    add(ribbon,'span','scene-name',title);
    reset.className='restore';reset.textContent='↺  Reset';ribbon.append(reset);
    fig.insertBefore(tools,$(fig,'figcaption'));
    const values=()=>fields.map(f=>f.type==='checkbox'?f.checked:f.tagName==='SELECT'?f.selectedIndex:+f.value);
    const draw=()=>view.paint(...values());
    function refresh(){
      for(const f of r.querySelectorAll('input[type=range]'))f.style.setProperty('--level',100*(+f.value-f.min)/(f.max-f.min)+'%');
      draw();
    }
    for(const f of fields){
      if(f.type==='range'){f.setAttribute('aria-label',f.parentElement.textContent.trim());f.parentElement.classList.add('knob')}
      if(f.type==='checkbox')f.parentElement.classList.add('switch');
    }
    const view=setup({r,screen,tools,fields,refresh,draw,ribbon});
    tools.addEventListener('input',refresh);
    screen.addEventListener('repaint',draw);
    reset.onclick=()=>{
      fields.forEach(f=>{
        if(f.type==='checkbox')f.checked=f.defaultChecked;
        else if(f.tagName==='SELECT')f.selectedIndex=0;
        else f.value=f.defaultValue;
      });
      view.reset?.();refresh();
    };
    fig.classList.add('studio');tools.classList.add('ready');
    refresh();
    // A short entrance plays once, and yields immediately to the reader.
    if(!reduce.matches){
      let frame=0;
      const cancel=()=>{observer.disconnect();cancelAnimationFrame(frame)};
      const observer=new IntersectionObserver(([e])=>{
        if(!e.isIntersecting)return;
        observer.disconnect();
        if(reduce.matches)return;
        screen.animate([{opacity:.4},{opacity:1}],{duration:500,easing:'ease-out'});
        if(!view.intro)return;
        let start;
        const animate=now=>{
          start??=now;
          const p=min(1,(now-start)/2400);
          view.intro((1-cos(PI*p))*.5);draw();
          if(p<1)frame=requestAnimationFrame(animate);
        };
        frame=requestAnimationFrame(animate);
      },{threshold:.4});
      observer.observe(screen);
      for(const event of ['pointerdown','keydown','input'])fig.addEventListener(event,cancel,{once:true,capture:true});
      reduce.addEventListener('change',cancel,{once:true});
    }
  }
  function transport(parent,label,update){
    const bar=add(parent,'div','transport'),button=add(bar,'button','play'),scrub=add(bar,'input','');
    button.type='button';scrub.type='range';scrub.min=0;scrub.max=1000;scrub.value=250;scrub.setAttribute('aria-label',label);
    let frame=0,last=0,t=.25;
    const sync=()=>{
      button.textContent=frame?'Ⅱ':'▶';
      button.setAttribute('aria-label',(frame?'Pause ':'Play ')+label);
      scrub.value=Math.round(t*1000);scrub.style.setProperty('--level',100*t+'%');
      scrub.setAttribute('aria-valuetext',Math.round(t*100)+' percent');
    };
    const stop=()=>{cancelAnimationFrame(frame);frame=last=0;sync()};
    const tick=now=>{
      if(last)t=(t+min(60,now-last)/9000)%1;
      last=now;frame=requestAnimationFrame(tick);sync();update(t);
    };
    button.onclick=()=>{if(frame)stop();else{frame=requestAnimationFrame(tick);sync()}};
    scrub.oninput=()=>{t=scrub.value/1000;stop();update(t)};
    document.addEventListener('visibilitychange',()=>{if(document.hidden)stop()});
    new IntersectionObserver(([entry])=>{if(!entry.isIntersecting)stop()}).observe(bar);
    reduce.addEventListener('change',stop);sync();
    return {seek(p){t=p;sync()},reset(){t=.25;stop()},stop};
  }
  studio('curves','Two traces · one clock',({r,screen,tools,draw})=>{
    const svg=$(screen,'svg'),gpu=scene(screen,false);
    svg.setAttribute('viewBox','0 0 640 340');
    svg.setAttribute('aria-label','Two closed curves. Bright moving beads indicate the same time. Small points mark equal intervals.');
    let phase=.25;
    const play=transport(tools,'curve tracing',p=>{phase=p;draw()});
    const xy=(x,t,b)=>{const [u,v]=outline(t,b);return [x+u,160+v]};
    let prev='',staticInk='';
    return {intro(p){phase=.25*p;play.seek(phase)},reset(){phase=.25;play.reset()},paint(a,b){
      a/=100;b/=100;set(r,a.toFixed(2),b.toFixed(2));
      const gpuDraw=gpu(),clock=tau*phase;
      const layers=[[154,0,0],[470,a,b]];
      if(gpuDraw)layers.forEach(([x,A,B],i)=>gpuDraw([x,B,0,time(clock,A)/tau],[i,0,0],i===0));
      const key=[a,b,!!gpuDraw].join();
      if(key!==prev){
        prev=key;
        staticInk=layers.map(([x,A,B],i)=>{
          const line=(d,s)=>path(list(361,k=>xy(x,tau*k/360,d)),s);
          return '<g class="tone'+i+'">'+(B?line(0,'reference'):'')+(!gpuDraw?line(B,'fallback')+line(B,'shine'):'')+
            list(16,k=>dot(xy(x,time(tau*k/16,A),B),3.1)).join('')+label(x,317,i?(B?'Deformed':'Reparametrized'):'Original')+'</g>';
        }).join('');
        svg.innerHTML=staticInk+'<g class="heads"></g>';
      }
      $(svg,'.heads').innerHTML=layers.map(([x,A,B],i)=>{
        const p=xy(x,time(clock,A),B);
        return '<g class="tone'+i+'">'+path(list(26,k=>xy(x,time(clock-.45*k/25,A),B)),'trail')+
          '<g class="bead">'+dot(p,7.3)+'</g></g>';
      }).join('');
      caption(r,b?'Dashed outline shows the original shape.':a?'Same outline, different speeds. Play or scrub to compare.':'Same outline and speed. Both markers move together.');
    }};
  });
  studio('surfaces','Immersed surface · Drag to rotate',({r,screen,fields,refresh,draw,ribbon})=>{
    const canvas=$(screen,'canvas'),ctx=canvas.getContext('2d'),gpu=scene(screen,true);
    let yaw=.36,press=null,spin=0,last=0;
    const turn=add(ribbon,'button','turn','Orbit');turn.type='button';
    const stop=()=>{cancelAnimationFrame(spin);spin=last=0;turn.textContent='Orbit';turn.setAttribute('aria-pressed','false')};
    const tick=now=>{if(last)yaw+=min(60,now-last)*.00045;last=now;draw();spin=requestAnimationFrame(tick)};
    turn.onclick=()=>{if(spin)stop();else{turn.textContent='Pause';turn.setAttribute('aria-pressed','true');spin=requestAnimationFrame(tick)}};
    new IntersectionObserver(([entry])=>{if(!entry.isIntersecting)stop()}).observe(screen);
    reduce.addEventListener('change',stop);
    screen.tabIndex=0;screen.setAttribute('role','group');screen.setAttribute('aria-label','Rotate the surface with arrow keys or drag');
    screen.onpointerdown=e=>{if(!e.isPrimary)return;stop();screen.setPointerCapture(e.pointerId);press=[e.clientX,e.clientY,yaw,+fields[0].value]};
    screen.onpointermove=e=>{
      if(!press||!e.isPrimary)return;
      yaw=press[2]+(e.clientX-press[0])*5/screen.clientWidth;
      fields[0].value=press[3]-(e.clientY-press[1])*140/screen.clientHeight;refresh();
    };
    screen.onlostpointercapture=()=>{press=null};
    screen.onkeydown=e=>{
      if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown'].includes(e.key))return;
      e.preventDefault();stop();
      if(e.key==='ArrowLeft'||e.key==='ArrowRight')yaw+=e.key==='ArrowRight'?.1:-.1;
      else fields[0].value=+fields[0].value+(e.key==='ArrowUp'?4:-4);
      refresh();
    };
    return {intro(p){yaw=-.72+1.08*p},reset(){yaw=.36;stop()},paint(tilt,angle,mesh,plane,heat){
      set(r,tilt+'°',angle+'°');
      const t=rad(tilt),v=rad(angle),u=yaw-PI/2;
      const scale=min(149,354/(1.62+2*abs(sin(t))));
      const project=([x,y,z])=>[560+scale*x,385-scale*(sin(t)*y+cos(t)*z),-cos(t)*y+sin(t)*z];
      const torus=(a,w)=>[(2+.8*cos(w))*cos(a),(2+.8*cos(w))*sin(a),.8*sin(w)];
      const local=(a,b,c)=>{
        const radial=2+(.8+c)*cos(v)-b*sin(v);
        return project([radial*cos(u)-a*sin(u),radial*sin(u)+a*cos(u),(.8+c)*sin(v)+b*cos(v)]);
      };
      ctx.clearRect(0,0,1120,770);
      function poly(pts,fill,stroke,width){
        ctx.beginPath();pts.forEach(([x,y])=>ctx.lineTo(x,y));ctx.closePath();
        ctx.fillStyle=fill;ctx.fill();ctx.strokeStyle=stroke;ctx.lineWidth=width;ctx.stroke();
      }
      const paint=gpu();
      if(paint)paint([t,yaw,scale,0],[0,+mesh,+heat]);
      else{
        const patches=[],du=tau/80,dv=tau/40;
        for(let i=0;i<80;i++)for(let j=0;j<40;j++){
          const a=i*du+yaw,w=j*dv;
          const pts=[torus(a,w),torus(a+du,w),torus(a+du,w+dv),torus(a,w+dv)].map(project);
          const l=.5+.5*(.77*sin(w)-.47*sin(a)*cos(w)-.4*cos(a)*cos(w));
          const fill='hsl('+(heat?(cos(w+dv/2)>0?170:26):191)+',57%,'+(14+60*l)+'%)';
          patches.push({pts,depth:pts.reduce((a,p)=>a+p[2],0)/4,fill});
        }
        patches.sort((a,b)=>a.depth-b.depth);
        for(const p of patches)poly(p.pts,p.fill,mesh?'rgba(0,24,40,.5)':p.fill,1.1);
      }
      const [x,y]=local(0,0,0),[ex,ey]=local(0,0,.8);
      const behind=-cos(t)*sin(u)*cos(v)+sin(t)*sin(v)<0;
      const ink='#ffcb83';
      ctx.save();
      if(behind)ctx.setLineDash([7,6]);
      if(plane){
        poly([local(-.65,-.54,0),local(.65,-.54,0),local(.65,.54,0),local(-.65,.54,0)],'rgba(255,196,130,.24)',ink,2.4);
        ctx.strokeStyle=ink;ctx.lineWidth=5;ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(ex,ey);ctx.stroke();
        const a=Math.atan2(ey-y,ex-x);
        if(Math.hypot(ey-y,ex-x)>15)poly([[ex,ey],...[a-.4,a+.4].map(k=>[ex-18*cos(k),ey-18*sin(k)])],ink,ink,2);
      }
      ctx.setLineDash([]);ctx.shadowBlur=22;ctx.shadowColor=ink;ctx.strokeStyle='#8b431d';ctx.lineWidth=4;
      ctx.fillStyle='#fff5d9';ctx.beginPath();ctx.arc(x,y,11,0,tau);ctx.fill();ctx.stroke();ctx.restore();
      caption(r,'K = '+Number(curvature(v).toFixed(3))+'  ·  '+(heat?'Teal positive, amber negative. ':'')+'Marker visible through the surface.');
    }};
  });
  function plot(svg,html){
    svg.innerHTML=html;
    if(!reduce.matches)for(const p of svg.querySelectorAll('path.series')){
      const size=p.getTotalLength();
      p.animate([{strokeDasharray:String(size),strokeDashoffset:String(size)},{strokeDasharray:String(size),strokeDashoffset:'0'}],{duration:360,easing:'ease-out'});
    }
  }
  studio('sobolev','Velocity field · h(t)',({r,screen})=>{
    const svg=$(screen,'svg');
    return {paint(n,b,c){
      set(r,n);
      const wave=list(721,i=>[28+544*i/720,102-71*sin(n*tau*i/720)]);
      const guides=[31,102,173].map(y=>path([[28,y],[572,y]],y===102?'axis':'rule')).join('');
      plot(svg,guides+path(wave,'wash')+path(wave,'series')+label(28,211,'0')+label(300,211,'π')+label(572,211,'2π'));
      svg.setAttribute('aria-label',n+' complete cycles of a sine wave with amplitude one.');
      caption(r,'E / π  =  1 + '+(b?n*n:0)+' + '+(c?n**4:0)+'  =  '+cost(n,b,c).toLocaleString('en-US'));
    }};
  });
  studio('runge','Runge function · interpolation',({r,fields,screen,refresh})=>{
    const svg=$(screen,'svg'),select=fields[1];
    const group=add(select.parentElement,'span','segments');
    select.hidden=true;
    const options=Array.from(select.options,(o,i)=>{
      const button=add(group,'button','',o.text);button.type='button';
      button.onclick=()=>{select.selectedIndex=i;refresh()};return button;
    });
    const holder=select.parentElement;
    holder.replaceWith(group);group.setAttribute('role','group');group.setAttribute('aria-label','Interpolation nodes');
    return {paint(n,cheb,error){
      set(r,n);
      options.forEach((o,i)=>o.setAttribute('aria-pressed',String(cheb===i)));
      const {nodes,at}=interpolator(n,cheb);
      const samples=list(2001,i=>i/1000-1);
      const ys=samples.map(at),err=samples.map((x,i)=>abs(ys[i]-runge(x)));
      const values=error?err:ys;
      const lo=min(0,...values),hi=max(error?1e-10:1,...values);
      const px=x=>344+266*x,py=y=>264-230*(y-lo)/(hi-lo);
      const tick=x=>Number(x.toPrecision(3));
      let graph=[0,.25,.5,.75,1].map(k=>path([[78,34+k*230],[610,34+k*230]],'rule')).join('');
      graph+=path([[78,34],[78,264],[610,264]],'axis')+path([[78,py(0)],[610,py(0)]],'axis');
      graph+=label(37,40,tick(hi))+label(37,269,tick(lo))+[-1,-.5,0,.5,1].map(x=>label(px(x),300,x)).join('');
      if(!error)graph+=path(samples.map(x=>[px(x),py(runge(x))]),'truth');
      const points=samples.map((x,i)=>[px(x),py(values[i])]);
      if(error)graph+=path(points,'wash');
      graph+=path(points,'series')+nodes.map(x=>dot([px(x),py(error?0:runge(x))],4)).join('');
      plot(svg,graph);
      const key=error?'Absolute error':'Solid polynomial · dashed function';
      svg.setAttribute('aria-label',key+' on [−1, 1] with '+(n+1)+' nodes.');
      caption(r,key+' · '+(n+1)+' nodes · Max sampled error '+max(...err).toPrecision(4));
    }};
  });
})();
