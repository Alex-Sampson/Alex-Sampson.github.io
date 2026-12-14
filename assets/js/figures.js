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
  // A vertical sinusoidal shear of a ring torus. E G - F² = r² D².
  function gaussian(u,v,h,phase){
    const s=sin(v),rho=2+.8*cos(v),fp=3*h*cos(3*u+phase),fpp=-9*h*sin(3*u+phase);
    const D2=rho*rho+fp*fp*s*s;
    return (rho*rho*(rho*cos(v)-fpp*s)/.8-fp*fp*s**4)/(D2*D2);
  }
  // Each longitude on the trefoil winds twice about the axis. At a common
  // azimuth the centers are antipodal and always farther apart than 2r.
  function xyz(knot,u,v,h,phase){
    const a=knot?2*u:u;
    const R=knot?1.96+(.98+.36*h)*cos(3*u):2;
    const z=knot?(1.08-.42*h)*sin(3*u):h*sin(3*u+phase);
    const r=knot?.48:.8,rho=R+r*cos(v);
    return [rho*cos(a),rho*sin(a),z+r*sin(v)];
  }
  if(typeof document==='undefined'){
    module.exports={time,outline,runge,interpolator,cost,curvature,gaussian,xyz};return;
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
  // The lighting and ruled lines share the same surface coordinates. Moving
  // the grid never changes the vertices or silhouette of the knot.
  function engrave(canvas,knot){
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
    const shared=`
      uniform vec4 camera;
      uniform vec4 mode;
      uniform float dark;
      const bool knot=${knot?'true':'false'};
      const float tau=6.283185307;
    `;
    shader(gl.VERTEX_SHADER,shared+`
      layout(location=0) in vec2 uv;
      out vec3 normal;
      out vec2 coord;
      out float depth;
      vec3 point(float u,float v){
        float h=camera.z;
        float a=(knot?2.:1.)*u+camera.y;
        float R=knot?1.96+(.98+.36*h)*cos(3.*u):2.;
        float z=knot?(1.08-.42*h)*sin(3.*u):h*sin(3.*u+camera.w);
        float r=knot?.48:.8;
        vec2 p=(R+r*cos(v))*vec2(cos(a),sin(a));
        z+=r*sin(v);
        return vec3(p.x,sin(camera.x)*p.y+cos(camera.x)*z,-cos(camera.x)*p.y+sin(camera.x)*z);
      }
      void main(){
        coord=uv;
        float u=uv.x*tau,v=uv.y*tau;
        vec3 p=point(u,v);
        normal=normalize(cross(point(u+.001,v)-point(u-.001,v),point(u,v+.001)-point(u,v-.001)));
        depth=p.z;
        gl_Position=vec4(p.xy*mode.x/vec2(600.,475.),-p.z*.2,1.);
      }`);
    shader(gl.FRAGMENT_SHADER,shared+`
      in vec3 normal;
      in vec2 coord;
      in float depth;
      out vec4 pixel;
      float stroke(float s,float width){
        float d=abs(fract(s+.5)-.5);
        float f=max(.00001,fwidth(s));
        return (1.-smoothstep(width*.35,width+1.,d/f))*(1.-smoothstep(.23,.65,f));
      }
      void main(){
        vec3 n=normalize(normal);
        float u=coord.x*tau,v=coord.y*tau;
        vec3 ivory=vec3(1.,.967,.884);
        vec3 wine=vec3(.415,.085,.162);
        vec3 ink=vec3(.205,.103,.104);
        vec3 bronze=vec3(.77,.498,.168);
        vec3 paper=mix(ivory,vec3(.79,.655,.515),dark*.38);
        float key=max(0.,dot(n,normalize(vec3(-.50,.79,.53))));
        float bounce=pow(max(0.,dot(n,normalize(vec3(.88,.26,.22)))),3.);
        float shade=clamp(.18+.62*key+.19*n.z+.046*depth,0.,1.);
        vec3 tint=mix(wine,vec3(.94,.716,.538),.5+.48*sin(v+3.*u));
        vec3 base=mix(mix(ink,tint,.65),paper,shade);
        base+=bounce*vec3(.16,.092,.014);
        float grid, gold;
        if(knot){
          float s=coord.x+mode.y*sin(u-camera.w)/tau-camera.w/tau;
          float t=coord.y-3.*coord.x-.16*sin(6.*u-camera.w)+camera.w/tau;
          float band=.5+.5*cos(t*tau);
          base=mix(base,wine,band*band*.42);
          grid=max(.86*stroke(108.*s,.64),stroke(27.*t,.66));
          gold=max(stroke(3.*t,2.25),stroke(3.*s,1.72));
        }else{
          float h=camera.z,rho=2.+.8*cos(v),fp=3.*h*cos(3.*u+camera.w),fpp=-9.*h*sin(3.*u+camera.w);
          float Knum=rho*rho*(rho*cos(v)-fpp*sin(v))/.8-fp*fp*pow(abs(sin(v)),4.);
          vec3 hue=mix(wine,vec3(.89,.67,.26),smoothstep(-.045,.045,Knum));
          base=mix(base,mix(ink,hue,.42+.58*shade)+.18*key,mode.w);
          grid=max(stroke(56.*coord.x,.66),stroke(24.*coord.y,.66))*mode.z;
          gold=stroke(coord.x-.75,2.7);
        }
        float rim=1.-smoothstep(.0,.21,n.z);
        float hatch=stroke((gl_FragCoord.x+.45*gl_FragCoord.y)/6.,.46);
        base=mix(base,ink,.22*hatch*(1.-key));
        base=mix(base,ink,grid*.75);
        base=mix(base,mix(bronze,vec3(1.,.858,.49),key),gold);
        base=mix(base,ink,rim*.85);
        pixel=vec4(base,1.);
      }`);
    gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    const nu=320,nv=80,grid=[],tri=[];
    for(let i=0;i<=nu;i++)for(let j=0;j<=nv;j++){
      grid.push(i/nu,j/nv);
      if(i<nu&&j<nv){const a=i*(nv+1)+j,b=a+nv+1;tri.push(a,b,a+1,a+1,b,b+1)}
    }
    function buffer(target,arr){gl.bindBuffer(target,gl.createBuffer());gl.bufferData(target,arr,gl.STATIC_DRAW)}
    buffer(gl.ARRAY_BUFFER,new Float32Array(grid));gl.enableVertexAttribArray(0);gl.vertexAttribPointer(0,2,gl.FLOAT,false,0,0);
    buffer(gl.ELEMENT_ARRAY_BUFFER,new Uint16Array(tri));
    const uniform=s=>gl.getUniformLocation(program,s);
    const camera=uniform('camera'),mode=uniform('mode'),night=uniform('dark');
    gl.enable(gl.DEPTH_TEST);gl.viewport(0,0,canvas.width,canvas.height);
    return (p,m,dark)=>{
      gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      gl.uniform4fv(camera,p);gl.uniform4fv(mode,m);gl.uniform1f(night,+dark);
      gl.drawElements(gl.TRIANGLES,tri.length,gl.UNSIGNED_SHORT,0);
    };
  }
  function studio(id,title,setup){
    const r=document.getElementById(id);if(!r)return;
    const tools=$(r,'.tools'),fig=$(r,'figure'),reset=$(tools,'button');
    const fields=Array.from(tools.querySelectorAll('input,select'));

    function range(i,label,lo,hi,value){
      const f=fields[i];
      f.parentElement.firstChild.textContent=label+' ';
      f.min=lo;f.max=hi;f.defaultValue=value;f.value=value;
    }
    if(id==='curves'&&isHome){
      r.classList.add('knot');
      $(r,'h2').textContent='What makes a shape change?';
      $(r,'p').textContent='Follow a gold thread as it winds around this trefoil. Let the mesh flow, then bend the knot. Only one of those motions changes the surface.';
      range(0,'Mesh drift',-85,85,38);range(1,'Bend',-100,100,0);
    }else if(id==='curves'){
      $(r,'p').textContent='Each dot marks an equal step in time. Change the timing of the second trace, then bend the outline. Which change gives you a new shape?';
      range(0,'Timing',-85,85,62);
    }
    if(id==='surfaces'){
      $(r,'h2').textContent='A wave on a torus';
      $(r,'p').textContent='Lift the ring into three crests and three troughs. Follow the marked point as the wave passes. Can the Gaussian curvature change sign without moving the point to a different meridian?';
      range(0,'Wave height',0,95,62);
      range(1,'Meridian angle',0,360,66);
      fields[2].parentElement.lastChild.textContent=' Grid';
      fields[3].parentElement.lastChild.textContent=' Tangent plane';
      fields[4].parentElement.lastChild.textContent=' Curvature';
    }
    if(id==='sobolev'){
      const p=add($(r,'div'),'p','','Each line is the same wave at a different phase. Increase the frequency to see which derivative contributes most to the energy.');
      tools.before(p);
    }
    const screen=add(fig,'div','viewport');fig.prepend(screen);
    screen.append($(fig,'svg,canvas'));
    const ribbon=add(tools,'div','ribbon');
    fig.setAttribute('aria-label',title);
    reset.className='restore';reset.textContent='↺  Reset';ribbon.append(reset);
    if(id==='runge')fig.insertBefore(tools,$(fig,'figcaption'));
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
      for(const event of ['pointerdown','keydown','input'])r.addEventListener(event,cancel,{once:true,capture:true});
      reduce.addEventListener('change',cancel,{once:true});
    }
  }
  function transport(parent,label,update){
    const bar=add(parent,'div','transport'),button=add(bar,'button','play'),scrub=add(bar,'input','');
    $(parent,'.ribbon').before(bar);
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
  function surface(knot){
    return ({r,screen,fields,refresh,draw,ribbon})=>{
      if(knot)$(screen,'svg').remove();
      const canvas=$(screen,'canvas')||add(screen,'canvas','');
      canvas.width=1200;canvas.height=950;
      canvas.setAttribute('role','img');
      canvas.setAttribute('aria-label',knot?'A tube tied in a trefoil knot. Three gold strands travel through a garnet grid.':'A vertically rippled torus with a marked point, tangent plane and normal.');
      const ctx=canvas.getContext('2d'),layer=add(screen,'canvas','sculpture');
      layer.width=1200;layer.height=950;layer.setAttribute('aria-hidden','true');
      let gpu;
      const init=()=>{try{gpu=engrave(layer,knot)}catch(e){console.warn('Drawing the mesh on canvas',e);gpu=null}};
      init();
      layer.addEventListener('webglcontextlost',e=>{e.preventDefault();gpu=null;draw()});
      layer.addEventListener('webglcontextrestored',()=>{init();draw()});
      const defaults=knot?[1.42,1.18]:[.22,.88];
      let [yaw,tilt]=defaults,phase=0,press=null,frame=0,last=0;
      const name=knot?'Flow mesh':'Send wave';
      const play=add(ribbon,'button','turn',name);
      play.type='button';
      const stop=()=>{cancelAnimationFrame(frame);frame=last=0;play.textContent=name;play.setAttribute('aria-pressed','false')};
      const tick=now=>{
        if(last)phase=(phase+min(60,now-last)*(knot?.00053:.00105))%tau;
        last=now;draw();frame=requestAnimationFrame(tick);
      };
      play.onclick=()=>{
        if(frame){stop();return}
        if(!knot&&+fields[0].value===0){fields[0].value=52;refresh()}
        play.textContent='Pause';play.setAttribute('aria-pressed','true');frame=requestAnimationFrame(tick);
      };
      new IntersectionObserver(([entry])=>{if(!entry.isIntersecting)stop()}).observe(screen);
      document.addEventListener('visibilitychange',()=>{if(document.hidden)stop()});
      reduce.addEventListener('change',stop);
      new MutationObserver(draw).observe(document.documentElement,{attributes:true,attributeFilter:['data-theme']});
      screen.tabIndex=0;screen.setAttribute('role','group');screen.setAttribute('aria-label','Rotate with the arrow keys or drag');
      const limit=t=>min(1.56,max(-1.56,t));
      screen.onpointerdown=e=>{if(!e.isPrimary)return;screen.setPointerCapture(e.pointerId);press=[e.clientX,e.clientY,yaw,tilt]};
      screen.onpointermove=e=>{
        if(!press||!e.isPrimary)return;
        yaw=press[2]+(e.clientX-press[0])*5/screen.clientWidth;
        tilt=limit(press[3]-(e.clientY-press[1])*3.7/screen.clientHeight);draw();
      };
      screen.onlostpointercapture=()=>{press=null};
      screen.onkeydown=e=>{
        if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown'].includes(e.key))return;
        e.preventDefault();
        if(e.key==='ArrowLeft'||e.key==='ArrowRight')yaw+=e.key==='ArrowRight'?.1:-.1;
        else tilt=limit(tilt+(e.key==='ArrowUp'?.07:-.07));
        draw();
      };
      const live=$(r,'figcaption');
      // Continuous motion should not queue hundreds of screen-reader announcements.
      live.removeAttribute('aria-live');
      return {intro(p){phase=(p-1)*2.1;yaw=defaults[0]-.54*(1-p);tilt=defaults[1]-.43*(1-p)},
        reset(){stop();[yaw,tilt]=defaults;phase=0},
        paint(first,second,mesh=true,plane=true,heat=false){
          const h=(knot?second:first)/100,t=tilt;
          set(r,(first/100).toFixed(2),knot?h.toFixed(2):second+'°');
          const dark=document.documentElement.dataset.theme==='dark';
          const scale=knot?120:min(177,451/(.84+2*abs(sin(t))+abs(h*cos(t))));
          const project=([x,y,z])=>{
            const X=x*cos(yaw)-y*sin(yaw),Y=y*cos(yaw)+x*sin(yaw);
            return [600+scale*X,475-scale*(sin(t)*Y+cos(t)*z),-cos(t)*Y+sin(t)*z];
          };
          ctx.clearRect(0,0,1200,950);
          function poly(pts,fill,stroke,width){
            ctx.beginPath();pts.forEach(([x,y])=>ctx.lineTo(x,y));ctx.closePath();
            ctx.fillStyle=fill;ctx.fill();ctx.strokeStyle=stroke;ctx.lineWidth=width;ctx.stroke();
          }
          if(gpu)gpu([tilt,yaw,h,phase],[scale,first/100,+mesh,+heat],dark);
          else{
            const patches=[],du=tau/(knot?112:68),dv=tau/28;
            const point=(a,b)=>{
              const u=knot?a+first/100*sin(a-phase)+phase:a;
              return project(xyz(knot,u,b+(knot?3*u-phase:0),h,phase));
            };
            for(let i=0;i<(knot?112:68);i++)for(let j=0;j<28;j++){
              const a=i*du,b=j*dv;
              const pts=[point(a,b),point(a+du,b),point(a+du,b+dv),point(a,b+dv)];
              const l=.5+.5*(.77*sin(b)-.47*sin(a)*cos(b)-.4*cos(a)*cos(b));
              const fill=heat?(gaussian(a,b,h,phase)>0?'#d6aa57':'#953a4a'):'hsl('+(346+l*43)+',41%,'+(23+67*l)+'%)';
              patches.push({pts,depth:pts.reduce((s,p)=>s+p[2],0)/4,fill,highlight:knot?j%9===0:i===51});
            }
            patches.sort((a,b)=>a.depth-b.depth);
            for(const p of patches)poly(p.pts,p.fill,p.highlight?'#efbf6c':mesh?'#43172599':p.fill,p.highlight?2:1.3);
          }
          if(knot){
            caption(r,'Trefoil  ·  Drag to turn the surface.');
            return;
          }
          const v=rad(second),u=-PI/2;
          const P=xyz(false,u,v,h,phase);
          const rho=2+.8*cos(v),fp=3*h*cos(3*u+phase),D=Math.hypot(rho,fp*sin(v));
          const N=[-fp*sin(v)/D,-rho*cos(v)/D,rho*sin(v)/D];
          const B=[0,sin(v),cos(v)];
          // B × N is a unit tangent perpendicular to the meridian.
          const A=[rho/D,cos(v)*N[0],-sin(v)*N[0]];
          const local=(a,b,c)=>project(P.map((x,i)=>x+a*A[i]+b*B[i]+c*N[i]));
          const [x,y]=local(0,0,0),[ex,ey]=local(0,0,.72);
          const behind=local(0,0,1)[2]<local(0,0,0)[2];
          const ink=dark?'#ffe1a4':'#4b1522';
          ctx.save();
          if(behind)ctx.setLineDash([7,6]);
          if(plane){
            poly([local(-.57,-.48,0),local(.57,-.48,0),local(.57,.48,0),local(-.57,.48,0)],'rgba(255,218,138,.45)',ink,2.7);
            ctx.strokeStyle=ink;ctx.lineWidth=4;ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(ex,ey);ctx.stroke();
            const a=Math.atan2(ey-y,ex-x);
            if(Math.hypot(ey-y,ex-x)>15)poly([[ex,ey],...[a-.4,a+.4].map(k=>[ex-18*cos(k),ey-18*sin(k)])],ink,ink,2);
          }
          ctx.setLineDash([]);ctx.strokeStyle='#62172a';ctx.lineWidth=4;
          ctx.fillStyle='#fff5d9';ctx.beginPath();ctx.arc(x,y,11,0,tau);ctx.fill();ctx.stroke();ctx.restore();
          caption(r,'K = '+Number(gaussian(u,v,h,phase).toFixed(3))+'  ·  '+(heat?'Gold positive, garnet negative.':'Drag to rotate. The marker stays visible.'));
        }};
    };
  }
  const isHome=!!document.querySelector('main .identity');
  if(isHome)studio('curves','Trefoil',surface(true));
  else studio('curves','Two traces',({r,screen,tools,draw})=>{
    const svg=$(screen,'svg');
    svg.setAttribute('viewBox','0 0 640 340');
    svg.setAttribute('aria-label','Two outlines with markers at equal intervals of time. The dashed line shows the undeformed curve.');
    let phase=.25;
    const play=transport(tools,'curve tracing',p=>{phase=p;draw()});
    const xy=(x,t,b)=>{const [u,v]=outline(t,b);return [x+u,160+v]};
    let prev='';
    return {intro(p){phase=.25*p;play.seek(phase)},reset(){phase=.25;play.reset()},paint(a,b){
      a/=100;b/=100;set(r,a.toFixed(2),b.toFixed(2));
      const clock=tau*phase,layers=[[154,0,0],[470,a,b]];
      const key=[a,b].join();
      if(key!==prev){
        prev=key;
        svg.innerHTML=layers.map(([x,A,B],i)=>{
          const line=(d,s)=>path(list(361,k=>xy(x,tau*k/360,d)),s);
          return '<g class="tone'+i+'">'+(B?line(0,'reference'):'')+line(B,'outline')+
            list(20,k=>dot(xy(x,time(tau*k/20,A),B),3.8)).join('')+label(x,317,i?(B?'Deformed':'Reparametrized'):'Original')+'</g>';
        }).join('')+'<g class="heads"></g>';
      }
      $(svg,'.heads').innerHTML=layers.map(([x,A,B],i)=>{
        const p=xy(x,time(clock,A),B);
        return '<g class="tone'+i+'">'+path(list(26,k=>xy(x,time(clock-.55*k/25,A),B)),'trail')+
          '<g class="bead">'+dot(p,8)+'</g></g>';
      }).join('');
      caption(r,b?'The dashed outline shows the original shape.':a?'Same outline, different speeds.':'The two traces coincide.');
    }};
  });
  studio('surfaces','Rippled torus',surface(false));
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
      svg.setAttribute('viewBox','0 0 640 340');
      const waveAt=(q)=>list(721,i=>[30+478*i/720+98*q,212-115*q-74*sin(n*tau*i/720+q*PI)]);
      const wave=waveAt(0);
      const family=list(40,i=>{
        const q=(40-i)/40;
        return '<g opacity="'+(.15+.65*(1-q))+'">'+path(waveAt(q),'wave')+'</g>';
      }).join('');
      const guides=path([[30,212],[508,212],[606,97]],'axis');
      plot(svg,guides+family+path(wave,'series')+label(30,317,'0')+label(269,317,'π')+label(508,317,'2π'));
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
