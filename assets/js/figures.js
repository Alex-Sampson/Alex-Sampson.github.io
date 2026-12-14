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
  function bind(id,draw){
    const root=document.getElementById(id);
    if(!root)return;
    const fields=Array.from(root.querySelectorAll('input,select'));
    const render=()=>draw(root,...fields.map(f=>f.type==='checkbox'?f.checked:f.tagName==='SELECT'?f.selectedIndex:+f.value));
    root.addEventListener('input',render);
    root.querySelector('button').onclick=()=>{
      fields.forEach(f=>{
        if(f.type==='checkbox')f.checked=f.defaultChecked;
        else if(f.tagName==='SELECT')f.selectedIndex=0;
        else f.value=f.defaultValue;
      });
      render();
    };
    root.querySelector('figure').hidden=false;
    root.querySelector('.tools').classList.add('ready');
    render();
    return render;
  }
  const set=(r,...vals)=>r.querySelectorAll('output').forEach((o,i)=>o.value=vals[i]);
  const path=(p,style='')=>'<path class="'+style+'" d="M'+p.map(([x,y])=>x.toFixed(2)+','+y.toFixed(2)).join('L')+'"/>';
  const label=(x,y,s)=>'<text x="'+x+'" y="'+y+'">'+s+'</text>';
  const dot=([x,y],k=3)=>'<circle cx="'+x+'" cy="'+y+'" r="'+k+'"/>';
  const caption=(r,t)=>r.querySelector('figcaption').textContent=t;
  bind('curves',(r,a,b)=>{
    a/=100;b/=100;
    set(r,a.toFixed(2),b.toFixed(2));
    // Keep the outline sampling independent of the clock.
    function trace(x,A,B){
      const point=t=>{
        const [u,v]=outline(t,B);return [x+u,132+v];
      };
      const line=d=>path(list(361,i=>{
        const [u,v]=outline(tau*i/360,d);return [x+u,132+v];
      }),d===B?'':'ghost');
      const [u,v]=point(time(PI/2,A));
      return (B?line(0):'')+line(B)+list(20,i=>i===5?'':dot(point(time(tau*i/20,A)),4)).join('')+
        '<rect x="'+(u-6)+'" y="'+(v-6)+'" width="12" height="12" transform="rotate(45 '+u+' '+v+')"/>';
    }
    r.querySelector('svg').innerHTML=trace(143,0,0)+trace(443,a,b)+label(143,282,'Original')+label(443,282,b?'Deformed':'Second trace');
    caption(r,(b?'The outline has changed. The dashed line marks the original.':a?'Same outline, different speeds.':'Identical traces.')+' The diamonds mark the same instant.');
  });
  bind('sobolev',(r,n,b,c)=>{
    set(r,n);
    r.querySelector('svg').innerHTML=path([[20,110],[580,110]],'axis')+
      path(list(721,i=>[20+560*i/720,110-78*sin(n*tau*i/720)]))+label(22,218,'0')+label(575,218,'2π');
    caption(r,'E / π = 1 + '+(b?n*n:0)+' + '+(c?n**4:0)+' = '+cost(n,b,c));
  });
  bind('runge',(r,n,cheb,error)=>{
    set(r,n);
    const {nodes,at}=interpolator(n,cheb);
    const samples=list(2001,i=>i/1000-1);
    const ys=samples.map(at),err=samples.map((x,i)=>abs(ys[i]-runge(x)));
    const values=error?err:ys;
    const lo=min(0,...values),hi=max(error?1e-10:1,...values);
    const px=x=>344+266*x,py=y=>264-230*(y-lo)/(hi-lo);
    const tick=x=>Number(x.toPrecision(3));
    let graph=path([[78,22],[78,264],[610,264]],'axis')+path([[78,py(0)],[610,py(0)]],'axis');
    graph+=label(36,40,tick(hi))+label(36,269,tick(lo))+[-1,-.5,0,.5,1].map(x=>label(px(x),300,x)).join('');
    if(!error)graph+=path(samples.map(x=>[px(x),py(runge(x))]),'truth');
    graph+=path(samples.map((x,i)=>[px(x),py(values[i])]))+nodes.map(x=>dot([px(x),py(error?0:runge(x))],4)).join('');
    const svg=r.querySelector('svg');
    svg.innerHTML=graph;
    const key=error?'Absolute error':'Solid polynomial · dashed function';
    svg.setAttribute('aria-label',key+' on [−1, 1] with '+(n+1)+' nodes.');
    caption(r,key+' · '+(n+1)+' nodes · Max sampled error '+max(...err).toPrecision(4));
  });

  // Orthographic projection, back-to-front quadrilateral patches.
  const redraw=bind('surfaces',(r,tilt,angle,mesh,plane,heat)=>{
    set(r,tilt+'°',angle+'°');
    const ctx=r.querySelector('canvas').getContext('2d');
    const t=tilt*PI/180,v=angle*PI/180;
    const scale=min(156,347/(1.84+2*abs(sin(t))));
    const project=([x,y,z])=>[560+scale*x,385-scale*(sin(t)*y+cos(t)*z),-cos(t)*y+sin(t)*z];
    const torus=(u,w)=>[(2+.8*cos(w))*cos(u),(2+.8*cos(w))*sin(u),.8*sin(w)];
    const patches=[];
    const dark=document.documentElement.dataset.theme==='dark';
    ctx.clearRect(0,0,1120,770);
    const du=tau/96,dv=tau/48;
    for(let i=0;i<96;i++)for(let j=0;j<48;j++){
      const u=i*du,w=j*dv;
      const pts=[torus(u,w),torus(u+du,w),torus(u+du,w+dv),torus(u,w+dv)].map(project);
      const shade=.5+.5*(.77*sin(w)-.47*sin(u)*cos(w)-.4*cos(u)*cos(w));
      const color=heat?(cos(w+dv/2)>0?'164,29%':'348,48%'):'39,48%';
      patches.push({pts,depth:pts.reduce((a,p)=>a+p[2],0)/4,fill:'hsl('+color+','+(32+shade*53)+'%)',meridian:mesh&&i%3===0,parallel:mesh&&j%3===0});
    }
    patches.sort((a,b)=>a.depth-b.depth);
    function poly(pts,fill,stroke,width){
      ctx.beginPath();pts.forEach(([x,y])=>ctx.lineTo(x,y));ctx.closePath();
      ctx.fillStyle=fill;ctx.fill();ctx.strokeStyle=stroke;ctx.lineWidth=width;ctx.stroke();
    }
    for(const p of patches){
      poly(p.pts,p.fill,p.fill,1.2);
      if(!p.meridian && !p.parallel)continue;
      const [a,b,,d]=p.pts;
      ctx.beginPath();
      if(p.meridian){ctx.moveTo(a[0],a[1]);ctx.lineTo(d[0],d[1]);}
      if(p.parallel){ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);}
      ctx.strokeStyle='rgba(51,35,22,.54)';ctx.lineWidth=1.65;ctx.stroke();
    }
    const P=torus(-PI/2,v);
    const local=(x,y,z)=>project([P[0]+x,P[1]+y*sin(v)-z*cos(v),P[2]+y*cos(v)+z*sin(v)]);
    const [x,y]=project(P),[ex,ey]=local(0,0,1.04);
    const ink=dark?'#ffd7d4':'#761b39';
    if(plane){
      poly([local(-.66,-.56,0),local(.66,-.56,0),local(.66,.56,0),local(-.66,.56,0)],'rgba(125,180,164,.6)',ink,2);
      ctx.strokeStyle=ink;ctx.lineWidth=5;ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(ex,ey);ctx.stroke();
      const a=Math.atan2(ey-y,ex-x);
      if(Math.hypot(ey-y,ex-x)>15)poly([[ex,ey],...[a-.4,a+.4].map(k=>[ex-18*cos(k),ey-18*sin(k)])],ink,ink,2);
    }
    ctx.fillStyle=ink;ctx.beginPath();ctx.arc(x,y,9,0,tau);ctx.fill();
    caption(r,'Gaussian curvature K = '+Number(curvature(v).toFixed(3))+(heat?' · Green positive, garnet negative.':'.')+' Marker shown through the surface.');
  });
  if(redraw)new MutationObserver(redraw).observe(document.documentElement,{attributes:true,attributeFilter:['data-theme']});
})();
