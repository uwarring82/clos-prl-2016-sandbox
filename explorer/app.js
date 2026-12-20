'use strict';
const $=id=>document.getElementById(id);
const {presets,figure,extra,highCheck}=JSON.parse($('data').textContent);
const source=$('worker').textContent;
const palette={spin:'#53dbcd',mode:'#c9acff',up:'#5ae0c0',down:'#ff9669'};
const freq=['ω₁','ω₂','ω₃'], fnum=(v,d=3)=>Number.isFinite(v)?(Math.abs(v)<.5*10**-d?0:v).toFixed(d):'—';
const signed=(v,d=3)=>Number.isFinite(v)?(Math.abs(v)<.5*10**-d?'':v>0?'+':'−')+fnum(Math.abs(v),d):'—';
const nice=x=>Number(x.toFixed(7)).toString();
const sum=a=>a.reduce((s,x)=>s+x,0);
const channel=(k,short=false)=> k ? [1,2,3].filter(j=>k&(1<<(j-1))).map(j=>short?j:'M'+j).join(short?'+':' + ') : 'Carrier';
const bitCount=k=>k.toString(2).split('1').length-1;
const clamp=(x,low,high)=>Math.max(low,Math.min(x,high));
let c,run,idx=60,pinned=null,currents=false,worker=null,awaiting=false,timer=null,ready=false;
let axis,drawn=false,complete=0,allRequested=false;
let entangled=false;
const threshold=1e-9, pairFloor=1e-10;
const limit=()=>entangled?threshold:pairFloor;
function valueText(value,d=4,cut=limit(),withSign=currents){
  if(!Number.isFinite(value))return '—';
  if(Math.abs(value)<cut)return cut===threshold?'<10⁻⁹':'<10⁻¹⁰';
  if(Math.abs(value)<.5*10**-d)return (withSign&&value>0?'+':'')+value.toExponential(1);
  return (withSign?signed:fnum)(value,d);
}
const neg=(value,d=4)=>valueText(value,d,threshold,false);
const scale=()=>currents?Math.PI*c.drive:entangled?1:2;
function stroke(value){
  if(currents)return 14*Math.sqrt(Math.abs(value)/scale());
  return (entangled?34:18)*Math.sqrt(Math.max(0,value));
}
function widthKey(){
  // Drawing and key share one SVG coordinate system at every viewport size.
  const unit=currents?'µs⁻¹':entangled?'LN':'bit';
  const ticks=currents?[scale()/16,scale()/4]:entangled?[.01,.1]:[.1,.5];
  return glyph(76,324,'Width  ∝  √'+(currents?'|J|':entangled?'LN':'I'),18)+
    ticks.map((t,i)=>{
      const x=166+204*i;
      return line([x,318],[x+49,318],'#d3e4e6',stroke(t))+
        glyph(x+122,324,(currents?t.toPrecision(3):t)+' '+unit,18);
    }).join('');
}
const pure=()=>c.nbar.every(x=>x===0);
function formation(f){
  if(!f)return '—';
  if(pure())return fnum(f.ef[1]);
  // Round the displayed interval outwards. Plots and exports use the raw bounds.
  return fnum(Math.floor(1000*f.ef[0])/1000)+'–'+fnum(Math.ceil(1000*f.ef[1])/1000);
}
const cache=new Map();
const period=i=>i*c.cycles/(c.steps-1);
const time=i=>period(i)/c.drive;
const currentFrame=()=>run.frames[idx];
function reference(x) {
  const a=figure[c.N];
  if(x>13 || x<0) return null;
  let l=0,h=a.length-1;
  while(h-l>1) {const k=(h+l)>>1; if(a[k][0]<x)l=k;else h=k;}
  return a[l][1]+(x-a[l][0])/(a[h][0]-a[l][0])*(a[h][1]-a[l][1]);
}
function error(text) {
  $('alert').hidden=!text;
  $('alert').textContent=text||'';
}
const reducedThree=()=>c.N===3 && c.nc<11;
function warning(){
  if(reducedThree())return `Qualitative · Cutoff ${c.nc} vs 11 in Table II. Weak links and currents can change. Full-trace convergence is unverified.`;
  if(c.N===3)return 'Full-trace convergence is unverified. Check weak pairs and currents at higher cutoffs.';
  if(run.retained<.999)return 'Less than 99.9% of the initial weight is retained. Check sensitivity to the cutoff.';
  return '';
}
const checks=()=>c.N===3 && run.preset?highCheck:{};
function prepared() {
  $('configText').textContent=`${run.preset?'Nominal preset':run.batch?'Batch model':'Custom model'}  ·  Ω/2π ${nice(c.drive)}\u00a0MHz  ·  ωz/2π ${nice(c.det)}\u00a0MHz`;
  $('cutoff').textContent=`${2*(c.nc+1)**c.N} states  ·  ${fnum(100*run.retained,5)}% initial weight retained`;
  $('cutoffWarning').textContent=warning();
  $('cutoffWarning').hidden=!warning();
  $('seek').max=c.steps-1;
  $('plot').setAttribute('aria-valuemax',c.cycles);
  $('instrument').classList.toggle('three',c.N===3);
  document.querySelectorAll('[data-n]').forEach(b=>b.setAttribute('aria-pressed',+b.dataset.n===c.N));
  $('reset').disabled=run.preset && idx===0 && pinned===null && $('overlay').checked;
}
function updateStatus() {
  $('status').textContent=run.failed?'Stopped · change parameters or reset':
    !ready?'Diagonalizing the Hamiltonian…':
    run.preset?`${c.steps} samples · Model ready`:
    `${complete} / ${c.steps} states cached${awaiting?' · Calculating…':complete===c.steps?' · Ready':' · On demand'}`;
}
function requestFrame() {
  if(!worker || awaiting || !ready || run.failed || complete===c.steps) return;
  let target=idx;
  if(currentFrame()) {
    if(!allRequested && 2*(c.nc+1)**c.N>300) return;
    for(let i=1;i<c.steps;i++){
      target=(idx+i)%c.steps;
      if(!run.frames[target])break;
    }
  }
  awaiting=true;
  worker.postMessage({index:target}); updateStatus();
}
function cancelWorker() {
  if(worker) worker.terminate();
  worker=null; awaiting=false;
}
function launch(config,start=0) {
  stop();cancelWorker();error('');
  c=structuredClone(config);idx=clamp(start,0,c.steps-1);pinned=null;allRequested=false;
  const digest=JSON.stringify(c);
  const preset=presets[c.N-1];
  if(extra && JSON.stringify(extra.config)===digest){
    run={...extra,batch:true,trace:extra.frames.map(f=>f.z)};
  } else if(JSON.stringify(preset.config)===digest) {
    run={...preset,preset:true,trace:preset.frames.map(f=>f.z)};
  } else {
    run=cache.get(digest)||{frames:Array(c.steps).fill(null),retained:c.nbar.reduce((v,m)=>v*(1-(m/(m+1))**(c.nc+1)),1)};
  }
  complete=run.frames.filter(Boolean).length;
  ready=!!run.trace;
  prepared();paintPlot();refresh();updateStatus();
  if(complete===c.steps)return;
  function failed(msg){
    run.failed=true;stop();cancelWorker();updateStatus();refresh();
    error(msg+' Try Quick cutoff in Parameters, or reset the preset.');
  }
  try{
    const url=URL.createObjectURL(new Blob([source],{type:'text/javascript'}));
    const w=worker=new Worker(url); URL.revokeObjectURL(url);
    w.onerror=e=>{if(w===worker)failed(e.message||'This browser blocked the local solver.');};
    w.onmessage=({data})=>{
      if(w!==worker)return;
      if(data.error){failed(data.error);return;}
      if(data.trace){
        Object.assign(run,data);ready=true;paintPlot();refresh();
      }else{
        const {index,frame}=data;
        if(!Number.isFinite(frame.z)||Math.abs(frame.z-run.trace[index])>1e-7){
          failed('The spin and density-matrix checks disagree.');return;
        }
        run.frames[index]=frame;complete++;awaiting=false;
        if(entangled){drawStrip();stripCursor();}
        if(index===idx)refresh();
        if(complete===c.steps){
          cancelWorker();cache.set(digest,run);
          if(cache.size>6)cache.delete(cache.keys().next().value);
        }
      }
      requestFrame();updateStatus();
    };
    w.postMessage({config:c});
  }catch(e){failed(e.message);}
}
function glyph(x,y,content,size=16,fill='#d3e4e6',extra=''){
  return `<text x="${x}" y="${y}" text-anchor="middle" fill="${fill}" font-size="${size}" ${extra}>${content}</text>`;
}
function dot(x,y,r,fill,stroke,width=1){
  return `<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" stroke="${stroke}" stroke-width="${width}"/>`;
}
const line=(a,b,color,width,extra='')=>`<path d="M${a.join(' ')} L${b.join(' ')}" fill="none" stroke="${color}" stroke-width="${width}" ${extra}/>`;
function currentPositions() {
  const order=c.N===1?[1,0]:c.N===2?[1,3,2,0]:[1,3,2,6,4,5,7,0];
  const positions={1:[[113,150],[487,150]],2:[[110,150],[300,39],[490,150],[300,261]],
    3:[[84,150],[145,66],[300,34],[455,66],[516,150],[455,234],[300,266],[145,234]]};
  return order.map((k,i)=>[...positions[c.N][i],k]);
}
function drawGraph(f) {
  const z=run.trace?.[idx], center=[300,150];
  // Keep the model scope attached to the network in screenshots and SVG downloads.
  const scope=`Simulation only · N = ${c.N} · cutoff ${c.nc}${reducedThree()?' · Qualitative':''}`;
  const scopeWidth=reducedThree()?480:360;
  let s=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 -42 600 382" font-family="Arial, sans-serif">
  <rect x="${300-scopeWidth/2}" y="-37" width="${scopeWidth}" height="34" rx="8" fill="#091f29"/>
  ${glyph(300,-13,scope,21,reducedThree()?'#ffd69b':'#9ae8df','id="networkScope" font-weight="600"')}
  <g fill="none" stroke="#6996a3" opacity=".21"><ellipse cx="300" cy="150" rx="211" ry="113" stroke-dasharray="3 8"/>
  <circle cx="300" cy="150" r="95" stroke-dasharray="1 7" stroke-width="2"/><circle cx="300" cy="150" r="75"/></g>`;
  let nodes='';
  if(!currents){
    const points={1:[[106,150]],2:[[104,150],[496,150]],3:[[122,86],[478,86],[300,258]]}[c.N];
    const combos=c.N===2?[[0,1,300,-60]]:[[0,1,300,-20],[0,2,90,265],[1,2,510,265]];
    const weights=entangled?f?.ln:f?.mi;
    // Unavailable frames have no edges. An unresolved pair gets a dashed guide.
    function edge(path,value,color){
      const attrs=value<limit()?'stroke="#8199a1" stroke-width="1.25" stroke-dasharray="4 6"':
        `stroke="${color}" stroke-width="${stroke(value)}"`;
      return `<path d="${path}" fill="none" ${attrs}/>`;
    }
    if(weights){
      points.forEach((v,j)=>{s+=edge(`M${center} L${v}`,weights[j],palette.spin);});
      if(c.N>1)combos.forEach(([a,b,x,y],k)=>{
        s+=edge(`M${points[a]}Q${x} ${y} ${points[b]}`,weights[c.N+k],palette.mode);
      });
    }
    points.forEach(([x,y],j)=>{
      nodes+=dot(x,y,37,'#173846','#9fc5cb',1.8)+glyph(x,y+7,freq[j],28,'white','font-family="Georgia,serif"');
      const label=`${fnum(c.omega[j])} MHz`;
      nodes+=j===2?glyph(x+113,y+29,label,17):glyph(x,y+(c.N===3?-51:62),label,17);
    });
    if(!f)nodes+=glyph(300,213,run.failed?'Calculation stopped':'Solving…',17);
    $('graphKey').innerHTML=key(palette.spin,'Spin–mode')+(c.N>1?key(palette.mode,'Mode–mode'):'')+
      '<span><i class="dashed"></i>Unresolved</span>';
    $('graphNote').textContent=entangled?
      'Positive log negativity detects entanglement. Unresolved pairs may still be entangled.':
      'Mutual information includes classical and quantum correlations. An arc alone cannot establish direct coupling.';
  }else{
    for(const [x,y,k] of currentPositions()){
      const val=f?.curr[k]||0, color=val>=0?palette.up:palette.down;
      const len=Math.hypot(x-300,y-150), ux=(x-300)/len,uy=(y-150)/len;
      const point=r=>[300+r*ux,150+r*uy];
      const width=stroke(val);
      const r1=50, r2=len-(Math.abs(ux)>.8?46:24);
      const start=val>0?r2:r1,tip=val>0?r1:r2;
      if(Math.abs(val)>=pairFloor){
        const h=Math.min(16,7+width), w=4+width*.62;
        const base=tip+(val>0?h:-h), [a,b]=point(base);
        s+=line(point(start),point(base),color,width);
        s+=`<path d="M${point(tip).join(' ')} L${a-uy*w} ${b+ux*w} L${a+uy*w} ${b-ux*w}Z" fill="${color}"/>`;
      }
      const col=Math.abs(val)>=pairFloor?color:'#76959e';
      nodes+=`<rect x="${x-43}" y="${y-21}" width="86" height="42" rx="21" fill="#163643" stroke="${col}" stroke-width="1.5"/>`;
      nodes+=glyph(x,y+6,channel(k,bitCount(k)>1),k===0?17:20,'white');
    }
    if(!f) nodes+=glyph(300,209,run.failed?'Calculation stopped':'Solving…',17);
    $('graphKey').innerHTML=key(palette.up,'Into ↑')+key(palette.down,'Out of ↑')+'<span>Joint flips counted once</span>';
    $('graphNote').textContent='Boxes group spin flips by which occupations change. Arrows track spin-up probability.';
  }
  s+=nodes+dot(300,150,46,'#102b36','#466472',5);
  if(Number.isFinite(z)) s+=`<circle cx="300" cy="150" r="46" stroke="#f1ca82" fill="none" stroke-width="5" pathLength="100" stroke-dasharray="${clamp(50*(z+1),0,100)} 100" transform="rotate(-90 300 150)"/>`;
  s+=glyph(300,143,'SPIN',14,'#bbd5dc','letter-spacing="1.6"')+glyph(300,168,signed(z,3),19,'white','font-family="monospace"')+widthKey()+'</svg>';
  $('graph').innerHTML=s;
  $('graph').setAttribute('aria-label',scope+'. '+(currents?'Signed transition currents':entangled?'Pairwise logarithmic negativity':'Pair correlations')+' at '+fnum(period(idx),3)+' periods. Central ring shows spin-up probability. Numerical values follow.');
}
function key(color,label){return `<span><i style="--key:${color}"></i>${label}</span>`;}
function statistics(f) {
  if(!f)return [null,null];
  const vals=f.mi.slice(0,c.N).map(x=>Math.max(0,x)),w=sum(vals);
  return [w>1e-9?w*w/sum(vals.map(x=>x*x)):null,w];
}
function metric(label,v,i,old){
  const color=currents?(v>=0?'#008172':'#c35a30'):(i<c.N?'#087d7c':'#8562b4');
  const percent=Number.isFinite(v)&&Math.abs(v)>=limit()?100*Math.min(1,Math.abs(v)/scale()):0;
  const width=currents?percent/2:percent, left=currents?(v<0?50-width:50):0;
  const clip=Math.abs(v)>scale()?(v<0?'clipLeft':'clipRight'):'';
  return `<div class="metric ${pinned!==null?'pinned':''}"><span>${label}</span>
    <div class="track ${currents?'signed':''} ${clip}" title="Bar scale ${currents?'±':''}${nice(scale())}${clip?' · clipped':''}"><i style="width:${width}%;left:${left}%;background:${color}"></i></div>
    <b>${valueText(v)}</b>${pinned!==null?`<em>${valueText(old)}</em>`:''}</div>`;
}
const stat=(key,value)=>`<div class="stat"><small>${key}</small><b>${value}</b></div>`;
function readings(f){
  const p=pinned===null?null:run.frames[pinned];
  const [count,w]=statistics(f);
  const unit=currents?'µs⁻¹':entangled?'base 2':'bits';
  $('deff').hidden=currents||entangled;
  $('tableTitle').innerHTML=(currents?'Transition channels':entangled?'Log negativity':'Mutual information')+`<span>${unit}${p?' · now / pin':''}</span>`;
  let rows='',info='';
  if(currents){
    const j=f?sum(f.curr):null;
    $('summary').innerHTML=stat('dP↑/dt',signed(j))+stat('d⟨σz⟩/dt',signed(f?2*j:null))+stat('P↑',fnum(f?(f.z+1)/2:null));
    const ids=Array.from({length:1<<c.N},(_,i)=>i).sort((a,b)=>bitCount(a)-bitCount(b)||a-b);
    ids.forEach(i=>{rows+=metric(channel(i),f?.curr[i],i,p?.curr[i]);});
    info='The carrier leaves all occupations unchanged. Opposing currents can cancel at a maximum.';
    if(c.N===2 && run.preset && [59,60].includes(idx))info='The model peaks near 2.977 periods. Compare the falling carrier term with the negative M2 channel.';
  }else{
    if(entangled){
      $('summary').innerHTML=stat('LN · spin vs all',neg(f?.lnAll,3))+
        stat('E<sub>F</sub> '+(pure()?'· pure state':'bounds')+' · ebits',formation(f));
      info=!f?'The joint and pairwise values require the full simulated state.':
        'This cut cannot certify genuine multipartite entanglement.'+(pure()?'':' Formation bounds can be loose.');
      const check=checks();
      for(const i of new Set([idx,pinned])){
        if(check[i])info+=` At ${fnum(period(i),2)} periods, cutoff 11 gives joint LN ${neg(check[i].joint)} and spin–ω₂ LN ${neg(check[i].mode2,5)}.`;
      }
    }else{
      $('summary').innerHTML=stat('MI spoke count',fnum(count,2))+stat('Spoke sum · bits',fnum(w))+stat('Joint MI · bits',fnum(f?.total));
      info='The count measures how evenly the spin shares MI across modes. Joint MI uses all modes together.';
      $('deff').innerHTML=`Fixed energy participation · D<sub>eff</sub> ${fnum(run.deff)} (Eq. 5).`+
        (run.degenerate?' Degenerate energies make D_eff basis dependent.':'');
    }
    const names=['Spin',...freq.slice(0,c.N)];
    const weights=entangled?'ln':'mi';
    for(let i=0,k=0;i<names.length;i++)for(let j=i+1;j<names.length;j++,k++){
      rows+=metric(names[i]+'  –  '+names[j],f?Math.max(0,f[weights][k]):null,k,p?Math.max(0,p[weights][k]):null);
    }
  }
  $('rows').innerHTML=rows;
  if(p){
    const pinInfo=currents?'dP↑/dt '+signed(sum(p.curr))+' µs⁻¹':entangled?
      'Joint LN '+neg(p.lnAll,3)+' · Formation '+formation(p)+' ebits':
      'MI spoke count '+fnum(statistics(p)[0],2)+' · I(spin : all) '+fnum(p.total)+' bits';
    info+=` Pinned at ${fnum(period(pinned),3)} τS · ⟨σz⟩ ${signed(p.z)}. ${pinInfo}.`;
  }
  $('foot').textContent=info;
}

function paintPlot(){
  const area=$('plot'), w=area.clientWidth,h=area.clientHeight;
  const l=w<560?28:40,r=w-18,top=13,low=h-36,lg=w>=560;
  const x=t=>l+(r-l)*t/c.cycles, y=z=>top+(low-top)*(1-z)/2;
  axis={l,r,x,y,top,low};
  let s=`<svg xmlns="http://www.w3.org/2000/svg" width="100%" height="100%" viewBox="0 0 ${w} ${h}">
    <defs><clipPath id="window"><rect x="${l-1}" y="0" width="${r-l+2}" height="${low+3}"/></clipPath></defs>`;
  for(const z of [-1,-.5,0,.5,1]){
    s+=line([l,y(z)],[r,y(z)],z===0?'#a7b5b6':'#e0e7e5',1);
    if(lg||Number.isInteger(z))s+=glyph(l-16,y(z)+4,z>0?'+'+z:z,12,'#586e73');
  }
  const increment=c.cycles===13?(lg?1:2):c.cycles/(lg?10:5);
  for(let i=0;i*increment<=c.cycles+1e-10;i++){
    const t=i*increment, a=x(t);
    s+=line([a,top],[a,low],'#d6e0de',.7,'stroke-dasharray="3 4"')+glyph(a,low+19,+t.toFixed(3),12,'#53686e');
  }
  s+=glyph((l+r)/2,h-2,'Time  t / τS',11,'#435f63');
  const path=(pairs,attr)=>`<path d="${pairs.map(([t,z],i)=>(i?'L':'M')+x(t).toFixed(2)+' '+y(z).toFixed(2)).join(' ')}" fill="none" stroke-linejoin="round" stroke-linecap="round" ${attr}/>`;
  s+='<g clip-path="url(#window)">';
  if($('overlay').checked)s+=path(figure[c.N],'stroke="#cf6d2d" stroke-width="1.85" stroke-dasharray="5 3"');
  if(run.trace)s+=path(Array.from(run.trace,(z,i)=>[period(i),z]),'stroke="#006e71" stroke-width="2.35"');
  s+='</g><g id="cursor"></g></svg>';
  area.innerHTML=s;drawn=true;
  drawStrip();
  cursor();
}
// Share the spin trace's horizontal coordinates. Never interpolate across
// gaps in on-demand calculations, including a solitary computed sample.
function drawStrip(){
  if(!entangled)return;
  const area=$('entPlot'), w=area.clientWidth,h=area.clientHeight;
  const {x,l,r}=axis, y=v=>h-12-v*(h-22);
  axis.ey=y;
  $('formationKey').textContent=pure()?'Formation · pure':'Formation bounds · ebits';
  let s=`<svg xmlns="http://www.w3.org/2000/svg" width="100%" height="100%" viewBox="0 0 ${w} ${h}">`;
  for(const z of [0,.5,1]){
    s+=line([l,y(z)],[r,y(z)],'#d6e0de',1)+glyph(l-16,y(z)+4,z,12,'#586e73');
  }
  const point=([a,b])=>a.toFixed(2)+' '+y(b).toFixed(2);
  const teal='#006e71', violet='#8157ad';
  for(let i=0;i<c.steps;){
    if(!run.frames[i]){i++;continue;}
    const upper=[],lower=[],ln=[];
    while(i<c.steps && run.frames[i]){
      const a=x(period(i)), f=run.frames[i++];
      upper.push([a,f.ef[1]]);lower.push([a,f.ef[0]]);ln.push([a,f.lnAll]);
    }
    if(ln.length===1){
      const a=ln[0][0];
      s+=line([a,y(upper[0][1])],[a,y(lower[0][1])],violet,3,'stroke-linecap="round"')+
        dot(a,y(ln[0][1]),2.5,teal,teal);
    }else{
      s+='<path d="M'+upper.concat(lower.reverse()).map(point).join('L')+
        'Z" fill="#e5d7fa" fill-opacity=".72" stroke="'+violet+'" stroke-width="1.25" stroke-linejoin="round"/>';
      s+='<path d="M'+ln.map(point).join('L')+'" fill="none" stroke="'+teal+'" stroke-width="2.1" stroke-linejoin="round"/>';
    }
  }
  area.innerHTML=s+'<g id="entCursor"></g></svg>';
}
function stripCursor(){
  if(!entangled)return;
  const {x,ey:y}=axis;
  const a=x(period(idx)),f=currentFrame();
  let s='';
  if(pinned!==null){
    const xp=x(period(pinned));
    s+=line([xp,y(1)],[xp,y(0)],'#965112',1.8,'stroke-dasharray="4 3"')+
      dot(xp,y(run.frames[pinned].lnAll),4,'#fff','#965112',2);
  }
  s+=line([a,y(1)-4],[a,y(0)+4],'#102f3a',1.6);
  if(f){
    for(const z of f.ef)s+=dot(a,y(z),3,'#fff','#8157ad',1.5);
    s+=dot(a,y(f.lnAll),5,'#086f70','#fff',2);
  }
  $('entCursor').innerHTML=s;
}
function cursor(){
  if(!drawn)return;
  stripCursor();
  const {x,y,top,low}=axis;
  const t=period(idx),v=x(t), z=run.trace?.[idx],ref=reference(t);
  let s='';
  if(pinned!==null) {
    const xp=x(period(pinned));
    s+=line([xp,top],[xp,low],'#965112',1.8,'stroke-dasharray="4 3"')+dot(xp,y(run.trace[pinned]),5,'#fff','#965112',2);
  }
  s+=line([v,top-5],[v,low+5],'#102f3a',1.6)+`<path d="M${v-5} 2h10l-5 7z" fill="#102f3a"/>`;
  if($('overlay').checked && ref!==null)s+=dot(v,y(ref),4,'#fff','#c96726',2);
  if(Number.isFinite(z))s+=dot(v,y(z),5.5,'#086f70','#fff',2);
  $('cursor').innerHTML=s;
  $('modelZ').textContent=signed(z);
  $('refZ').textContent=$('overlay').checked?signed(ref):'';
  $('difference').hidden=!$('overlay').checked;
  $('residual').textContent=$('overlay').checked?signed(residual(z,idx),5):'';
  $('plot').setAttribute('aria-valuenow',t);
  $('plot').setAttribute('aria-valuetext',`${fnum(t,4)} bare periods, spin ${signed(z,4)}`);
}
function refresh(){
  const f=currentFrame();
  cursor();drawGraph(f);readings(f);
  $('seek').value=idx;
  $('seek').setAttribute('aria-valuetext',fnum(period(idx),4)+' Rabi periods');
  $('tau').textContent=fnum(period(idx),3)+' τS';
  $('us').textContent=fnum(time(idx),3)+' µs';
  $('revival').hidden=pinned===null && !(c.N===2 && run.preset);
  $('revival').disabled=pinned!==null && !f;
  $('revival').textContent=pinned===null?'Compare revival':'Swap times';
  $('pin').disabled=!f&&pinned===null;
  $('pin').setAttribute('aria-pressed',pinned!==null);
  $('pin').textContent=pinned===null?'Pin time':'Unpin';
  $('prev').disabled=idx===0;$('next').disabled=idx===c.steps-1;
  $('play').disabled=!!run.failed;
  $('reset').disabled=run.preset && idx===0 && pinned===null && $('overlay').checked;
}
function move(i,auto=false){
  if(!auto)stop();
  idx=clamp(Math.round(i),0,c.steps-1);
  refresh();requestFrame();updateStatus();
}
function scrub(e){
  const pos=e.clientX-$('plot').getBoundingClientRect().left;
  move((pos-axis.l)/(axis.r-axis.l)*(c.steps-1));
}
for(const plot of [$('plot'),$('entPlot')]){
  plot.onpointerdown=e=>{
    if(e.button!==0)return;
    plot.setPointerCapture(e.pointerId);scrub(e);
  };
  plot.onpointermove=e=>{if(plot.hasPointerCapture(e.pointerId))scrub(e);};
  plot.onpointerup=e=>{if(plot.hasPointerCapture(e.pointerId))plot.releasePointerCapture(e.pointerId);};
}
$('seek').oninput=e=>move(+e.target.value);
$('prev').onclick=()=>move(idx-1);
$('next').onclick=()=>move(idx+1);
$('revival').onclick=()=>{
  stop();
  if(pinned===null){ pinned=59; idx=60; }
  else [idx,pinned]=[pinned,idx];
  refresh();
};
$('pin').onclick=()=>{stop();pinned=pinned===null?idx:null;refresh();};
$('overlay').onchange=()=>{paintPlot();refresh();};
function playIcon(playing){
  $('play').setAttribute('aria-label',playing?'Pause':'Play');
  $('play').innerHTML=`<svg viewBox="0 0 20 20" width="19" height="19" fill="white" aria-hidden="true"><path d="${playing?'M4 3H8V17H4ZM12 3H16V17H12Z':'M5 2L18 10L5 18Z'}"/></svg>`;
}
function stop(){if(timer!==null)clearTimeout(timer);timer=null;playIcon(false);}
function play(){
  if(timer!==null){stop();return;}
  if(idx===c.steps-1)move(0);
  playIcon(true);
  function step(){
    if(currentFrame()){
      if(idx===c.steps-1){stop();return;}
      move(idx+1,true);
    }
    timer=setTimeout(step,1000/+$('speed').value);
  }
  timer=setTimeout(step,1000/+$('speed').value);
}
$('play').onclick=play;
document.addEventListener('keydown',e=>{
  if(document.querySelector('dialog[open]')||e.ctrlKey||e.altKey||e.metaKey||['SELECT','INPUT'].includes(e.target.tagName))return;
  const keys={ArrowLeft:idx-1,ArrowRight:idx+1,Home:0,End:c.steps-1};
  if(e.key in keys){e.preventDefault();move(keys[e.key]);}
  if(e.code==='Space'&&e.target.tagName!=='BUTTON'&&!run.failed){e.preventDefault();play();}
});
document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();});
function view(mode){
  currents=mode==='current';
  entangled=mode==='entangle';
  $('instrument').classList.toggle('isEnt',entangled);
  $('entStrip').hidden=!entangled;
  for(const b of document.querySelectorAll('#views button'))b.setAttribute('aria-pressed',b.id===mode);
  paintPlot();refresh();
}
const hashes={correlate:'#correlations',entangle:'#entanglement',current:'#currents'};
function readHash(){
  view(Object.keys(hashes).find(k=>hashes[k]===location.hash)||'correlate');
}
for(const id of Object.keys(hashes))$(id).onclick=()=>{
  view(id);
  try{history.replaceState(null,'',hashes[id]);}catch{/* local file URL restrictions */}
};
window.addEventListener('hashchange',readHash);
document.querySelectorAll('[data-n]').forEach(b=>b.onclick=()=>{
  const n=+b.dataset.n;
  launch(presets[n-1].config,Math.round(period(idx)*20));
});
$('reset').onclick=()=>{ $('overlay').checked=true;launch(presets[c.N-1].config,0); };
$('info').onclick=()=>{stop();$('method').showModal();};
document.querySelectorAll('.close').forEach(b=>b.onclick=()=>b.closest('dialog').close());
const scalar=['drive','det','nc','cycles','steps','spin'], vectors=['omega','eta','nbar'];
function fill(config) {
  const n=config.N;
  $('nc').max=[0,50,20,6][n];
  $('presetHint').textContent=`${n} ${n===1?'ion':'ions'} · The orange Fig. 2(a) reference stays fixed. All frequencies are in MHz.`;
  for(const name of scalar)$(name).value=config[name];
  let cells='<span></span><span>ωⱼ/2π</span><span>ηⱼ</span><span>n̄ⱼ</span>';
  for(let j=0;j<n;j++){
    cells+=`<span>M${j+1}</span>`;
    for(const [k,name] of vectors.entries()){
      const label=['Frequency','Lamb–Dicke factor','Mean occupation'][k];
      const min=[.001,-2,0][k],max=[20,2,20][k];
      cells+=`<input type="number" step="any" min="${min}" max="${max}" required id="${name}${j}" aria-label="${label} of mode ${j+1}" value="${nice(config[name][j])}">`;
    }
  }
  $('modes').innerHTML='<div class="modefields">'+cells+'</div>';
  $('link').hidden=n===1;cost();
}
function settings(){
  const cfg=structuredClone(presets[c.N-1].config);
  for(const name of scalar)cfg[name]=+$(name).value;
  for(const name of vectors)cfg[name]=cfg[name].map((x,i)=>{
    const v=+$(name+i).value;
    if(v===+nice(x))return x;
    return v===+nice(c[name][i])?c[name][i]:v;
  });
  return cfg;
}
function cost(){
  const cfg=settings(),size=2*(1+cfg.nc)**cfg.N;
  const r=cfg.nbar.reduce((v,m)=>v*(1-(m/(1+m))**(cfg.nc+1)),1);
  const preset=JSON.stringify(cfg)===JSON.stringify(presets[c.N-1].config);
  $('cost').textContent=`${size} basis states · ${fnum(100*r,5)}% initial weight retained. ${preset?'Precomputed preset.':size>300?'Large basis. Custom frames can take seconds each. Use Quick cutoff for exploration.':'Runs locally in a background worker.'}${c.N===3?' Three-ion browser limit is 6. The paper lists 11.':''}${r<.95?' Significant initial population lies outside the basis.':''}${cfg.steps-1<cfg.cycles*12?' Sparse time grid. Fast motion may be missed.':''}`;
}
$('edit').onclick=()=>{stop();fill(c);$('settings').showModal();};
$('form').oninput=cost;
$('defaults').onclick=()=>fill(presets[c.N-1].config);
$('link').onclick=()=>{
  const f=+$('omega0').value,eta=+$('eta0').value, p=presets[c.N-1].config;
  for(let j=1;j<c.N;j++){
    $('omega'+j).value=nice(f*p.omega[j]/p.omega[0]);
    $('eta'+j).value=nice(eta*p.eta[j]/p.eta[0]);
  }
  cost();
};
$('fast').onclick=()=>{$('nc').value=[0,15,7,3][c.N];cost();};
$('form').onsubmit=e=>{
  e.preventDefault();const cfg=settings(),target=Math.round(period(idx)*(cfg.steps-1)/cfg.cycles);
  $('settings').close();launch(cfg,target);
};
function download(name,type,content){
  const url=URL.createObjectURL(new Blob([content],{type})),a=document.createElement('a');
  a.href=url;a.download='clos-'+c.N+'ion-'+name;document.body.appendChild(a);a.click();a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),20000);
}
$('save').onclick=()=>{
  stop();$('export').showModal();
  $('exportInfo').textContent=`${complete} of ${c.steps} snapshots are available. CSV includes both spin traces, the residual and entanglement diagnostics. Missing snapshots leave blank fields. JSON includes all diagnostics and nulls for uncached frames. Each format records conventions and cutoff context.`;
  $('csv').disabled=$('json').disabled=!ready;
  $('svg').disabled=!currentFrame();
  $('calculate').hidden=complete===c.steps || !!run.failed;
};
$('calculate').onclick=()=>{allRequested=true;requestFrame();$('export').close();};
function conventions(){
  return {
    frame:'Bare spin–Fock basis',
    spin:'Spin up = +1. Signed detuning enters the up block as +det/2 and down as −det/2.',
    geometry:run.preset?'Equal-mass end ion. Single-ion η scale 0.54.':'Explicit mode frequencies and η values.',
    thermal:'Independent geometric distributions renormalized on levels 0 through cutoff.',
    displacement:'Projected exponential with 30 extra levels',
    reference:'Digitized zero-detuning Fig. 2(a) ED from arXiv:1509.07712v2. Only the model supplies the graph.',
    residual:'Model minus digitized ED at equal normalized time. Unavailable beyond 13 periods.',
    cutoffChecks:'Preset spot checks at cutoff 11 keyed by sample. Joint and spin–mode 2 LN only.',
    thresholds:'Dashed MI below 1e-10 bit and LN below 1e-9. Arrows hidden below 1e-10 per µs.'
  };
}
function context(){
  return {config:c,selected:idx,pinned,retained:run.retained,deff:run.deff,degenerate:!!run.degenerate,
    conventions:conventions(),warning:warning(),cutoffChecks:checks()};
}
function residual(z,i){
  const ref=reference(period(i));
  return ref===null?null:z-ref;
}
$('csv').onclick=()=>{
  const pairs=[];
  for(let i=0;i<c.N;i++)for(let j=i+1;j<=c.N;j++)pairs.push('logneg_'+(i?'m'+i:'spin')+'_m'+j);
  const defs=conventions();
  const meta={frame:defs.frame,cutoff:c.nc,retained:run.retained,warning:warning(),spin:c.spin,
    detuning_MHz:c.det,drive_MHz:c.drive,eta:c.eta.join(' '),omega_MHz:c.omega.join(' '),nbar:c.nbar.join(' '),
    thermal:defs.thermal,geometry:defs.geometry,spin_convention:defs.spin,displacement:defs.displacement,
    reference:defs.reference};
  // CSV mode vectors are space-separated in frequency-index order.
  const values=Object.values(meta).map(v=>typeof v==='string'?'"'+v.replaceAll('"','""')+'"':v);
  const checksBySample=checks();
  const lines=[['sample','t_over_tau','t_us','model_sigma_z','logneg_spin_all','ef_low_ebit','ef_high_ebit',
    ...pairs,'figure2a_digitized_ed',...Object.keys(meta),'nc11_ln_spin_all','nc11_ln_spin_m2','model_minus_figure2a'].join(',')];
  run.trace.forEach((v,i)=>{
    const f=run.frames[i],check=checksBySample[i];
    lines.push([i,period(i),time(i),v,f?.lnAll,f?.ef[0],f?.ef[1],...(f?.ln||pairs.map(()=>null)),
      reference(period(i)),...values,check?.joint,check?.mode2,residual(v,i)].join(','));
  });
  download('trace.csv','text/csv',lines.join('\n')+'\n');
};
$('json').onclick=()=>download('run.json','application/json',JSON.stringify({
  model:'Clos et al. PRL 117, 170401, Eqs. 1-2, projected +30; ordinary MHz, us',
  source:'https://arxiv.org/abs/1509.07712v2',solver:(run.preset||run.batch)?'SciPy':'local JS',
  ...context(),residual:Array.from(run.trace,residual),
  mi:'bits; spin-mode spokes then unordered mode pairs in increasing index order',
  ln:'Logarithmic negativity, base 2, same pair order as mi',
  lnAll:'Logarithmic negativity, base 2, spin versus all modes',
  ef:'Lower and upper bounds on spin versus all modes entanglement of formation, ebits',
  total:'I(spin:all modes), bits',curr:'dP_up/dt per us, index = bitmask of changed modes, mode 1 is bit 0',
  z:Array.from(run.trace),frames:run.frames},null,2));
$('svg').onclick=()=>{
  const svg=$('graph').firstElementChild.cloneNode(true);
  const meta=document.createElementNS(svg.namespaceURI,'metadata');
  const label=currents?'Transition channels · µs⁻¹':entangled?'Log negativity · base 2':'Mutual information · bits';
  const diff=residual(run.trace[idx],idx), check=checks()[idx];
  meta.textContent=JSON.stringify({...context(),view:label,residual:diff});
  const details=[
    `${label}  ·  ${fnum(period(idx))} τS  ·  ${conventions().frame}`,
    `${fnum(100*run.retained,5)}% initial weight retained  ·  Model − ED ${signed(diff,5)}`,
    currents?'Each box groups flips by the occupations changed.': 'Dashed links are unresolved at the display threshold.',
    warning(),
    check?`Cutoff 11 spot check  ·  joint LN ${neg(check.joint)}  ·  spin–M2 LN ${neg(check.mode2,5)}`:''
  ].filter(Boolean);
  const top=svg.viewBox.baseVal.y, height=350+details.length*22-top;
  svg.setAttribute('viewBox',`0 ${top} 600 ${height}`);
  svg.insertAdjacentHTML('afterbegin',`<rect y="${top}" width="600" height="${height}" fill="#0e2732"/>`);
  svg.insertAdjacentHTML('beforeend',details.map((row,i)=>glyph(300,356+i*22,row.replaceAll('<','&lt;'),row===warning()?11:14,
    row===warning()?'#ffd69b':'#d3e4e6')).join(''));
  svg.prepend(meta);
  download('sample-'+idx+'.svg','image/svg+xml',new XMLSerializer().serializeToString(svg));
};
if(extra)launch(extra.config,Math.round(3*(extra.config.steps-1)/extra.config.cycles));
else launch(presets[1].config,60);
if(location.hash)readHash();
new ResizeObserver(()=>paintPlot()).observe($('plot'));
