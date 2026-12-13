/* MetaHopper V2: curation assignments always refer to one immutable catalogue. */
'use strict';
const V2 = (() => {
  function validateSelection(selection, data) {
    if (selection.schema !== 'metahopper-v2-selection-1' || selection.catalogue_sha256 !== data.catalogue_sha256 ||
        selection.candidate_signature !== data.candidate_signature) throw Error('Curation belongs to a different candidate catalogue.');
    const ids = new Set(data.points.map(p => p.id));
    const assignments = selection.assignments;
    if (!assignments || typeof assignments !== 'object' || Array.isArray(assignments)) throw Error('Missing curation assignments.');
    for (const [cid, label] of Object.entries(assignments)) {
      if (!ids.has(cid) || typeof label !== 'string' || !label.trim() || /[\t\r\n]/.test(label) || label.length > 200) throw Error('Invalid curation member or label: ' + cid);
    }
    return Object.assign(Object.create(null), assignments);
  }
  function selection(data, assignments, baseline) {
    const result = {schema:'metahopper-v2-selection-1', catalogue_sha256:data.catalogue_sha256,
      candidate_signature:data.candidate_signature, baseline, assignments:{...assignments}};
    validateSelection(result, data); return result;
  }
  function groups(assignments) {
    const result = new Map();
    for (const [cid, label] of Object.entries(assignments)) {
      if (!result.has(label)) result.set(label, []);
      result.get(label).push(cid);
    }
    return [...result].sort(([a],[b]) => a.localeCompare(b));
  }
  function inPolygon(x,y,polygon) {
    let inside = false;
    for (let i=0,j=polygon.length-1;i<polygon.length;j=i++) {
      const [xi,yi]=polygon[i], [xj,yj]=polygon[j];
      if (((yi>y)!==(yj>y)) && x<(xj-xi)*(y-yi)/(yj-yi)+xi) inside=!inside;
    }
    return inside;
  }
  function exportText(data, assignments, baseline) {
    if(!Object.keys(assignments).length)throw Error('No curated bins to export.');
    const manifest=selection(data,assignments,baseline);
    const {assignments:members,...metadata}=manifest;
    let text='# metahopper-v2-curation\t1\n# metadata\t'+JSON.stringify(metadata)+'\ncontig\tbin\n';
    for(const [label,ids] of groups(members))for(const cid of ids.sort())text+=cid+'\t'+label+'\n';
    return text;
  }
  function nameMatches(id,label,include,exclude){
    const text=(id+' '+(label||'')).toLowerCase(),terms=value=>String(value||'').toLowerCase().split(',').map(s=>s.trim()).filter(Boolean);
    const wanted=terms(include),blocked=terms(exclude);
    return (!wanted.length||wanted.some(term=>text.includes(term)))&&!blocked.some(term=>text.includes(term));
  }
  const powers={lin:1,cbrt:1/3,sqrt:.5,sq:2,cube:3};
  function scale(value,mode){
    if(!Number.isFinite(value))return NaN;
    if(mode==='log')return value>0?Math.log10(value):NaN;
    const power=powers[mode]||1;
    return Math.sign(value)*Math.pow(Math.abs(value),power);
  }
  function inverseScale(value,mode){
    if(!Number.isFinite(value))return NaN;
    if(mode==='log')return Math.pow(10,value);
    return Math.sign(value)*Math.pow(Math.abs(value),1/(powers[mode]||1));
  }
  function formatTick(value){
    if(!Number.isFinite(value))return '—';
    if(value===0)return '0';
    const absolute=Math.abs(value);
    return absolute>=10000||absolute<.001?value.toExponential(2).replace(/\.?0+e/,'e').replace('e+','e'):
      value.toLocaleString(undefined,{maximumSignificantDigits:4});
  }
  return {validateSelection,selection,groups,inPolygon,exportText,nameMatches,scale,inverseScale,formatTick};
})();
if(typeof module!=='undefined')module.exports=V2;

if(typeof document!=='undefined')(() => {
  const data=JSON.parse(document.getElementById('data').textContent),$=id=>document.getElementById(id);
  const notes=(data.backend_status||[]).map(row=>row.reason).filter(Boolean);
  $('backendStatus').textContent=notes.join('\n');$('backendStatus').hidden=!notes.length;
  let assignments=Object.create(null),baseline=null,started=false,history=[],selected=new Set(),hits=[],gesture=null,displayLabels=new Map();
  let zoomActive=false,initialized=false,detailBin=null,sortKey='length',sortDirection=-1,binFilters=new Map();
  const points=data.points,byId=new Map(points.map(p=>[p.id,p])),binsById=new Map(data.bins.map(b=>[b.id,b]));
  const sets=data.sets||[...new Set(data.bins.map(b=>b.set))],qualityFields={bin_completeness:'completeness_percent',bin_contamination:'contamination_percent',bin_N50:'N50',bin_contigs:'num_contigs'};
  const qualityBySet=new Map(),binValues=new Map();
  for(const b of data.bins){if(!qualityBySet.has(b.set))qualityBySet.set(b.set,new Map());for(const cid of b.members)qualityBySet.get(b.set).set(cid,b.quality||{});binValues.set(b.id,{...b.quality,label:b.label,contigs:b.members.length,length:b.members.reduce((n,c)=>n+byId.get(c).length,0)});}
  const friendly=s=>s.startsWith('taxonomy_')?'Taxonomy · '+s.slice(9):s.startsWith('metabat2_')?'MetaBAT2 · '+s.slice(9):({comebin:'COMEbin',taxvamb:'TaxVAMB',curated:'Curated bins'}[s]||s);
  const options=(node,items)=>node.replaceChildren(...items.map(([value,label])=>{const o=document.createElement('option');o.value=value;o.textContent=label;return o;}));
  options($('set'),sets.map(s=>[s,friendly(s)]));options($('color'),[...sets.map(s=>[s,friendly(s)]),['curated','Curated bins']]);
  if(sets.includes('taxonomy_genus')){$('set').value='taxonomy_genus';$('color').value='taxonomy_genus';}
  const numeric=[...new Set(points.flatMap(p=>Object.keys(p).filter(k=>typeof p[k]==='number'&&Number.isFinite(p[k]))))].filter(k=>!['retained','gc_outlier','coverage_outlier','joint_outlier','n_cds'].includes(k)).concat(Object.keys(qualityFields));
  const fieldLabel=k=>({length:'Length',GC:'GC %',coverage:'Coverage (×)',coding_density:'Coding density',bin_completeness:'Bin completeness %',bin_contamination:'Bin contamination %',bin_N50:'Bin N50',bin_contigs:'Bin contig count'}[k]||k);
  for(const id of ['x','y'])options($(id),numeric.map(s=>[s,fieldLabel(s)]));
  $('x').value=numeric.find(s=>/pca.*1/i.test(s))||'GC';$('y').value=numeric.find(s=>/pca.*2/i.test(s))||'coverage';
  const scaleGroups=[['Compress large values',[['log','Log10 (positive only)'],['cbrt','Cube root (∛x)'],['sqrt','Square root (√x)']]],
    ['', [['lin','Linear (x)']]],['Expand large values',[['sq','Square (x²)'],['cube','Cube (x³)']]]];
  const scaleNames={cbrt:'cube root',sqrt:'square root',sq:'square',cube:'cube',log:'log10'};
  for(const id of ['xs','ys']){$(id).replaceChildren(...scaleGroups.flatMap(([label,items])=>{const parent=document.createElement(label?'optgroup':'span');options(parent,items);if(label){parent.label=label;return[parent];}return[...parent.children];}));$(id).value='lin';}
  options($('size'),['length','coverage','GC','coding_density'].map(s=>[s,fieldLabel(s)]));
  const canvas=$('canvas'),ctx=canvas.getContext('2d'),tip=$('tooltip');let view={x0:0,x1:1,y0:0,y1:1};
  let plot={left:68,right:780,top:20,bottom:495,width:712,height:475};
  const fmt=v=>Number.isFinite(v)?v.toLocaleString(undefined,{maximumFractionDigits:2}):'—';
  function status(text){$('status').textContent=text;}
  function download(name,blob){const a=document.createElement('a'),url=URL.createObjectURL(blob);a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),5000);}
  function colorMap(){const labels=new Map();if($('color').value==='curated'){for(const[c,l]of Object.entries(assignments))labels.set(c,l);}else for(const b of data.bins)if(b.set===$('color').value)for(const cid of b.members)labels.set(cid,b.label);return labels;}
  function updateBinFilters(){const old=$('binFilter').value;binFilters=new Map();if($('color').value==='curated'){for(const[label,ids]of V2.groups(assignments))binFilters.set('curated:'+label,{label,members:ids});}else for(const b of data.bins)if(b.set===$('color').value)binFilters.set(b.id,b);options($('binFilter'),[['','All contigs'],...[...binFilters].map(([key,b])=>[key,b.label])]);if(binFilters.has(old))$('binFilter').value=old;}
  function visiblePoints(labels=colorMap()){const bin=binFilters.get($('binFilter').value),members=bin?new Set(bin.members):null,min=Number($('minLength').value)||0;return points.filter(p=>(!members||members.has(p.id))&&p.length>=min&&V2.nameMatches(p.id,labels.get(p.id),$('q').value,$('exclude').value));}
  function metric(p,key){return key in qualityFields?qualityBySet.get($('color').value)?.get(p.id)?.[qualityFields[key]]:p[key];}
  const val=(p,axis)=>V2.scale(metric(p,$(axis).value),$(axis+'s').value);
  const nonnegative=new Set(['length','GC','coverage','covered_fraction','coding_density',...Object.keys(qualityFields)]);
  const axisFloor=axis=>nonnegative.has($(axis).value)&&$(axis+'s').value!=='log'?0:-Infinity;
  const axisLabel=axis=>fieldLabel($(axis).value)+($(axis+'s').value==='lin'?'':' · '+scaleNames[$(axis+'s').value]+' scale');
  function constrainView(){for(const axis of ['x','y']){const minimum=axisFloor(axis),low=axis+'0',high=axis+'1';if(view[low]<minimum){view[high]+=minimum-view[low];view[low]=minimum;}}}
  function current(){return data.bins.filter(b=>b.set===$('set').value&&b.label.toLowerCase().includes($('search').value.toLowerCase())).sort((a,b)=>{let x=binValues.get(a.id)[sortKey],y=binValues.get(b.id)[sortKey];if(x==null)return y==null?0:1;if(y==null)return-1;return sortDirection*(typeof x==='string'?x.localeCompare(y):x-y);});}
  function cell(tr,value){const td=document.createElement('td');td.textContent=value;tr.append(td);return td;}
  function table(){
    const bins=current(),values=bins.map(b=>binValues.get(b.id));$('summary').textContent=bins.length+' bins · Click a bin name to select its contigs in BinaRena.';
    $('binStats').replaceChildren(...[['Bins',bins.length],['Contigs',values.reduce((n,b)=>n+b.contigs,0)],['Total length (Mbp)',values.reduce((n,b)=>n+b.length,0)/1e6],['Assessed bins',bins.filter(b=>b.quality?.status==='completed').length]].map(([label,value])=>{const node=document.createElement('div');node.className='stat';const key=document.createElement('span'),number=document.createElement('strong');key.textContent=label;number.textContent=fmt(value);node.append(key,number);return node;}));
    $('rows').replaceChildren(...bins.map(b=>{const tr=document.createElement('tr'),q=b.quality||{},v=binValues.get(b.id),name=cell(tr,'');const button=document.createElement('button');button.className='bin-link';button.textContent=b.label;button.onclick=()=>focusBin(b);name.append(button);
      for(const value of [b.members.length,fmt(v.length),fmt(q.N50),fmt(q.GC_percent),fmt(q.completeness_percent),fmt(q.contamination_percent)])cell(tr,value);
      const scope=cell(tr,q.status==='completed'?'Assessed':'—');scope.title=b.quality_note||'QUAST and CheckM';
      const action=cell(tr,''),details=document.createElement('button');details.className='details-button';details.textContent='Details';details.onclick=()=>openDetails(b);action.append(details);return tr;}));
  }
  function showContigs(){if(!detailBin)return;const query=$('binContigSearch').value.toLowerCase(),members=detailBin.members.filter(c=>c.toLowerCase().includes(query));$('binContigCount').textContent='Showing '+Math.min(members.length,500)+' of '+members.length+' matching contigs.';$('binContigs').replaceChildren(...members.slice(0,500).map(cid=>{const p=byId.get(cid),tr=document.createElement('tr');for(const v of [cid,fmt(p.length),fmt(p.GC),fmt(p.coverage),fmt(p.coding_density)])cell(tr,v);return tr;}));}
  function openDetails(b){detailBin=b;$('binDetails').hidden=false;$('binDetailTitle').textContent=b.label;$('binContigSearch').value='';const q=b.quality||{};$('binDetailSummary').textContent=friendly(b.set)+' · '+b.members.length+' contigs · '+fmt(binValues.get(b.id).length)+' bp · '+(q.status==='completed'?'Completeness '+fmt(q.completeness_percent)+'%; contamination '+fmt(q.contamination_percent)+'%.':b.quality_note||'Quality assessment unavailable.');showContigs();$('binDetails').scrollIntoView?.({block:'nearest'});}
  function showPlot(){const wasHidden=$('plotPanel').hidden;$('binsPanel').hidden=true;$('plotPanel').hidden=false;$('binsTab').classList.remove('active');$('plotTab').classList.add('active');if(!initialized){initialized=true;fit();}else if(wasHidden)draw();}
  function focusBin(b){selected=new Set(b.members);$('label').value=b.label;$('color').value=b.set;$('q').value='';$('exclude').value='';$('minLength').value='0';updateBinFilters();$('binFilter').value='';$('plotTitle').textContent=b.label+' · '+b.members.length+' selected contigs';showPlot();fit(true);status('Selected '+b.members.length+' contigs from '+b.label+'. Other visible dots provide context; use Restrict to bin to hide them.');}
  const displayedSet=()=>$('color').value==='curated'?$('set').value:$('color').value;
  function copySet(set){assignments=Object.create(null);for(const b of data.bins)if(b.set===set)for(const cid of b.members)assignments[cid]=b.label;baseline=set;started=true;history=[];}
  function ensureCuration(){if(!started)copySet(displayedSet());}
  function summary(){const groups=V2.groups(assignments);$('curatedSummary').textContent=started?groups.length+' bins · '+Object.keys(assignments).length+' assigned contigs. Baseline: '+friendly(baseline):'Your first edit or export starts from '+friendly(displayedSet())+' and keeps all its other bin assignments.';$('selected').textContent=selected.size+' selected';$('undo').disabled=!history.length;$('assign').disabled=!selected.size;$('unassign').disabled=!selected.size;}
  function remember(){history.push({...assignments});if(history.length>30)history.shift();}
  function fit(selectionOnly=false){let xs=[],ys=[];for(const p of visiblePoints()){if(selectionOnly&&!selected.has(p.id))continue;const x=val(p,'x'),y=val(p,'y');if(Number.isFinite(x)&&Number.isFinite(y)){xs.push(x);ys.push(y);}}
    if(selectionOnly&&!xs.length){status('No selected contigs have values on these axes.');return;}
    const bounds=(values,axis)=>{let lo=Infinity,hi=-Infinity;for(const v of values){lo=Math.min(lo,v);hi=Math.max(hi,v);}if(!values.length)return[0,1];const pad=(hi-lo||Math.abs(lo)||1)*.1;return[Math.max(axisFloor(axis),lo-pad),hi+pad];};[view.x0,view.x1]=bounds(xs,'x');[view.y0,view.y1]=bounds(ys,'y');draw();}
  function colour(label){if(!label||label.toLowerCase()==='unclassified')return '#94a3b8';let hash=2166136261;for(const c of label.toLowerCase().replace(/_/g,' ')){hash^=c.charCodeAt(0);hash=Math.imul(hash,16777619);}return 'hsl('+((hash>>>0)%360)+' 55% 52%)';}
  function draw(){if($('plotPanel').hidden)return;constrainView();const w=Math.max(300,canvas.clientWidth),h=540,dpr=devicePixelRatio||1;canvas.width=w*dpr;canvas.height=h*dpr;ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);hits=[];
    const style=typeof getComputedStyle==='function'?getComputedStyle(document.documentElement):null;ctx.strokeStyle=style?.getPropertyValue('--line')||'#435965';ctx.fillStyle=style?.getPropertyValue('--mut')||'#63757f';ctx.font='12px system-ui';
    const ticks=axis=>Array.from({length:5},(_,i)=>V2.formatTick(V2.inverseScale(view[axis+'0']+(view[axis+'1']-view[axis+'0'])*i/4,$(axis+'s').value))),xticks=ticks('x'),yticks=ticks('y');
    const left=Math.max(68,Math.ceil(Math.max(...yticks.map(text=>ctx.measureText(text).width)))+36);plot={left,right:w-20,top:20,bottom:h-45,width:w-left-20,height:h-65};
    ctx.beginPath();ctx.moveTo(plot.left,plot.top);ctx.lineTo(plot.left,plot.bottom);ctx.lineTo(plot.right,plot.bottom);ctx.stroke();ctx.textAlign='center';ctx.fillText(axisLabel('x'),plot.left+plot.width/2,h-8);ctx.save();ctx.translate(15,h/2);ctx.rotate(-Math.PI/2);ctx.fillText(axisLabel('y'),0,0);ctx.restore();ctx.textBaseline='middle';for(let i=0;i<=4;i++){const x=plot.left+plot.width*i/4,y=plot.bottom-plot.height*i/4;ctx.textAlign='center';ctx.fillText(xticks[i],x,h-26);ctx.textAlign='right';ctx.fillText(yticks[i],plot.left-9,y);}ctx.textAlign='start';ctx.textBaseline='alphabetic';
    const labels=colorMap();displayLabels=labels;const visible=visiblePoints(labels);let maxSize=1;for(const p of visible)maxSize=Math.max(maxSize,p[$('size').value]||0);
    for(const p of visible){const x=plot.left+(val(p,'x')-view.x0)/(view.x1-view.x0)*plot.width,y=plot.bottom-(val(p,'y')-view.y0)/(view.y1-view.y0)*plot.height;if(!Number.isFinite(x)||!Number.isFinite(y)||x<plot.left||x>plot.right||y<plot.top||y>plot.bottom)continue;const power=Number($('power').value),radius=power===0?3:2+9*Math.pow(Math.max(0,p[$('size').value]||0)/maxSize,power);ctx.beginPath();ctx.arc(x,y,radius,0,Math.PI*2);ctx.fillStyle=colour(labels.get(p.id));ctx.globalAlpha=selected.size&&!selected.has(p.id)?.35:.9;ctx.fill();ctx.globalAlpha=1;if(selected.has(p.id)){ctx.strokeStyle=style?.getPropertyValue('--ink')||'#16222b';ctx.lineWidth=2;ctx.stroke();}hits.push({p,x,y,radius});}
    if(gesture?.path?.length>1&&!zoomActive){ctx.beginPath();ctx.moveTo(...gesture.path[0]);for(const pt of gesture.path.slice(1))ctx.lineTo(...pt);ctx.closePath();ctx.strokeStyle=style?.getPropertyValue('--acc')||'#136b78';ctx.lineWidth=1;ctx.stroke();}
    const categories=[...new Set(visible.map(p=>labels.get(p.id)||'Unassigned'))].sort();$('legend').replaceChildren(...categories.map(label=>{const item=document.createElement('span'),swatch=document.createElement('i');swatch.className='swatch';swatch.style.background=colour(label==='Unassigned'?null:label);item.append(swatch,document.createTextNode(label));return item;}));$('shown').textContent=visible.length.toLocaleString()+' of '+points.length.toLocaleString()+' contigs pass the filters · '+hits.length.toLocaleString()+' on screen';summary();}
  function filterChanged(){const visible=new Set(visiblePoints().map(p=>p.id));selected=new Set([...selected].filter(cid=>visible.has(cid)));fit();}
  function zoom(factor,cx=.5,cy=.5){const dx=view.x1-view.x0,dy=view.y1-view.y0,x=view.x0+dx*cx,y=view.y0+dy*cy;view={x0:x-dx*factor*cx,x1:x+dx*factor*(1-cx),y0:y-dy*factor*cy,y1:y+dy*factor*(1-cy)};draw();}
  function nearest(x,y){let best=null,distance=Infinity;for(const hit of hits){const d=Math.hypot(hit.x-x,hit.y-y);if(d<=Math.max(7,hit.radius)&&d<distance){best=hit;distance=d;}}return best;}
  const position=e=>{const r=canvas.getBoundingClientRect();return[e.clientX-r.left,e.clientY-r.top];};
  canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);gesture={path:[position(e)],view:{...view},plot:{...plot},shift:e.shiftKey};tip.hidden=true;};
  canvas.onpointermove=e=>{const[x,y]=position(e);if(gesture){gesture.path.push([x,y]);if(zoomActive){const[sx,sy]=gesture.path[0],dx=(x-sx)/gesture.plot.width*(gesture.view.x1-gesture.view.x0),dy=(y-sy)/gesture.plot.height*(gesture.view.y1-gesture.view.y0);view={x0:gesture.view.x0-dx,x1:gesture.view.x1-dx,y0:gesture.view.y0+dy,y1:gesture.view.y1+dy};}draw();return;}const hit=nearest(x,y);tip.hidden=!hit;if(hit){tip.textContent=[hit.p.id,...['length','GC','coverage','coding_density'].map(k=>fieldLabel(k)+': '+fmt(hit.p[k])),...Object.entries(hit.p).filter(([k])=>k.startsWith('taxon_')).map(([k,v])=>k+': '+v),'Bin: '+(displayLabels.get(hit.p.id)||'Unassigned'),...Object.keys(qualityFields).map(k=>fieldLabel(k)+': '+fmt(metric(hit.p,k))),'Curated bin: '+(assignments[hit.p.id]||'Unassigned')].join('\n');tip.style.left=Math.max(0,Math.min(e.clientX+15,innerWidth-470))+'px';tip.style.top=Math.max(0,Math.min(e.clientY+10,innerHeight-250))+'px';}};
  canvas.onpointerup=e=>{if(!gesture)return;const g=gesture;gesture=null;const[x,y]=position(e),[sx,sy]=g.path[0];g.path.push([x,y]);if(!zoomActive&&Math.hypot(x-sx,y-sy)<4){const hit=nearest(x,y);if(hit){if(selected.has(hit.p.id))selected.delete(hit.p.id);else selected.add(hit.p.id);}}else if(!zoomActive){if(!g.shift)selected.clear();for(const hit of hits)if(V2.inPolygon(hit.x,hit.y,g.path))selected.add(hit.p.id);}draw();};canvas.onpointercancel=()=>{gesture=null;draw();};canvas.onpointerleave=()=>{tip.hidden=true;};
  canvas.addEventListener('wheel',e=>{if(!zoomActive)return;e.preventDefault();const[x,y]=position(e);zoom(Math.exp(Math.max(-300,Math.min(300,e.deltaY))*.002),Math.max(0,Math.min(1,(x-plot.left)/plot.width)),Math.max(0,Math.min(1,(plot.bottom-y)/plot.height)));},{passive:false});
  $('zoomMode').onclick=()=>{zoomActive=!zoomActive;gesture=null;$('zoomMode').setAttribute('aria-pressed',String(zoomActive));canvas.style.cursor=zoomActive?'grab':'crosshair';$('modeHint').textContent=zoomActive?'Zoom mode: scroll to zoom at the cursor; drag to pan.':'Selection mode: drag to lasso; Shift adds to the selection.';};
  $('binsTab').onclick=()=>{$('binsPanel').hidden=false;$('plotPanel').hidden=true;$('binsTab').classList.add('active');$('plotTab').classList.remove('active');};$('plotTab').onclick=showPlot;$('backToBins').onclick=$('binsTab').onclick;
  $('start').onclick=()=>{if(started&&!confirm('Replace the current curated assignments? Export first if you want to keep a copy.'))return;copySet($('set').value);$('color').value='curated';updateBinFilters();showPlot();draw();status('Copied '+friendly(baseline)+'. Select contigs to assign them to a new or existing bin.');};
  $('assign').onclick=()=>{const label=$('label').value.trim();if(!selected.size)return status('Select contigs first.');if(!label||label.length>200||/[\t\r\n]/.test(label))return status('Enter a bin label without tabs or newlines.');ensureCuration();remember();for(const cid of selected)assignments[cid]=label;$('color').value='curated';updateBinFilters();draw();status('Assigned '+selected.size+' contigs to '+label+'.');};
  $('unassign').onclick=()=>{if(!selected.size)return;ensureCuration();remember();for(const cid of selected)delete assignments[cid];$('color').value='curated';updateBinFilters();draw();status('Removed '+selected.size+' contigs from the curated assignments.');};$('undo').onclick=()=>{if(history.length){assignments=Object.assign(Object.create(null),history.pop());updateBinFilters();draw();summary();status('Undid the last assignment change.');}};
  $('clear').onclick=()=>{selected.clear();draw();};$('zoomIn').onclick=()=>zoom(.7);$('zoomOut').onclick=()=>zoom(1/.7);$('fit').onclick=()=>fit();$('fitSelected').onclick=()=>fit(true);
  $('set').onchange=()=>{$('binDetails').hidden=true;table();summary();};$('search').oninput=table;for(const id of ['x','y','xs','ys'])$(id).onchange=()=>fit();for(const id of ['size','power'])$(id).onchange=draw;
  $('color').onchange=()=>{updateBinFilters();filterChanged();};$('binFilter').onchange=filterChanged;$('minLength').oninput=filterChanged;for(const id of ['q','exclude'])$(id).oninput=filterChanged;
  $('resetFilters').onclick=()=>{$('q').value='';$('exclude').value='';$('minLength').value='0';$('binFilter').value='';$('search').value='';$('plotTitle').textContent='Contig explorer';table();fit();};
  for(const key of ['label','contigs','length','N50','GC_percent','completeness_percent','contamination_percent'])$('sort_'+key).onclick=()=>{sortDirection=sortKey===key?-sortDirection:key==='label'?1:-1;sortKey=key;table();};
  $('binContigSearch').oninput=showContigs;$('closeBinDetails').onclick=()=>{$('binDetails').hidden=true;};$('showBinPlot').onclick=()=>{if(detailBin)focusBin(detailBin);};
  $('export').onclick=()=>{try{ensureCuration();summary();download('metahopper_curated_bins.tsv',new Blob([V2.exportText(data,assignments,baseline)],{type:'text/tab-separated-values;charset=utf-8'}));status(data.phase==='expanded'?'Exported assignments for this expanded catalogue. Final FASTAs are in the backend ZIP.':'Exported the complete curated bin assignments for backend expansion.');}catch(e){status(e.message);}};
  window.addEventListener('resize',draw);if(typeof document.addEventListener==='function')document.addEventListener('metahopper:theme',draw);updateBinFilters();table();summary();
})();
