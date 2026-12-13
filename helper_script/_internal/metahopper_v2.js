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
  function parseText(text) {
    text=text.replace(/^\uFEFF/,'');
    if(text.trimStart().startsWith('{'))return JSON.parse(text);
    const lines=text.replace(/\r\n/g,'\n').split('\n');
    if(lines[0]!=='# metahopper-v2-curation\t1'||!lines[1]?.startsWith('# metadata\t')||lines[2]!=='contig\tbin')throw Error('Unrecognized curation file. Export bin assignments from the V2 report.');
    const manifest=JSON.parse(lines[1].slice('# metadata\t'.length)),assignments=Object.create(null);
    for(const line of lines.slice(3)){
      if(!line)continue;
      const fields=line.split('\t');
      if(fields.length!==2||!fields[0]||!fields[1]||Object.hasOwn(assignments,fields[0]))throw Error('Invalid or duplicate curation row.');
      assignments[fields[0]]=fields[1];
    }
    return {...manifest,assignments};
  }
  return {validateSelection,selection,groups,inPolygon,exportText,parseText};
})();
if(typeof module!=='undefined')module.exports=V2;
if(typeof document!=='undefined')(() => {
  const data=JSON.parse(document.getElementById('data').textContent), $=id=>document.getElementById(id);
  const backendNotes=(data.backend_status||[]).map(row=>row.reason).filter(Boolean);
  $('backendStatus').textContent=backendNotes.join('\n');$('backendStatus').hidden=!backendNotes.length;
  let assignments=Object.create(null),baseline=null,started=false,history=[],selected=new Set(),hits=[],gesture=null,displayLabels=new Map();
  const points=data.points, byId=new Map(points.map(p=>[p.id,p])), sets=data.sets||[...new Set(data.bins.map(b=>b.set))], palette=['#76c7c5','#cd8f55','#7fa7d5','#c8bd70','#bc8fbf','#8cbe8a','#dc9393','#8db7c4'];
  const options=(node,items)=>{node.replaceChildren(...items.map(([value,label])=>{const o=document.createElement('option');o.value=value;o.textContent=label;return o;}));};
  options($('set'),sets.map(s=>[s,s])); options($('color'),[...sets.map(s=>[s,s]),['curated','Curated bins']]);
  if(sets.includes('taxonomy_genus')){$('set').value='taxonomy_genus';$('color').value='taxonomy_genus';}
  const qualityFields={bin_completeness:'completeness_percent',bin_contamination:'contamination_percent',bin_N50:'N50',bin_contigs:'num_contigs'},qualityBySet=new Map();
  for(const b of data.bins){if(!qualityBySet.has(b.set))qualityBySet.set(b.set,new Map());for(const cid of b.members)qualityBySet.get(b.set).set(cid,b.quality);}
  function metric(p,key){return key in qualityFields?qualityBySet.get($('color').value)?.get(p.id)?.[qualityFields[key]]:p[key];}
  const numeric=[...new Set(points.flatMap(p=>Object.keys(p).filter(k=>typeof p[k]==='number'&&Number.isFinite(p[k]))))].filter(k=>!['retained','gc_outlier','coverage_outlier','joint_outlier','n_cds'].includes(k)).concat(Object.keys(qualityFields));
  for(const id of ['x','y'])options($(id),numeric.map(s=>[s,s]));
  $('x').value=numeric.find(s=>/pca.*1/i.test(s))||'GC';$('y').value=numeric.find(s=>/pca.*2/i.test(s))||'coverage';
  options($('size'),['length','coverage','GC','coding_density'].map(s=>[s,s]));
  const canvas=$('canvas'),ctx=canvas.getContext('2d'),tip=$('tooltip');let view={x0:0,x1:1,y0:0,y1:1};
  function status(text){$('status').textContent=text;}
  function download(name,blob){const a=document.createElement('a'),url=URL.createObjectURL(blob);a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),5000);}
  function current(){return data.bins.filter(b=>b.set===$('set').value&&b.label.toLowerCase().includes($('search').value.toLowerCase()));}
  const fmt=v=>Number.isFinite(v)?v.toLocaleString(undefined,{maximumFractionDigits:2}):'—';
  function table(){
    const bins=current();$('summary').textContent=bins.length+' candidate bins. A contig may occur in several alternative sets. Only genus-level prokaryotic taxonomy bins and all additional binner bins receive QUAST/CheckM.';
    $('rows').replaceChildren(...bins.map(b=>{
      const tr=document.createElement('tr'),q=b.quality;
      const length=b.members.reduce((n,c)=>n+byId.get(c).length,0);
      for(const value of [b.label,b.members.length,fmt(length),fmt(q.N50),fmt(q.GC_percent),fmt(q.completeness_percent),fmt(q.contamination_percent)]){const td=document.createElement('td');if(tr.children.length===0){const button=document.createElement('button');button.textContent=value;button.onclick=()=>{selected=new Set(b.members);$('label').value=b.label;$('color').value=b.set;$('plotTab').onclick();};td.append(button);}else td.textContent=value;tr.append(td);}
      const note=document.createElement('td');note.textContent=b.quality_note||'QUAST + CheckM';tr.append(note);return tr;
    }));
  }
  function summary(){const groups=V2.groups(assignments);$('curatedSummary').textContent=started?groups.length+' curated bins · '+Object.keys(assignments).length+' assigned / '+points.length+' contigs · '+(points.length-Object.keys(assignments).length)+' unassigned. Baseline: '+baseline:'Choose a candidate set to start curation.';$('selected').textContent=selected.size+' selected';$('undo').disabled=!history.length;}
  function remember(){history.push({...assignments});if(history.length>30)history.shift();}
  const val=(p,axis)=>{let v=metric(p,$(axis).value);return typeof v==='number'&&Number.isFinite(v)?($('log'+axis.toUpperCase()).checked?(v>=0?Math.log10(1+v):NaN):v):NaN;};
  function fit(){let xs=[],ys=[];for(const p of points){const x=val(p,'x'),y=val(p,'y');if(Number.isFinite(x)&&Number.isFinite(y)){xs.push(x);ys.push(y);}}
    const bounds=values=>{let lo=Infinity,hi=-Infinity;for(const v of values){lo=Math.min(lo,v);hi=Math.max(hi,v);}if(!values.length)return[0,1];const pad=(hi-lo||Math.abs(lo)||1)*.08;return[lo-pad,hi+pad];};
    [view.x0,view.x1]=bounds(xs);[view.y0,view.y1]=bounds(ys);draw();}
  function colorMap(){const result=new Map();if($('color').value==='curated'){for(const[c,l]of Object.entries(assignments))result.set(c,l);}else for(const b of data.bins)if(b.set===$('color').value)for(const cid of b.members)result.set(cid,b.label);return result;}
  function draw(){
    if($('plotPanel').hidden)return;const w=Math.max(300,canvas.clientWidth),h=540,dpr=devicePixelRatio||1;canvas.width=w*dpr;canvas.height=h*dpr;ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);hits=[];
    ctx.strokeStyle='#435965';ctx.fillStyle='#b6c9d2';ctx.font='12px system-ui';ctx.beginPath();ctx.moveTo(58,20);ctx.lineTo(58,h-45);ctx.lineTo(w-20,h-45);ctx.stroke();
    ctx.fillText($('x').value+($('logX').checked?' · log10(1+x)':''),w/2,h-8);ctx.save();ctx.translate(15,h/2);ctx.rotate(-Math.PI/2);ctx.fillText($('y').value+($('logY').checked?' · log10(1+x)':''),0,0);ctx.restore();
    for(let i=0;i<=4;i++){const x=58+(w-78)*i/4,y=h-45-(h-65)*i/4;ctx.fillText(fmt(view.x0+(view.x1-view.x0)*i/4),x-15,h-26);ctx.fillText(fmt(view.y0+(view.y1-view.y0)*i/4),20,y);}
    const labels=colorMap();displayLabels=labels;const categories=[...new Set(labels.values())].sort(),colors=new Map(categories.map((c,i)=>[c,palette[i]||'hsl('+((i*137.508)%360)+' 58% 62%)']));
    let maxSize=1;for(const p of points)maxSize=Math.max(maxSize,p[$('size').value]||0);
    for(const p of points){const x=58+(val(p,'x')-view.x0)/(view.x1-view.x0)*(w-78),y=h-45-(val(p,'y')-view.y0)/(view.y1-view.y0)*(h-65);if(!Number.isFinite(x)||!Number.isFinite(y)||x<58||x>w-20||y<20||y>h-45)continue;
      const power=Number($('power').value),radius=power===0?3:2+9*Math.pow(Math.max(0,p[$('size').value]||0)/maxSize,power);
      ctx.beginPath();ctx.arc(x,y,radius,0,Math.PI*2);ctx.fillStyle=colors.get(labels.get(p.id))||'#657985';ctx.globalAlpha=.85;ctx.fill();ctx.globalAlpha=1;if(selected.has(p.id)){ctx.strokeStyle='#fff';ctx.lineWidth=2;ctx.stroke();}hits.push({p,x,y,radius});
    }
    if(gesture?.path?.length>1){ctx.beginPath();ctx.moveTo(...gesture.path[0]);for(const pt of gesture.path.slice(1))ctx.lineTo(...pt);ctx.strokeStyle='#fff';ctx.lineWidth=1;ctx.stroke();}
    $('legend').replaceChildren(...[['Unassigned','#657985'],...categories.map(c=>[c,colors.get(c)])].map(([label,color])=>{const item=document.createElement('span'),swatch=document.createElement('i');swatch.className='swatch';swatch.style.background=color;item.append(swatch,document.createTextNode(label));return item;}));summary();
  }
  function zoom(factor,cx=.5,cy=.5){const dx=(view.x1-view.x0),dy=(view.y1-view.y0),x=view.x0+dx*cx,y=view.y0+dy*cy;view={x0:x-dx*factor*cx,x1:x+dx*factor*(1-cx),y0:y-dy*factor*cy,y1:y+dy*factor*(1-cy)};draw();}
  function nearest(x,y){let best=null,distance=Infinity;for(const hit of hits){const d=Math.hypot(hit.x-x,hit.y-y);if(d<=Math.max(7,hit.radius)&&d<distance){best=hit;distance=d;}}return best;}
  const position=e=>{const r=canvas.getBoundingClientRect();return[e.clientX-r.left,e.clientY-r.top];};
  canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);gesture={path:[position(e)],view:{...view},shift:e.shiftKey};tip.hidden=true;};
  canvas.onpointermove=e=>{
    const [x,y]=position(e);
    if(gesture){gesture.path.push([x,y]);if($('drag').value==='pan'){const [sx,sy]=gesture.path[0],dx=(x-sx)/(canvas.clientWidth-78)*(gesture.view.x1-gesture.view.x0),dy=(y-sy)/475*(gesture.view.y1-gesture.view.y0);view={x0:gesture.view.x0-dx,x1:gesture.view.x1-dx,y0:gesture.view.y0+dy,y1:gesture.view.y1+dy};}draw();return;}
    const hit=nearest(x,y);tip.hidden=!hit;if(hit){tip.textContent=[hit.p.id,...['length','GC','coverage','coding_density'].map(k=>k+': '+fmt(hit.p[k])),...Object.entries(hit.p).filter(([k])=>k.startsWith('taxon_')).map(([k,v])=>k+': '+v),'Candidate bin: '+(displayLabels.get(hit.p.id)||'unassigned'),...Object.keys(qualityFields).map(k=>k+': '+fmt(metric(hit.p,k))),'Curated bin: '+(assignments[hit.p.id]||'unassigned')].join('\n');tip.style.left=Math.min(e.clientX+15,innerWidth-470)+'px';tip.style.top=Math.max(0,Math.min(e.clientY+10,innerHeight-250))+'px';}
  };
  canvas.onpointerup=e=>{if(!gesture)return;const g=gesture;gesture=null;const [x,y]=position(e),[sx,sy]=g.path[0];if(Math.hypot(x-sx,y-sy)<4){const hit=nearest(x,y);if(hit){if(selected.has(hit.p.id))selected.delete(hit.p.id);else selected.add(hit.p.id);}}else if($('drag').value==='lasso'){if(!g.shift)selected.clear();for(const hit of hits)if(V2.inPolygon(hit.x,hit.y,g.path))selected.add(hit.p.id);}draw();};
  canvas.onpointercancel=()=>{gesture=null;draw();};canvas.onpointerleave=()=>{tip.hidden=true;};
  canvas.addEventListener('wheel',e=>{if(!$('wheel').checked)return;e.preventDefault();const[x,y]=position(e);zoom(e.deltaY>0?1.18:1/1.18,Math.max(0,Math.min(1,(x-58)/(canvas.clientWidth-78))),Math.max(0,Math.min(1,(495-y)/475)));},{passive:false});
  $('binsTab').onclick=()=>{$('binsPanel').hidden=false;$('plotPanel').hidden=true;$('binsTab').classList.add('active');$('plotTab').classList.remove('active');};
  $('plotTab').onclick=()=>{$('binsPanel').hidden=true;$('plotPanel').hidden=false;$('plotTab').classList.add('active');$('binsTab').classList.remove('active');fit();};
  $('start').onclick=()=>{if(started&&!confirm('Replace the current curated assignments with this candidate set? Export assignments first to retain them.'))return;assignments=Object.create(null);for(const b of data.bins)if(b.set===$('set').value)for(const cid of b.members)assignments[cid]=b.label;baseline=$('set').value;started=true;history=[];$('color').value='curated';summary();draw();status('Curation started. You can move contigs between bins, merge bins by label, or remove assignments.');};
  $('assign').onclick=()=>{const label=$('label').value.trim();if(!started)return status('Start curation from a candidate set first.');if(!selected.size)return status('Select contigs first.');if(!label||label.length>200||/[\t\r\n]/.test(label))return status('Enter a bin label without tabs or newlines.');remember();for(const cid of selected)assignments[cid]=label;$('color').value='curated';draw();};
  $('unassign').onclick=()=>{if(!started||!selected.size)return;remember();for(const cid of selected)delete assignments[cid];draw();};
  $('undo').onclick=()=>{if(history.length){assignments=Object.assign(Object.create(null),history.pop());draw();summary();}};
  $('clear').onclick=()=>{selected.clear();draw();};$('zoomIn').onclick=()=>zoom(.7);$('zoomOut').onclick=()=>zoom(1/.7);$('fit').onclick=fit;
  $('set').onchange=table;$('search').oninput=table;for(const id of ['x','y','logX','logY'])$(id).onchange=fit;for(const id of ['size','power'])$(id).onchange=draw;$('color').onchange=()=>{if($('x').value in qualityFields||$('y').value in qualityFields)fit();else draw();};
  $('load').onchange=async()=>{try{const file=$('load').files[0];if(!file)return;const saved=V2.parseText(await file.text());assignments=V2.validateSelection(saved,data);baseline=saved.baseline||'Imported curation';started=true;history=[];$('color').value='curated';summary();draw();status('Curation restored.');}catch(e){status(e.message);}};
  $('export').onclick=()=>{try{
    if(!started)throw Error('Start curation first.');
    const text=V2.exportText(data,assignments,baseline);
    download('metahopper_curated_bins.tsv',new Blob([text],{type:'text/tab-separated-values;charset=utf-8'}));
    status(data.phase==='expanded'?'Exported assignments for this expanded catalogue. Final FASTAs are in the backend final-results ZIP.':'Exported the complete curated bin assignments. Give this TSV and the original V2 run directory to metahopper_expand.py.');
  }catch(e){status(e.message);}};
  window.addEventListener('resize',draw);table();summary();
})();
