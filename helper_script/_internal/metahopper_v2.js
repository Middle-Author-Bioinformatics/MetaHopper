/* MetaHopper V2: curation assignments always refer to one immutable catalogue. */
'use strict';
const V2 = (() => {
  const enc = new TextEncoder();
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
  let crcTable;
  function crc32(bytes) {
    if (!crcTable) crcTable = Array.from({length:256}, (_,n) => {
      let c=n; for(let k=0;k<8;k++) c=(c&1)?0xedb88320^(c>>>1):c>>>1; return c>>>0;
    });
    let c=0xffffffff; for(const v of bytes) c=crcTable[(c^v)&255]^(c>>>8); return (c^0xffffffff)>>>0;
  }
  function zip(files) {
    if(files.length>65535) throw Error('Too many files for browser ZIP export.');
    const parts=[], central=[]; let offset=0, centralSize=0;
    for(const [name,content] of files) {
      const filename=enc.encode(name), bytes=typeof content==='string'?enc.encode(content):content;
      if(bytes.length>=0xffffffff || offset+bytes.length+filename.length+30>=0xffffffff) throw Error('Browser ZIP limit exceeded. Export smaller bin sets.');
      const crc=crc32(bytes), head=new Uint8Array(30), view=new DataView(head.buffer);
      view.setUint32(0,0x04034b50,true);view.setUint16(4,20,true);view.setUint16(6,0x800,true);
      view.setUint32(14,crc,true);view.setUint32(18,bytes.length,true);view.setUint32(22,bytes.length,true);view.setUint16(26,filename.length,true);
      parts.push(head,filename,bytes);
      const c=new Uint8Array(46), cv=new DataView(c.buffer);
      cv.setUint32(0,0x02014b50,true);cv.setUint16(4,20,true);cv.setUint16(6,20,true);cv.setUint16(8,0x800,true);
      cv.setUint32(16,crc,true);cv.setUint32(20,bytes.length,true);cv.setUint32(24,bytes.length,true);cv.setUint16(28,filename.length,true);cv.setUint32(42,offset,true);
      central.push(c,filename);centralSize+=c.length+filename.length;offset+=head.length+filename.length+bytes.length;
    }
    if(offset+centralSize>=0xffffffff) throw Error('Browser ZIP limit exceeded.');
    const end=new Uint8Array(22), ev=new DataView(end.buffer);
    ev.setUint32(0,0x06054b50,true);ev.setUint16(8,files.length,true);ev.setUint16(10,files.length,true);ev.setUint32(12,centralSize,true);ev.setUint32(16,offset,true);
    return new Blob([...parts,...central,end],{type:'application/zip'});
  }
  async function sequences(file, wanted, points, progress=()=>{}) {
    const output=new Map(), index=new Map(points.map(p=>[p.id,p])), seen=new Set();
    let cid=null, chunks=[], buffer='', scanned=0;
    const finish=async()=>{
      if(cid===null || !wanted.has(cid)) return;
      const sequence=chunks.join('').toUpperCase(), point=index.get(cid);
      if(!point || sequence.length!==point.length) throw Error('Companion sequence length differs: '+cid);
      if(!globalThis.crypto?.subtle) throw Error('Sequence verification requires a current browser with Web Crypto support.');
      const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',enc.encode(sequence))),v=>v.toString(16).padStart(2,'0')).join('');
      if(hash!==point.sha256) throw Error('Companion sequence differs: '+cid);
      output.set(cid,sequence);
    };
    const line=async text=>{
      text=text.trim(); if(!text)return;
      if(text.startsWith('>')) {
        await finish();cid=text.slice(1).split(/\s/)[0];chunks=[];
        if(seen.has(cid))throw Error('Duplicate companion FASTA identifier: '+cid);seen.add(cid);
      } else {
        if(cid===null)throw Error('Invalid FASTA: sequence before header.');
        if(wanted.has(cid))chunks.push(text);
      }
    };
    const reader=file.stream().getReader(), decoder=new TextDecoder();
    try {
      while(true) {
        const chunk=await reader.read();if(chunk.done)break;
        scanned+=chunk.value.length;progress(scanned);buffer+=decoder.decode(chunk.value,{stream:true});
        const lines=buffer.split('\n');buffer=lines.pop();for(const text of lines)await line(text);
      }
      buffer+=decoder.decode();if(buffer)await line(buffer);await finish();
    } finally { reader.releaseLock(); }
    if(output.size!==wanted.size)throw Error('Companion FASTA is missing selected contigs.');
    return output;
  }
  async function exportFiles(data, assignments, baseline, fasta, progress) {
    if(!Object.keys(assignments).length)throw Error('No curated bins to export.');
    const manifest=selection(data,assignments,baseline), bins=groups(assignments);
    const seqs=await sequences(fasta,new Set(Object.keys(assignments)),data.points,progress), files=[];
    manifest.bins=[];manifest.excluded_contigs=data.points.length-seqs.size;
    let membership='contig\tbin\tlabel\n';
    bins.forEach(([label,members],i)=>{
      const id='bin_'+String(i+1).padStart(4,'0'), filename='bins/'+id+'.fasta';
      files.push([filename,members.map(cid=>'>'+cid+'\n'+seqs.get(cid)+'\n').join('')]);
      manifest.bins.push({id,label,file:filename,members});
      membership+=members.map(cid=>cid+'\t'+id+'\t'+label+'\n').join('');
    });
    files.push(['selection.json',JSON.stringify(manifest,null,2)],['membership.tsv',membership]);return files;
  }
  return {validateSelection,selection,groups,inPolygon,crc32,zip,sequences,exportFiles};
})();
if(typeof module!=='undefined')module.exports=V2;
if(typeof document!=='undefined')(() => {
  const data=JSON.parse(document.getElementById('data').textContent), $=id=>document.getElementById(id);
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
      const td=document.createElement('td'),link=document.createElement('a');link.href=b.download;link.download=b.set+'_'+b.label.replace(/[^\w.-]+/g,'_')+'.fasta';link.textContent='FASTA';td.append(link);tr.append(td);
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
  $('start').onclick=()=>{if(started&&!confirm('Replace the current curated assignments with this candidate set? Save curation first to retain it.'))return;assignments=Object.create(null);for(const b of data.bins)if(b.set===$('set').value)for(const cid of b.members)assignments[cid]=b.label;baseline=$('set').value;started=true;history=[];$('color').value='curated';summary();draw();status('Curation started. You can move contigs between bins, merge bins by label, or remove assignments.');};
  $('assign').onclick=()=>{const label=$('label').value.trim();if(!started)return status('Start curation from a candidate set first.');if(!selected.size)return status('Select contigs first.');if(!label||label.length>200||/[\t\r\n]/.test(label))return status('Enter a bin label without tabs or newlines.');remember();for(const cid of selected)assignments[cid]=label;$('color').value='curated';draw();};
  $('unassign').onclick=()=>{if(!started||!selected.size)return;remember();for(const cid of selected)delete assignments[cid];draw();};
  $('undo').onclick=()=>{if(history.length){assignments=Object.assign(Object.create(null),history.pop());draw();summary();}};
  $('clear').onclick=()=>{selected.clear();draw();};$('zoomIn').onclick=()=>zoom(.7);$('zoomOut').onclick=()=>zoom(1/.7);$('fit').onclick=fit;
  $('set').onchange=table;$('search').oninput=table;for(const id of ['x','y','logX','logY'])$(id).onchange=fit;for(const id of ['size','power'])$(id).onchange=draw;$('color').onchange=()=>{if($('x').value in qualityFields||$('y').value in qualityFields)fit();else draw();};
  $('save').onclick=()=>{if(!started)return status('Start curation first.');download('metahopper_curation.json',new Blob([JSON.stringify(V2.selection(data,assignments,baseline),null,2)],{type:'application/json'}));};
  $('load').onchange=async()=>{try{const file=$('load').files[0];if(!file)return;const saved=JSON.parse(await file.text());assignments=V2.validateSelection(saved,data);baseline=saved.baseline||'Imported curation';started=true;history=[];$('color').value='curated';summary();draw();status('Curation restored.');}catch(e){status(e.message);}};
  $('export').onclick=async()=>{const button=$('export');try{if(!started)throw Error('Start curation first.');const file=$('fasta').files[0];if(!file)throw Error('Select companion/catalogue.fasta first.');button.disabled=true;const files=await V2.exportFiles(data,{...assignments},baseline,file,n=>status('Reading and verifying companion FASTA: '+Math.round(n/1048576)+' MB'));download('metahopper_curated_bins.zip',V2.zip(files));status(data.phase==='expanded'?'Exported the complete curated final bin set.':'Exported the complete curated bin set. Run metahopper_expand.py with this ZIP and the original V2 run.');}catch(e){status(e.message);}finally{button.disabled=false;}};
  window.addEventListener('resize',draw);table();summary();
})();
