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
    const points=new Map(data.points.map(p=>[p.id,p]));
    result.sequences=Object.fromEntries(Object.keys(assignments).map(id=>[id,{length:points.get(id)?.length,sha256:points.get(id)?.sequence_sha256}]));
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
    const text=(id+' '+(label||'Unassigned')).toLowerCase(),terms=value=>String(value||'').toLowerCase().split(',').map(s=>s.trim()).filter(Boolean);
    const wanted=terms(include),blocked=terms(exclude);
    return (!wanted.length||wanted.some(term=>text.includes(term)))&&!blocked.some(term=>text.includes(term));
  }
  function pointRadius(value,maximum,power){
    if(power===0)return 3;
    if(!Number.isFinite(value)||value<=0||!Number.isFinite(maximum)||maximum<=0)return 0;
    return 11*Math.pow(Math.min(1,value/maximum),power);
  }
  const powers={lin:1,cbrt:1/3,sqrt:.5,sq:2,cube:3};
  function scale(value,mode){
    if(!Number.isFinite(value))return NaN;
    if(mode==='log')return value>0?Math.log10(value):NaN;
    if(mode==='log1p')return value>=0?Math.log1p(value)/Math.LN10:NaN;
    const power=powers[mode]||1;
    return Math.sign(value)*Math.pow(Math.abs(value),power);
  }
  function inverseScale(value,mode){
    if(!Number.isFinite(value))return NaN;
    if(mode==='log')return Math.pow(10,value);
    if(mode==='log1p')return Math.expm1(value*Math.LN10);
    return Math.sign(value)*Math.pow(Math.abs(value),1/(powers[mode]||1));
  }
  function formatTick(value){
    if(!Number.isFinite(value))return '—';
    if(value===0)return '0';
    const absolute=Math.abs(value);
    return absolute>=10000||absolute<.001?value.toExponential(2).replace(/\.?0+e/,'e').replace('e+','e'):
      value.toLocaleString(undefined,{maximumSignificantDigits:4});
  }
  function scgEstimate(points,total){
    if(!Number.isInteger(total)||total<1||points.some(p=>!p.scg))return null;
    const copies=new Map();
    for(const point of points)for(const[marker,n]of Object.entries(point.scg))copies.set(marker,(copies.get(marker)||0)+n);
    const extra=[...copies.values()].reduce((sum,n)=>sum+Math.max(0,n-1),0);
    return {unique:copies.size,extra,completeness:100*copies.size/total,redundancy:100*extra/total};
  }
  function binStats(points){
    const lengths=points.map(p=>p.length).sort((a,b)=>b-a),length=lengths.reduce((n,x)=>n+x,0);
    let sum=0,N50=0;for(const n of lengths){sum+=n;if(sum>=length/2){N50=n;break;}}
    const GC_percent=length&&points.every(p=>Number.isFinite(p.GC))?points.reduce((n,p)=>n+p.GC*p.length,0)/length:null;
    const measured=points.filter(p=>Number.isFinite(p.coverage)),measuredLength=measured.reduce((n,p)=>n+p.length,0);
    const mean_coverage=measuredLength?measured.reduce((n,p)=>n+p.coverage*p.length,0)/measuredLength:null;
    const assessed=points.filter(p=>typeof p.circular==='boolean');
    return {length,contigs:points.length,N50,GC_percent,mean_coverage,coverage_fraction:length?measuredLength/length:0,circular_contigs:assessed.length?assessed.filter(p=>p.circular).length:null,circularity_assessed:assessed.length};
  }
  function colorLab(hex){
    const rgb=[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16)/255).map(v=>v<=.04045?v/12.92:((v+.055)/1.055)**2.4);
    const [r,g,b]=rgb,f=v=>v>.008856?Math.cbrt(v):7.787*v+16/116;
    const x=f((.4124564*r+.3575761*g+.1804375*b)/.95047),y=f(.2126729*r+.7151522*g+.072175*b),z=f((.0193339*r+.119192*g+.9503041*b)/1.08883);
    return [116*y-16,500*(x-y),200*(y-z)];
  }
  const colorDistance=(a,b)=>a.reduce((sum,v,i)=>sum+(v-b[i])**2,0);
  const colorCandidates=(()=>{
    const colors=new Set(['#4e79a7','#f28e2b','#e15759','#76b7b2','#59a14f','#b07aa1','#edc948','#ff9da7','#9c755f']);
    for(let h=0;h<360;h+=15)for(const l of [.4,.55,.65]){
      const a=.7*Math.min(l,1-l),channel=n=>{const k=(n+h/30)%12;return Math.round(255*(l-a*Math.max(-1,Math.min(k-3,9-k,1)))).toString(16).padStart(2,'0');};
      colors.add('#'+channel(0)+channel(8)+channel(4));
    }
    return [...colors].map(hex=>({hex,lab:colorLab(hex)}));
  })();
  class ColorPalette {
    constructor(){this.reset();}
    reset(){this.colors=new Map([['Unassigned','#64748b'],['Unclassified','#94a3b8']]);}
    ensure(labels){for(const label of [...new Set(labels)].sort())this.get(label);return this;}
    get(label){
      label=label||'Unassigned';if(this.colors.has(label))return this.colors.get(label);
      const used=[...this.colors.values()].map(colorLab),taken=new Set(this.colors.values());let best=null,score=-1;
      for(const candidate of colorCandidates){
        if(taken.has(candidate.hex))continue;
        const separation=Math.min(...used.map(lab=>colorDistance(lab,candidate.lab)));
        if(separation>score){best=candidate.hex;score=separation;}
      }
      // Beyond the separated candidate pool, keep colours unique and editable.
      if(!best){let n=this.colors.size;do{best='#'+((Math.imul(++n,0x9e3779)>>>0)&0xffffff).toString(16).padStart(6,'0');}while(taken.has(best));}
      this.colors.set(label,best);return best;
    }
    set(label,color){if(!/^#[0-9a-f]{6}$/i.test(color))throw Error('Choose a valid bin colour.');this.colors.set(label||'Unassigned',color.toLowerCase());}
  }
  return {validateSelection,selection,groups,inPolygon,exportText,nameMatches,pointRadius,scale,inverseScale,formatTick,scgEstimate,binStats,ColorPalette};
})();
if(typeof module!=='undefined')module.exports=V2;

if(typeof document!=='undefined')(() => {
  const data=JSON.parse(document.getElementById('data').textContent),$=id=>document.getElementById(id);
  $('kraken2Tab').hidden=!data.reports?.kraken2;
  const notes=[...new Set((data.backend_status||[]).map(row=>row.reason).filter(Boolean))];
  $('backendStatus').textContent=notes.join('\n');$('backendStatus').hidden=!notes.length;
  let assignments=Object.create(null),originalAssignments=Object.create(null),savedContigs=new Set(),baseline=null,started=false,history=[],selected=new Set(),hits=[],gesture=null,displayLabels=new Map();
  let zoomActive=false,initialized=false,detailBin=null,sortKey='length',sortDirection=-1,binFilters=new Map();
  let maximized=false,nativeFullscreen=false,previousOverflow='',completeBinCount=0,completeContigCount=0;
  const points=data.points,byId=new Map(points.map(p=>[p.id,p])),binsById=new Map(data.bins.map(b=>[b.id,b]));
  const sets=data.sets||[...new Set(data.bins.map(b=>b.set))],qualityFields={bin_completeness:'completeness_percent',bin_contamination:'contamination_percent',bin_scg_completeness:'scg_completeness_percent',bin_scg_redundancy:'scg_redundancy_percent',bin_N50:'N50',bin_contigs:'contigs'};
  const qualityBySet=new Map(),binValues=new Map();
  for(const b of data.bins){const members=b.members.map(cid=>byId.get(cid)),scg=V2.scgEstimate(members,data.scg?.total_markers),v={...V2.binStats(members),...b.quality,label:b.label,scg_completeness_percent:scg?.completeness,scg_redundancy_percent:scg?.redundancy};if(!qualityBySet.has(b.set))qualityBySet.set(b.set,new Map());for(const cid of b.members)qualityBySet.get(b.set).set(cid,v);binValues.set(b.id,v);}
  const friendly=s=>!s?'Unbinned contigs':s.startsWith('taxonomy_')?'SprayNPray · '+s.slice(9):s.startsWith('metabat2_')?'MetaBAT2 · '+s.slice(9):({metabat2:'MetaBAT2',comebin:'COMEbin',taxvamb:'TaxVAMB',curated:'Curated bins',curated_final:'Expanded bins'}[s]||s);
  const options=(node,items)=>node.replaceChildren(...items.map(([value,label])=>{const o=document.createElement('option');o.value=value;o.textContent=label;return o;}));
  options($('set'),sets.length?sets.map(s=>[s,friendly(s)]):[['','Unbinned contigs']]);options($('color'),[...sets.map(s=>[s,friendly(s)]),['curated','Curated bins']]);
  if(sets.includes('taxonomy_genus')){$('set').value='taxonomy_genus';$('color').value='taxonomy_genus';}
  const numeric=[...new Set(points.flatMap(p=>Object.keys(p).filter(k=>typeof p[k]==='number'&&Number.isFinite(p[k]))))].filter(k=>!['retained','gc_outlier','coverage_outlier','joint_outlier','n_cds'].includes(k)).concat(Object.keys(qualityFields));
  const fieldLabel=k=>({length:'Length',GC:'GC %',coverage:'Coverage (×)',coding_density:'Coding density',scg_unique:'Unique SCG markers',scg_copies:'SCG copies',bin_completeness:'CheckM completeness %',bin_contamination:'CheckM contamination %',bin_scg_completeness:'SCG completeness %',bin_scg_redundancy:'SCG redundancy %',bin_N50:'Bin N50',bin_contigs:'Bin contig count'}[k]||k);
  for(const id of ['x','y'])options($(id),numeric.map(s=>[s,fieldLabel(s)]));
  $('x').value=numeric.find(s=>/pca.*1|PC1$/i.test(s))||(numeric.includes('GC')?'GC':'length');
  $('y').value=numeric.find(s=>/pca.*2|PC2$/i.test(s))||(numeric.includes('coverage')?'coverage':numeric.includes('coding_density')?'coding_density':'length');
  const scaleGroups=[['Compress large values',[['log1p','Logarithmic (includes zero)'],['log','Log10 (positive only)'],['cbrt','Cube root (∛x)'],['sqrt','Square root (√x)']]],
    ['', [['lin','Linear (x)']]],['Expand large values',[['sq','Square (x²)'],['cube','Cube (x³)']]]];
  const scaleNames={cbrt:'cube root',sqrt:'square root',sq:'square',cube:'cube',log:'log10',log1p:'logarithmic'};
  for(const id of ['xs','ys']){$(id).replaceChildren(...scaleGroups.flatMap(([label,items])=>{const parent=document.createElement(label?'optgroup':'span');options(parent,items);if(label){parent.label=label;return[parent];}return[...parent.children];}));$(id).value=$(id[0]).value==='coverage'?'log1p':'lin';}
  options($('size'),['length','coverage','GC','coding_density'].map(s=>[s,fieldLabel(s)]));
  $('power').value='0';
  const canvas=$('canvas'),ctx=canvas.getContext('2d'),tip=$('tooltip');let view={x0:0,x1:1,y0:0,y1:1};
  let plot={left:100,right:780,top:20,bottom:495,width:680,height:475},drawPending=false,legendKey='';
  const fmt=v=>Number.isFinite(v)?v.toLocaleString(undefined,{maximumFractionDigits:2}):'—';
  function status(text){$('status').textContent=text;}
  function download(name,blob){const a=document.createElement('a'),url=URL.createObjectURL(blob);a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),5000);}
  function colorMap(){const labels=new Map();if($('color').value==='curated'){for(const[c,l]of Object.entries(assignments))labels.set(c,l);}else for(const b of data.bins)if(b.set===$('color').value)for(const cid of b.members)labels.set(cid,b.label);return labels;}
  function updateBinFilters(){const old=$('binFilter').value;binFilters=new Map();if($('color').value==='curated'){for(const[label,ids]of V2.groups(assignments))binFilters.set('curated:'+label,{label,members:ids});}else for(const b of data.bins)if(b.set===$('color').value)binFilters.set(b.id,b);options($('binFilter'),[['','All contigs'],...[...binFilters].map(([key,b])=>[key,b.label])]);if(binFilters.has(old))$('binFilter').value=old;}
  function visiblePoints(labels=colorMap()){const bin=binFilters.get($('binFilter').value),members=bin?new Set(bin.members):null,min=Number($('minLength').value)||0;return points.filter(p=>(!$('hideSaved').checked||!savedContigs.has(p.id))&&(!members||members.has(p.id))&&p.length>=min&&V2.nameMatches(p.id,labels.get(p.id),$('q').value,$('exclude').value));}
  function metric(p,key){return key in qualityFields?qualityBySet.get($('color').value)?.get(p.id)?.[qualityFields[key]]:p[key];}
  const val=(p,axis)=>V2.scale(metric(p,$(axis).value),$(axis+'s').value);
  const nonnegative=new Set(['length','GC','coverage','covered_fraction','coding_density',...Object.keys(qualityFields)]);
  const axisFloor=axis=>nonnegative.has($(axis).value)&&$(axis+'s').value!=='log'?0:-Infinity;
  const axisLabel=axis=>fieldLabel($(axis).value)+($(axis+'s').value==='lin'?'':' · '+scaleNames[$(axis+'s').value]+' scale');
  function constrainView(){for(const axis of ['x','y']){const minimum=axisFloor(axis),low=axis+'0',high=axis+'1';if(view[low]<minimum){view[high]+=minimum-view[low];view[low]=minimum;}}}
  function current(){return data.bins.filter(b=>b.set===$('set').value&&b.label.toLowerCase().includes($('search').value.toLowerCase())).sort((a,b)=>{let x=binValues.get(a.id)[sortKey],y=binValues.get(b.id)[sortKey];if(x==null)return y==null?0:1;if(y==null)return-1;return sortDirection*(typeof x==='string'?x.localeCompare(y):x-y);});}
  function cell(tr,value){const td=document.createElement('td');td.textContent=value;tr.append(td);return td;}
  function table(){
    const bins=current(),values=bins.map(b=>binValues.get(b.id));$('summary').textContent=bins.length+' bins · Click a bin name to select its contigs in BinaRena.'+(data.scg?' SCG estimates use '+data.scg.total_markers+' bacterial HMMs; they do not measure viral or eukaryotic completeness.':'');
    $('binStats').replaceChildren(...[['Bins',bins.length],['Contigs',values.reduce((n,b)=>n+b.contigs,0)],['Total length (Mbp)',values.reduce((n,b)=>n+b.length,0)/1e6],['Assessed bins',bins.filter(b=>b.quality?.status==='completed').length]].map(([label,value])=>{const node=document.createElement('div');node.className='stat';const key=document.createElement('span'),number=document.createElement('strong');key.textContent=label;number.textContent=fmt(value);node.append(key,number);return node;}));
    $('rows').replaceChildren(...bins.map(b=>{const tr=document.createElement('tr'),q=b.quality||{},v=binValues.get(b.id),name=cell(tr,'');const button=document.createElement('button');button.className='bin-link';button.textContent=b.label;button.onclick=()=>focusBin(b);name.append(button);
      if(b.assembly_mode){const mode=document.createElement('small');mode.className='hint';mode.style.display='block';mode.textContent='Unicycler '+b.assembly_mode;name.append(mode);}
      for(const value of [b.members.length,fmt(v.length),fmt(v.N50),fmt(v.GC_percent),fmt(v.mean_coverage)+(v.coverage_fraction>0&&v.coverage_fraction<1?' (partial)':''),v.circular_contigs===null?'—':v.circular_contigs+' / '+b.members.length+(v.circularity_assessed<b.members.length?' ('+(b.members.length-v.circularity_assessed)+' unknown)':''),fmt(q.completeness_percent),fmt(q.contamination_percent),fmt(v.scg_completeness_percent),fmt(v.scg_redundancy_percent)])cell(tr,value);
      const scope=cell(tr,q.status==='completed'?'Assessed':'—');scope.title=b.quality_note||'QUAST and CheckM';
      const action=cell(tr,''),details=document.createElement('button');details.className='details-button';details.textContent='Details';details.onclick=()=>openDetails(b);action.append(details);return tr;}));
    const compared=bins.filter(b=>b.original_quality);$('expansionComparison').hidden=!compared.length;
    $('comparisonRows').replaceChildren(...compared.flatMap(b=>[['Original',b.original_quality],['Expanded · '+b.assembly_mode,b.quality]].map(([version,q])=>{const tr=document.createElement('tr');for(const value of [b.label,version,fmt(q.total_length_bp),fmt(q.num_contigs),fmt(q.N50),fmt(q.completeness_percent),fmt(q.contamination_percent)])cell(tr,value);return tr;})));
  }
  function showContigs(){if(!detailBin)return;const query=$('binContigSearch').value.toLowerCase(),members=detailBin.members.filter(c=>c.toLowerCase().includes(query));$('binContigCount').textContent='Showing '+Math.min(members.length,500)+' of '+members.length+' matching contigs.';$('binContigs').replaceChildren(...members.slice(0,500).map(cid=>{const p=byId.get(cid),tr=document.createElement('tr');for(const v of [cid,fmt(p.length),fmt(p.GC),fmt(p.coverage),fmt(p.coding_density),p.circular===true?'Yes':p.circular===false?'No':'Unknown'])cell(tr,v);return tr;}));}
  function openDetails(b){detailBin=b;$('binDetails').hidden=false;$('binDetailTitle').textContent=b.label;$('binContigSearch').value='';const q=b.quality||{},v=binValues.get(b.id);$('binDetailSummary').textContent=friendly(b.set)+' · '+b.members.length+' contigs · '+fmt(v.length)+' bp · '+(q.status==='completed'?'CheckM completeness '+fmt(q.completeness_percent)+'%; contamination '+fmt(q.contamination_percent)+'%.':b.quality_note||'CheckM assessment unavailable.')+(Number.isFinite(v.scg_completeness_percent)?' SCG completeness '+fmt(v.scg_completeness_percent)+'%; redundancy '+fmt(v.scg_redundancy_percent)+'% ('+data.scg.total_markers+' bacterial HMMs).':'');showContigs();$('binDetails').scrollIntoView?.({block:'nearest'});}
  function selectTab(name){
    if(maximized&&name!=='plot')exitMaximized();
    for(const key of ['phyloflash','bins','plot','kraken2']){$(key+'Panel').hidden=key!==name;$(key+'Tab').classList[key===name?'add':'remove']('active');}
    $('binControls').hidden=!['bins','plot'].includes(name);
    if(data.reports?.[name]&&!$(name+'Frame').srcdoc)$(name+'Frame').srcdoc=data.reports[name];
  }
  function showPlot(){const wasHidden=$('plotPanel').hidden;selectTab('plot');if(!initialized){initialized=true;fit();}else if(wasHidden)draw();}
  function focusBin(b){selected=new Set(b.members.filter(cid=>!$('hideSaved').checked||!savedContigs.has(cid)));$('label').value='';$('color').value=b.set;$('q').value='';$('exclude').value='';$('minLength').value='0';updateBinFilters();$('binFilter').value='';showPlot();if(selected.size)fit(true);else draw();status(selected.size?'Selected '+selected.size+' contigs from '+b.label+'. Enter a name to save this selection.':'These contigs are already saved. Click a saved bin to review it.');}
  const displayedSet=()=>$('color').value==='curated'?$('set').value:$('color').value;
  function savedAssignments(){const result=Object.create(null);for(const cid of savedContigs)result[cid]=assignments[cid];return result;}
  function showSavedBin(label,members){$('hideSaved').checked=false;$('q').value='';$('exclude').value='';$('minLength').value='0';$('color').value='curated';updateBinFilters();$('binFilter').value='';selected=new Set(members);$('label').value=label;showPlot();fit(true);status('Reviewing saved bin '+label+'. Select contigs to rename, add to, or unsave.');}
  function refreshSaved(){const saved=V2.groups(savedAssignments());completeBinCount=V2.groups(assignments).length;completeContigCount=Object.keys(assignments).length;$('savedSummary').textContent=saved.length?saved.length+' saved bin'+(saved.length===1?'':'s')+' · '+savedContigs.size+' contigs':'No bins saved yet.';$('savedBins').replaceChildren(...saved.map(([label,members])=>{const item=document.createElement('li'),name=document.createElement('button'),facts=document.createElement('small');name.className='bin-link';name.textContent=label;name.title='Show and select this saved bin';name.onclick=()=>showSavedBin(label,members);const estimate=V2.scgEstimate(members.map(cid=>byId.get(cid)),data.scg?.total_markers);facts.textContent=members.length+' contigs · '+fmt(members.reduce((n,cid)=>n+byId.get(cid).length,0))+' bp · '+(estimate?estimate.completeness.toFixed(1)+'% complete · '+estimate.redundancy.toFixed(1)+'% redundant':'SCG estimates unavailable');item.append(name,facts);return item;}));options($('savedNames'),saved.map(([label])=>[label,label]));summary();}
  function copySet(set){originalAssignments=Object.create(null);for(const b of data.bins)if(b.set===set)for(const cid of b.members)originalAssignments[cid]=b.label;assignments=Object.assign(Object.create(null),originalAssignments);savedContigs.clear();baseline=set;started=true;history=[];refreshSaved();}
  function ensureCuration(){if(!started)copySet(displayedSet());}
  function summary(){$('plotTitle').textContent='Contig explorer'+(selected.size?' · '+selected.size+' selected':'');$('curatedSummary').textContent=started?completeBinCount+' bins · '+completeContigCount+' assigned contigs. Starting set: '+friendly(baseline):'Includes the complete '+friendly(displayedSet())+' candidate set, with any edits you make.';if(!started&&!sets.length)$('curatedSummary').textContent='No automatic bins. Select contigs to create a bin.';$('selected').textContent=selected.size+' selected';const bp=[...selected].reduce((sum,cid)=>sum+byId.get(cid).length,0);$('selectionSize').textContent=bp.toLocaleString('en-US')+' bp'+(bp>=1e6?' ('+(bp/1e6).toFixed(3)+' Mbp)':bp>=1000?' ('+(bp/1000).toFixed(2)+' kbp)':'');const scg=V2.scgEstimate([...selected].map(cid=>byId.get(cid)),data.scg?.total_markers);$('selectionScg').textContent=scg?scg.completeness.toFixed(1)+'% complete · '+scg.redundancy.toFixed(1)+'% redundant':'Unavailable';$('scgHint').textContent=scg?scg.unique+' / '+data.scg.total_markers+' unique markers · '+scg.extra+' extra copies. Bacterial marker estimates; not viral/eukaryotic completeness.':'SCG profiles are unavailable for one or more selected contigs.';$('undo').disabled=!history.length;$('assign').disabled=!selected.size;$('unassign').disabled=![...selected].some(cid=>savedContigs.has(cid));$('exportSaved').disabled=!savedContigs.size;$('showGraph').disabled=!selected.size;}
  function remember(){history.push({assignments:{...assignments},saved:[...savedContigs],selected:[...selected],label:$('label').value,hideSaved:$('hideSaved').checked});if(history.length>30)history.shift();}
  function fit(selectionOnly=false){let xs=[],ys=[];for(const p of visiblePoints()){if(selectionOnly&&!selected.has(p.id))continue;const x=val(p,'x'),y=val(p,'y');if(Number.isFinite(x)&&Number.isFinite(y)){xs.push(x);ys.push(y);}}
    if(selectionOnly&&!xs.length){status('No selected contigs have values on these axes.');return;}
    const bounds=(values,axis)=>{let lo=Infinity,hi=-Infinity;for(const v of values){lo=Math.min(lo,v);hi=Math.max(hi,v);}if(!values.length)return[0,1];const pad=(hi-lo||Math.abs(lo)||1)*.1;return[Math.max(axisFloor(axis),lo-pad),hi+pad];};[view.x0,view.x1]=bounds(xs,'x');[view.y0,view.y1]=bounds(ys,'y');draw();}
  const colorPalettes=new Map();
  function palette(){const key=$('color').value;if(!colorPalettes.has(key))colorPalettes.set(key,new V2.ColorPalette());return colorPalettes.get(key);}
  function colour(label){return palette().get(label);}
  function draw(){if($('plotPanel').hidden)return;constrainView();const w=Math.max(1,canvas.clientWidth||800),h=Math.max(1,canvas.clientHeight||540),dpr=devicePixelRatio||1;if(canvas.width!==Math.round(w*dpr))canvas.width=Math.round(w*dpr);if(canvas.height!==Math.round(h*dpr))canvas.height=Math.round(h*dpr);ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);hits=[];
    const style=typeof getComputedStyle==='function'?getComputedStyle(document.documentElement):null;ctx.strokeStyle=style?.getPropertyValue('--line')||'#435965';ctx.fillStyle=style?.getPropertyValue('--mut')||'#63757f';ctx.font='12px system-ui';
    const ticks=axis=>Array.from({length:5},(_,i)=>V2.formatTick(V2.inverseScale(view[axis+'0']+(view[axis+'1']-view[axis+'0'])*i/4,$(axis+'s').value))),xticks=ticks('x'),yticks=ticks('y');
    // A fixed gutter keeps the cursor's data position stable when tick labels change.
    const left=Math.min(100,w*.25);plot={left,right:w-20,top:20,bottom:h-45,width:Math.max(1,w-left-20),height:Math.max(1,h-65)};
    ctx.beginPath();ctx.moveTo(plot.left,plot.top);ctx.lineTo(plot.left,plot.bottom);ctx.lineTo(plot.right,plot.bottom);ctx.stroke();ctx.textAlign='center';ctx.fillText(axisLabel('x'),plot.left+plot.width/2,h-8);ctx.save();ctx.translate(15,h/2);ctx.rotate(-Math.PI/2);ctx.fillText(axisLabel('y'),0,0);ctx.restore();ctx.textBaseline='middle';for(let i=0;i<=4;i++){const x=plot.left+plot.width*i/4,y=plot.bottom-plot.height*i/4;ctx.textAlign='center';ctx.fillText(xticks[i],x,h-26);ctx.textAlign='right';ctx.fillText(yticks[i],plot.left-9,y);}ctx.textAlign='start';ctx.textBaseline='alphabetic';
    const labels=colorMap();palette().ensure([...labels.values()]);displayLabels=labels;const visible=visiblePoints(labels);let maxSize=0,sizeHidden=0;for(const p of visible)if(Number.isFinite(p[$('size').value]))maxSize=Math.max(maxSize,p[$('size').value]);
    for(const p of visible){const x=plot.left+(val(p,'x')-view.x0)/(view.x1-view.x0)*plot.width,y=plot.bottom-(val(p,'y')-view.y0)/(view.y1-view.y0)*plot.height;if(!Number.isFinite(x)||!Number.isFinite(y)||x<plot.left||x>plot.right||y<plot.top||y>plot.bottom)continue;const power=Number($('power').value),scaled=V2.pointRadius(p[$('size').value],maxSize,power),radius=selected.has(p.id)?Math.max(3,scaled):scaled;if(radius<.35){sizeHidden++;continue;}ctx.beginPath();ctx.arc(x,y,radius,0,Math.PI*2);ctx.fillStyle=colour(labels.get(p.id));ctx.globalAlpha=selected.size&&!selected.has(p.id)?.35:.9;ctx.fill();ctx.globalAlpha=1;if(selected.has(p.id)){ctx.strokeStyle=style?.getPropertyValue('--ink')||'#16222b';ctx.lineWidth=2;ctx.stroke();}hits.push({p,x,y,radius});}
    if(gesture?.path?.length>1&&!zoomActive){ctx.beginPath();ctx.moveTo(...gesture.path[0]);for(const pt of gesture.path.slice(1))ctx.lineTo(...pt);ctx.closePath();ctx.strokeStyle=style?.getPropertyValue('--acc')||'#136b78';ctx.lineWidth=1;ctx.stroke();}
    const categories=[...new Set(visible.map(p=>labels.get(p.id)||'Unassigned'))].sort(),key=$('color').value+JSON.stringify(categories);if(key!==legendKey){legendKey=key;$('legend').replaceChildren(...categories.map(label=>{const item=document.createElement('label'),swatch=document.createElement('input');item.className='bin-legend-item';swatch.type='color';swatch.value=colour(label);swatch.setAttribute('aria-label','Colour for '+label);swatch.title='Change colour for '+label;swatch.oninput=()=>{palette().set(label,swatch.value);draw();};item.append(swatch,document.createTextNode(label));return item;}));}$('shown').textContent=visible.length.toLocaleString()+' of '+points.length.toLocaleString()+' contigs pass the filters · '+hits.length.toLocaleString()+' on screen'+(sizeHidden?' · '+sizeHidden.toLocaleString()+' too small to draw':'')+($('hideSaved').checked&&savedContigs.size?' · '+savedContigs.size.toLocaleString()+' saved contigs hidden':'');summary();}
  function requestDraw(){if(typeof requestAnimationFrame!=='function'){draw();return;}if(!drawPending){drawPending=true;requestAnimationFrame(()=>{drawPending=false;draw();});}}
  function filterChanged(){const visible=new Set(visiblePoints().map(p=>p.id));selected=new Set([...selected].filter(cid=>visible.has(cid)));fit();}
  function zoom(factor,cx=.5,cy=.5){const dx=view.x1-view.x0,dy=view.y1-view.y0,x=view.x0+dx*cx,y=view.y0+dy*cy;const nx=dx*factor,ny=dy*factor;if(!Number.isFinite(nx)||!Number.isFinite(ny)||nx<Number.EPSILON*Math.max(1,Math.abs(x))*16||ny<Number.EPSILON*Math.max(1,Math.abs(y))*16)return;view={x0:x-nx*cx,x1:x+nx*(1-cx),y0:y-ny*cy,y1:y+ny*(1-cy)};constrainView();requestDraw();}
  function nearest(x,y){let best=null,distance=Infinity;for(const hit of hits){const d=Math.hypot(hit.x-x,hit.y-y);if(d<=Math.max(7,hit.radius)&&d<distance){best=hit;distance=d;}}return best;}
  const position=e=>{const r=canvas.getBoundingClientRect();return[e.clientX-r.left,e.clientY-r.top];};
  canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);gesture={path:[position(e)],view:{...view},plot:{...plot},shift:e.shiftKey};tip.hidden=true;};
  canvas.onpointermove=e=>{const[x,y]=position(e);if(gesture){gesture.path.push([x,y]);if(zoomActive){const[sx,sy]=gesture.path[0],dx=(x-sx)/gesture.plot.width*(gesture.view.x1-gesture.view.x0),dy=(y-sy)/gesture.plot.height*(gesture.view.y1-gesture.view.y0);view={x0:gesture.view.x0-dx,x1:gesture.view.x1-dx,y0:gesture.view.y0+dy,y1:gesture.view.y1+dy};}requestDraw();return;}const hit=nearest(x,y);tip.hidden=!hit;if(hit){tip.textContent=[hit.p.id,'Circular: '+(hit.p.circular===true?'yes':hit.p.circular===false?'no':'unknown'),...['length','GC','coverage','coding_density','scg_unique','scg_copies'].map(k=>fieldLabel(k)+': '+fmt(hit.p[k])),...Object.entries(hit.p).filter(([k])=>k.startsWith('taxon_')).map(([k,v])=>k+': '+v),'Bin: '+(displayLabels.get(hit.p.id)||'Unassigned'),...Object.keys(qualityFields).map(k=>fieldLabel(k)+': '+fmt(metric(hit.p,k))),'Curated bin: '+(assignments[hit.p.id]||'Unassigned')].join('\n');tip.style.left=Math.max(0,Math.min(e.clientX+15,innerWidth-470))+'px';tip.style.top=Math.max(0,Math.min(e.clientY+10,innerHeight-250))+'px';}};
  canvas.onpointerup=e=>{if(!gesture)return;const g=gesture;gesture=null;const[x,y]=position(e),[sx,sy]=g.path[0];g.path.push([x,y]);if(!zoomActive&&Math.hypot(x-sx,y-sy)<4){const hit=nearest(x,y);if(hit){if(selected.has(hit.p.id))selected.delete(hit.p.id);else selected.add(hit.p.id);}}else if(!zoomActive){if(!g.shift)selected.clear();for(const hit of hits)if(V2.inPolygon(hit.x,hit.y,g.path))selected.add(hit.p.id);}draw();};canvas.onpointercancel=()=>{gesture=null;draw();};canvas.onpointerleave=()=>{tip.hidden=true;};
  canvas.addEventListener('wheel',e=>{if(!zoomActive)return;e.preventDefault();tip.hidden=true;const[x,y]=position(e),delta=e.deltaY*(e.deltaMode===1?16:e.deltaMode===2?plot.height:1);zoom(Math.exp(Math.max(-120,Math.min(120,delta))*.0015),Math.max(0,Math.min(1,(x-plot.left)/plot.width)),Math.max(0,Math.min(1,(plot.bottom-y)/plot.height)));},{passive:false});
  $('zoomMode').onclick=()=>{zoomActive=!zoomActive;gesture=null;$('zoomMode').setAttribute('aria-pressed',String(zoomActive));canvas.style.cursor=zoomActive?'grab':'crosshair';$('modeHint').textContent=zoomActive?'Zoom mode: scroll to zoom at the cursor; drag to pan.':'Selection mode: drag to lasso; Shift adds to the selection.';};
  function setMaximized(active){if(active===maximized){draw();return;}maximized=active;const panel=$('plotPanel');panel.classList.remove('show-settings');$('settingsToggle').setAttribute('aria-expanded','false');if(active){previousOverflow=document.body?.style.overflow||'';panel.classList.add('maximized');if(document.body)document.body.style.overflow='hidden';}else{panel.classList.remove('maximized');if(document.body)document.body.style.overflow=previousOverflow;}$('fullscreen').textContent=active?'↙ Exit full screen':'⛶ Maximize';$('fullscreen').setAttribute('aria-pressed',String(active));tip.hidden=true;gesture=null;draw();}
  function exitMaximized(){if(document.fullscreenElement===$('plotPanel')&&document.exitFullscreen)document.exitFullscreen().catch(()=>{});nativeFullscreen=false;setMaximized(false);}
  $('fullscreen').onclick=async()=>{if(maximized){exitMaximized();return;}setMaximized(true);$('fullscreen').focus?.();if($('plotPanel').requestFullscreen){try{await $('plotPanel').requestFullscreen();nativeFullscreen=document.fullscreenElement===$('plotPanel');}catch(_){nativeFullscreen=false;}}};
  $('settingsToggle').onclick=()=>{const show=!$('plotPanel').classList.contains('show-settings');$('plotPanel').classList[show?'add':'remove']('show-settings');$('settingsToggle').setAttribute('aria-expanded',String(show));draw();};
  if(typeof document.addEventListener==='function'){document.addEventListener('fullscreenchange',()=>{if(document.fullscreenElement===$('plotPanel')){nativeFullscreen=true;setMaximized(true);}else if(nativeFullscreen){nativeFullscreen=false;setMaximized(false);}});document.addEventListener('keydown',event=>{if(event.key==='Escape'&&maximized&&!$('graphDialog').open)exitMaximized();});}
  $('binsTab').onclick=()=>selectTab('bins');$('plotTab').onclick=showPlot;$('backToBins').onclick=$('binsTab').onclick;
  $('phyloflashTab').onclick=()=>selectTab('phyloflash');$('kraken2Tab').onclick=()=>selectTab('kraken2');
  if(data.reports?.phyloflash_failure){const failure=data.reports.phyloflash_failure,node=$('phyloflashMissing');node.textContent='phyloFlash failed. The remaining analysis continued. '+failure.error+' Log: '+failure.log;if(failure.download){const link=document.createElement('a');link.textContent=' Download phyloFlash log';link.href=failure.download;link.download='phyloflash.log';node.append(link);}}
  if(data.reports?.phyloflash){$('phyloflashMissing').hidden=true;$('phyloflashFrame').hidden=false;}
  $('start').onclick=()=>{if(started&&!confirm('Replace the complete set and clear saved bins? Export first if you want to keep a copy.'))return;copySet($('set').value);selected.clear();$('label').value='';$('color').value='curated';updateBinFilters();showPlot();draw();status('Copied '+friendly(baseline)+'. Select contigs and enter a name to save a bin.');};
  $('assign').onclick=()=>{const label=$('label').value.trim();if(!selected.size)return status('Select contigs first.');if(!label||label.length>200||/[\t\r\n]/.test(label)){$('label').focus?.();return status('Enter a bin name without tabs or newlines.');}ensureCuration();remember();const count=selected.size;for(const cid of selected){assignments[cid]=label;savedContigs.add(cid);}selected.clear();$('label').value='';$('hideSaved').checked=true;refreshSaved();updateBinFilters();draw();status('Saved '+count+' contigs as “'+label+'”. Hidden from the working plot.');};
  $('unassign').onclick=()=>{const members=[...selected].filter(cid=>savedContigs.has(cid));if(!members.length)return;remember();for(const cid of members){savedContigs.delete(cid);if(Object.hasOwn(originalAssignments,cid))assignments[cid]=originalAssignments[cid];else delete assignments[cid];}selected.clear();$('label').value='';refreshSaved();updateBinFilters();draw();status('Unsaved '+members.length+' contigs. They are available in the working plot again.');};$('undo').onclick=()=>{if(history.length){const previous=history.pop();assignments=Object.assign(Object.create(null),previous.assignments);savedContigs=new Set(previous.saved);selected=new Set(previous.selected);$('label').value=previous.label;$('hideSaved').checked=previous.hideSaved;refreshSaved();updateBinFilters();draw();status('Undid the last bin change.');}};
  $('clear').onclick=()=>{selected.clear();draw();};$('zoomIn').onclick=()=>zoom(.7);$('zoomOut').onclick=()=>zoom(1/.7);$('fit').onclick=()=>fit();$('fitSelected').onclick=()=>fit(true);
  $('set').onchange=()=>{$('binDetails').hidden=true;table();summary();};$('search').oninput=table;for(const id of ['x','y'])$(id).onchange=()=>{$(id+'s').value=$(id).value==='coverage'?'log1p':'lin';fit();};for(const id of ['xs','ys'])$(id).onchange=()=>fit();for(const id of ['size','power'])$(id).onchange=draw;
  $('color').onchange=()=>{updateBinFilters();filterChanged();};$('binFilter').onchange=filterChanged;$('minLength').oninput=filterChanged;for(const id of ['q','exclude'])$(id).oninput=filterChanged;
  $('resetColors').onclick=()=>{palette().reset();legendKey='';draw();};
  $('hideSaved').onchange=()=>{const visible=new Set(visiblePoints().map(p=>p.id));selected=new Set([...selected].filter(cid=>visible.has(cid)));draw();};
  $('resetFilters').onclick=()=>{$('q').value='';$('exclude').value='';$('minLength').value='0';$('binFilter').value='';$('search').value='';$('plotTitle').textContent='Contig explorer';table();fit();};
  for(const key of ['label','contigs','length','N50','GC_percent','mean_coverage','circular_contigs','completeness_percent','contamination_percent','scg_completeness_percent','scg_redundancy_percent'])$('sort_'+key).onclick=()=>{sortDirection=sortKey===key?-sortDirection:key==='label'?1:-1;sortKey=key;table();};
  $('binContigSearch').oninput=showContigs;$('closeBinDetails').onclick=()=>{$('binDetails').hidden=true;};$('showBinPlot').onclick=()=>{if(detailBin)focusBin(detailBin);};
  $('exportSaved').onclick=()=>{try{download('metahopper_saved_bins.tsv',new Blob([V2.exportText(data,savedAssignments(),baseline)],{type:'text/tab-separated-values;charset=utf-8'}));status(data.phase==='saved'?'Exported saved bins. Use the matching assembly with metahopper_export.py to recover FASTAs.':data.phase==='expanded'?'Exported saved bins for this expanded catalogue. Final FASTAs are in the backend ZIP.':'Exported '+savedContigs.size+' contigs from your saved bins for backend expansion.');}catch(e){status(e.message);}};
  $('export').onclick=()=>{try{ensureCuration();summary();download('metahopper_curated_bins.tsv',new Blob([V2.exportText(data,assignments,baseline)],{type:'text/tab-separated-values;charset=utf-8'}));status(data.phase==='expanded'?'Exported the complete expanded bin set. Final FASTAs are in the backend ZIP.':'Exported the complete bin set, including untouched candidate bins.');}catch(e){status(e.message);}};
  const localSequences=typeof V2Sequences==='undefined'?null:V2Sequences.mount({data,getAssignments:complete=>{if(complete)ensureCuration();return complete?{...assignments}:savedAssignments();},getBaseline:()=>baseline,status,download});
  if(typeof V2Graph!=='undefined')V2Graph.mount({points,getSelection:()=>[...selected].map(cid=>byId.get(cid)),savedGraph:data.assembly_graph,identity:{catalogue_sha256:data.catalogue_sha256,candidate_signature:data.candidate_signature,stage:data.stage||'final'}});
  window.addEventListener('resize',draw);if(typeof ResizeObserver!=='undefined')new ResizeObserver(draw).observe(canvas);if(typeof document.addEventListener==='function')document.addEventListener('metahopper:theme',draw);updateBinFilters();table();refreshSaved();
  if(data.reports?.phyloflash)selectTab('phyloflash');
})();
