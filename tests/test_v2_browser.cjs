// Exercise the actual V2 UI and exported handoff with synthetic contigs; no network or ML.
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const code=fs.readFileSync(path.join(__dirname,'../bin/_internal/metahopper_v2.js'),'utf8');
const htmlSource=fs.readFileSync(path.join(__dirname,'../bin/_internal/metahopper_v2_report.py'),'utf8');
const V2=require('../bin/_internal/metahopper_v2.js');
const data={catalogue_sha256:'catalogue',candidate_signature:'signature',backend_status:[{method:'comebin',status:'skipped',reason:'COMEbin skipped: insufficient marker seeds (seed-selector median 1; requires at least 2).'}],points:[
 {id:'contig_a',length:8,GC:40,coverage:10,coding_density:.7,taxon_genus:'Alpha'},
 {id:'contig_b',length:4,GC:60,coverage:20,coding_density:.9,taxon_genus:'Beta'}],bins:[
 {id:'set_a',set:'taxonomy_genus',label:'Alpha',members:['contig_a'],quality:{completeness_percent:90,contamination_percent:1,N50:8,num_contigs:1}},
 {id:'set_b',set:'taxonomy_genus',label:'Beta',members:['contig_b'],quality:{completeness_percent:90,contamination_percent:1,N50:8,num_contigs:1}},
 {id:'set_c',set:'metabat2_standard',label:'Binner Alpha',members:['contig_a'],quality:{}},
 {id:'set_d',set:'metabat2_standard',label:'Binner Beta',members:['contig_b'],quality:{}}]};

function boot(input=data,animationFrames=false){
 const elements=new Map(),arcs=[],paths=[],texts=[],handlers={},windowHandlers={};let lastBlob,lastFilename,currentPath=[],currentArcs=[],currentFills=[];
 const frames=[];
 const context=new Proxy({
   arc:(...args)=>{arcs.push(args);currentArcs.push(args);},clearRect:()=>{currentArcs=[];currentFills=[];},beginPath:()=>{currentPath=[];},fill:()=>currentFills.push(context.fillStyle),
   moveTo:(...args)=>currentPath.push(['M',...args]),lineTo:(...args)=>currentPath.push(['L',...args]),
   closePath:()=>currentPath.push(['Z']),stroke:()=>paths.push([...currentPath]),
   measureText:text=>({width:text.length*7}),fillText:(...args)=>texts.push(args)
 },{get:(o,k)=>o[k]||(()=>{})});
 class Element {
  constructor(tag='div'){this.tag=tag;this.style={};this.children=[];this.value='';this.hidden=false;this.disabled=false;this.checked=false;this.clientWidth=800;this.clientHeight=540;const classes=new Set();this.classList={add:c=>classes.add(c),remove:c=>classes.delete(c),contains:c=>classes.has(c)};}
  append(...nodes){this.children.push(...nodes);}
  replaceChildren(...nodes){this.children=nodes;if(this.tag==='select')this.value=nodes[0]?.value||'';}
  addEventListener(name,fn){this[name]=fn;}
  getContext(){return context;}
  getBoundingClientRect(){return {left:0,top:0};}
  setPointerCapture(){}
  setAttribute(key,value){this[key]=value;}
  click(){if(this.tag==='a')lastFilename=this.download;if(!this.disabled)return this.onclick?.();}
 }
 for(const match of htmlSource.matchAll(/id="([^"]+)"/g))elements.set(match[1],new Element());
 for(const match of htmlSource.matchAll(/<select id="([^"]+)"/g))elements.set(match[1],new Element('select'));
 elements.get('power').value='1';elements.get('hideSaved').checked=true;elements.get('plotPanel').hidden=true;elements.get('data').textContent=JSON.stringify(input);
 const document={body:new Element(),addEventListener:(name,fn)=>{handlers[name]=fn;},getElementById:id=>elements.get(id),createElement:tag=>new Element(tag),createTextNode:text=>({textContent:text})};
 vm.runInNewContext(code,{document,module:{exports:{}},window:{addEventListener:(name,fn)=>{windowHandlers[name]=fn;}},console,Blob,TextEncoder,TextDecoder,DataView,Uint8Array,Map,Set,
   devicePixelRatio:1,innerWidth:1200,innerHeight:900,confirm:()=>true,setTimeout:fn=>fn(),requestAnimationFrame:animationFrames?fn=>frames.push(fn):undefined,URL:{createObjectURL:blob=>{lastBlob=blob;return 'blob:x';},revokeObjectURL(){}},globalThis:{}});
 const el=id=>elements.get(id),click=id=>el(id).click();
 return {el,click,arcs,paths,texts,handlers,windowHandlers,document,currentArcs:()=>currentArcs,currentFills:()=>currentFills,filename:()=>lastFilename,blob:()=>lastBlob,frames,flush:()=>{for(const fn of frames.splice(0))fn();}};
}

async function exported(app,button='export'){
 app.click(button);
 const blob=app.blob(),text=await blob.text(),lines=text.trimEnd().split('\n');
 assert.equal(blob.type,'text/tab-separated-values;charset=utf-8');
 assert.equal(lines[0],'# metahopper-v2-curation\t1');assert.equal(lines[2],'contig\tbin');
 return {text,...JSON.parse(lines[1].slice('# metadata\t'.length)),assignments:Object.fromEntries(lines.slice(3).map(line=>line.split('\t')))};
}
function selectFirst(app){const[x,y]=app.currentArcs()[0];app.el('canvas').onpointerdown({clientX:x,clientY:y,pointerId:1});app.el('canvas').onpointerup({clientX:x,clientY:y,pointerId:1});}

(async()=>{
 const names=['Candidatus_Karelsulcia','Candidatus_Vidania','Curtobacterium','Sodalis','Sphingomonas','Unclassified','unclassified_Bacteria','unclassified_Eukaryota','unclassified_Viruses'];
 const palette=new V2.ColorPalette().ensure(names),originalColors=Object.fromEntries(names.map(n=>[n,palette.get(n)]));
 assert.equal(new Set(Object.values(originalColors)).size,names.length,'screenshot bins must receive distinct colours');
 const rgb=c=>[1,3,5].map(i=>parseInt(c.slice(i,i+2),16));
 for(let i=0;i<names.length;i++)for(let j=0;j<i;j++)assert(Math.hypot(...rgb(originalColors[names[i]]).map((v,k)=>v-rgb(originalColors[names[j]])[k]))>60,'screenshot colours must be visibly separated');
 assert.deepEqual(Object.fromEntries(names.map(n=>[n,new V2.ColorPalette().ensure([...names].reverse()).get(n)])),originalColors,'allocation is independent of input ordering');
 palette.ensure(['New bin']);for(const n of names)assert.equal(palette.get(n),originalColors[n],'new labels do not recolour existing bins');
 palette.set('Sodalis','#123456');assert.equal(palette.get('Sodalis'),'#123456');palette.reset();palette.ensure(names);assert.equal(palette.get('Sodalis'),originalColors.Sodalis);
 assert.throws(()=>palette.set('Sodalis','red'),/valid/);
 const manyNames=Array.from({length:150},(_,i)=>'Bin '+i),manyColors=new V2.ColorPalette().ensure(manyNames);
 assert.equal(new Set(manyNames.map(n=>manyColors.get(n))).size,manyNames.length,'large bin sets must not recycle identical colours');
 const colorData={...data,points:names.map((name,i)=>({id:'color'+i,length:1000+i,GC:40+i,coverage:10+i})),bins:names.map((label,i)=>({id:'bin'+i,label,set:'taxonomy_genus',members:['color'+i],quality:{}}))};
 const colored=boot(colorData);colored.click('plotTab');
 const legend=()=>Object.fromEntries(colored.el('legend').children.map(item=>[item.children[1].textContent,item.children[0].value]));
 assert.deepEqual(legend(),originalColors);assert.deepEqual(colored.currentFills(),colorData.points.map((p,i)=>originalColors[names[i]]));
 colored.el('q').value='Sodalis';colored.el('q').oninput();assert.equal(legend().Sodalis,originalColors.Sodalis);
 const swatch=colored.el('legend').children[0].children[0];swatch.value='#123456';swatch.oninput();assert.equal(colored.currentFills()[0],'#123456');
 colored.el('q').value='';colored.el('q').oninput();assert.equal(legend().Sodalis,'#123456');
 colored.click('resetColors');assert.deepEqual(legend(),originalColors);
 const expanded=boot({...data,phase:'expanded',sets:['curated_final'],bins:[{id:'curated_0001',set:'curated_final',label:'My symbiont',assembly_mode:'bold',members:['contig_a','contig_b'],quality:{num_contigs:2,total_length_bp:12,N50:8,completeness_percent:20,contamination_percent:15},original_quality:{num_contigs:3,total_length_bp:60,N50:30,completeness_percent:96,contamination_percent:1}}]});
 assert.equal(expanded.el('set').children[0].textContent,'Expanded bins');
 assert.equal(expanded.el('rows').children.length,1);
 assert.equal(expanded.el('rows').children[0].children[0].children[0].textContent,'My symbiont');
 assert.equal(expanded.el('rows').children[0].children[0].children[1].textContent,'Unicycler bold');
 assert.equal(expanded.el('expansionComparison').hidden,false);
 const comparison=expanded.el('comparisonRows').children;
 assert.equal(comparison.length,2);assert.equal(comparison[0].children[1].textContent,'Original');
 assert.equal(comparison[0].children[5].textContent,'96');assert.equal(comparison[1].children[5].textContent,'20');
 assert.equal(comparison[1].children[6].textContent,'15');
 expanded.click('plotTab');assert.equal(expanded.currentArcs().length,2,'only expanded contigs are plotted');
 assert.deepEqual((await exported(expanded)).assignments,{contig_a:'My symbiont',contig_b:'My symbiont'});
 const stats=V2.binStats([{length:100,GC:40,coverage:0,circular:true},{length:300,GC:60,coverage:20,circular:false},{length:200,GC:50}]);
 assert.equal(stats.mean_coverage,15,'bin coverage is length weighted and includes real zero depth');
 assert.equal(stats.coverage_fraction,2/3);assert.equal(stats.circular_contigs,1);assert.equal(stats.circularity_assessed,2);
 assert.equal(V2.binStats([{length:200}]).circular_contigs,null,'missing circularity is unknown, not zero');
 const noCoverage=boot({...data,sets:[],bins:[],points:data.points.map(({coverage,...point})=>point)});
 assert.equal(noCoverage.el('y').value,'coding_density');
 assert.equal(noCoverage.el('ys').value,'lin');
 noCoverage.click('plotTab');assert.equal(noCoverage.currentArcs().length,2);
 const noCoding=boot({...data,sets:[],bins:[],points:data.points.map(({coverage,coding_density,...point})=>point)});
 assert.equal(noCoding.el('y').value,'length');
 noCoding.click('plotTab');assert.equal(noCoding.currentArcs().length,2);
 const unbinned=boot({...data,bins:[],sets:[],backend_status:[]});
 assert.equal(unbinned.el('rows').children.length,0);
 assert.equal(unbinned.el('set').children[0].textContent,'Unbinned contigs');
 unbinned.click('plotTab');assert.equal(unbinned.currentArcs().length,2);
 selectFirst(unbinned);unbinned.el('label').value='Manual';unbinned.click('assign');
 assert.deepEqual((await exported(unbinned,'exportSaved')).assignments,{contig_a:'Manual'});
 assert.deepEqual((await exported(unbinned)).assignments,{contig_a:'Manual'});
 const app=boot(),{el,click,arcs,paths}=app;
 assert.equal(el('load'),undefined);assert(!htmlSource.includes('Load assignments'));assert.equal(V2.parseText,undefined);
 assert.equal(el('assign').disabled,true);assert.equal(el('unassign').disabled,true);
 assert.equal(el('exportSaved').disabled,true);assert.equal(el('label').value,'');assert.equal(el('savedSummary').textContent,'No bins saved yet.');
 assert.equal(el('backendStatus').hidden,false);assert(el('backendStatus').textContent.includes('COMEbin skipped: insufficient marker seeds'));
 assert.equal(el('rows').children.length,2);click('plotTab');assert.equal(el('plotPanel').hidden,false);
 assert.equal(el('power').value,'0');assert(app.currentArcs().every(arc=>arc[2]===3),'uniform dots are the initial size');
 assert.equal(el('ys').value,'log1p');

 // Reproduce the screenshot: lasso plus a name works without pressing the set-copy button.
 // Hidden dots remain in the copied baseline and in the full backend export.
 el('exclude').value='beta';el('exclude').oninput();const[x,y]=arcs.at(-1),canvas=el('canvas');
 const start=[x-20,y-15],corner=[x+20,y-15],end=[x+20,y+30];
 canvas.onpointerdown({clientX:start[0],clientY:start[1],pointerId:1});
 canvas.onpointermove({clientX:corner[0],clientY:corner[1]});
 canvas.onpointermove({clientX:end[0],clientY:end[1]});
 const preview=paths.at(-1);assert.deepEqual(preview[0],['M',...start]);assert.deepEqual(preview.at(-1),['Z'],'lasso must close back to its start while drawing');
 canvas.onpointerup({clientX:end[0],clientY:end[1]});
 assert.equal(el('selected').textContent,'1 selected');assert.equal(el('selectionSize').textContent,'8 bp');assert.equal(el('assign').disabled,false);
 el('label').value='Merged';click('assign');assert(el('status').textContent.includes('Saved 1 contigs as “Merged”'));
 assert.equal(el('label').value,'');assert.equal(el('selected').textContent,'0 selected');assert.equal(el('selectionSize').textContent,'0 bp');assert.equal(el('assign').disabled,true);assert.equal(el('plotTitle').textContent,'Contig explorer');
 assert(el('shown').textContent.startsWith('0 of 2'));assert(el('shown').textContent.includes('1 saved contigs hidden'));
 assert.equal(el('savedBins').children[0].children[0].textContent,'Merged');
 assert.deepEqual((await exported(app,'exportSaved')).assignments,{contig_a:'Merged'});assert.equal(app.filename(),'metahopper_saved_bins.tsv');
 let saved=await exported(app);assert.deepEqual(saved.assignments,{contig_a:'Merged',contig_b:'Beta'});assert.equal(saved.baseline,'taxonomy_genus');
 click('undo');saved=await exported(app);assert.deepEqual(saved.assignments,{contig_a:'Alpha',contig_b:'Beta'},'first assignment must undo to the complete baseline');
 assert(el('shown').textContent.startsWith('1 of 2'));assert.equal(el('savedSummary').textContent,'No bins saved yet.');assert.equal(el('selected').textContent,'1 selected');
 click('clear');assert.equal(el('selected').textContent,'0 selected');assert.equal(el('assign').disabled,true);
 click('resetFilters');click('fit');

 // Missing candidate membership must match the name shown for gray dots.
 const unassigned=boot({...data,points:[...data.points,{id:'unbinned',length:6,GC:45,coverage:1,coding_density:.6}]});
 unassigned.click('plotTab');unassigned.el('color').value='metabat2_standard';unassigned.el('color').onchange();
 unassigned.el('exclude').value='Unass';unassigned.el('exclude').oninput();assert(unassigned.el('shown').textContent.startsWith('2 of 3'));
 assert(!unassigned.el('legend').children.some(n=>n.children.some(c=>c.textContent==='Unassigned')));
 assert.deepEqual((await exported(unassigned)).assignments,{contig_a:'Binner Alpha',contig_b:'Binner Beta'});
 unassigned.el('exclude').value='';unassigned.el('q').value='UNASSIGNED';unassigned.el('q').oninput();assert(unassigned.el('shown').textContent.startsWith('1 of 3'));
 assert.equal(V2.nameMatches('unbinned',undefined,'','Unass'),false);
 // Cubed coverage must be able to remove low-depth dots from rendering/hit tests.
 const sized=boot({...data,points:data.points.map((p,i)=>({...p,coverage:i?1000:10}))});sized.click('plotTab');
 sized.el('size').value='coverage';sized.el('power').value='3';sized.el('power').onchange();assert.equal(sized.currentArcs().length,1);
 assert(sized.el('shown').textContent.includes('1 too small to draw'));
 sized.el('power').value='0';sized.el('power').onchange();assert.equal(sized.currentArcs().length,2);
 selectFirst(sized);sized.el('power').value='3';sized.el('power').onchange();assert.equal(sized.currentArcs().length,2,'selected low-coverage dots remain inspectable');
 assert.equal(sized.el('showGraph').disabled,false);
 assert(V2.pointRadius(10,1000,3)<.000012);
 assert.equal(V2.pointRadius(0,1000,3),0);assert.equal(V2.pointRadius(undefined,1000,3),0);assert.equal(V2.pointRadius(undefined,1000,0),3);
 assert.equal(V2.pointRadius(.8,.8,1),11);
 assert.equal(V2.nameMatches('k141_123','Unclassified Bacteria','','UNCLASSIFIED'),false);
 assert.equal(V2.nameMatches('alpha','Beta','gamma, beta',''),true);
 assert.equal(V2.scale(-4,'sq'),-16);assert.equal(V2.scale(-8,'cbrt'),-2);
 for(const mode of ['lin','cbrt','sqrt','sq','cube','log'])for(const raw of [-2214.9131,-8,0,.0002,1,8,2214.9131]){
   const scaled=V2.scale(raw,mode);
   if(mode==='log'&&raw<=0){assert(Number.isNaN(scaled));continue;}
   assert(Math.abs(V2.inverseScale(scaled,mode)-raw)<Math.max(1,Math.abs(raw))*1e-10,mode+' must round trip raw units');
 }
 assert.equal(V2.formatTick(0),'0');assert.equal(V2.formatTick(1e10),'1e10');assert.equal(V2.formatTick(1e-8),'1e-8');
 const savedView=boot({...data,phase:'saved',points:data.points.map((p,i)=>({...p,'4PC1':i,'4PC2':i*2}))});
 assert.equal(savedView.el('x').value,'4PC1');assert.equal(savedView.el('y').value,'4PC2');
 savedView.click('plotTab');selectFirst(savedView);savedView.el('label').value='Saved legacy bin';savedView.click('assign');savedView.click('exportSaved');
 assert(savedView.el('status').textContent.includes('metahopper_export.py'));assert(!savedView.el('status').textContent.includes('for backend expansion'));
 const beforeZoom=JSON.stringify(arcs.slice(-2));click('zoomMode');canvas.wheel({deltaY:-50,clientX:400,clientY:250,preventDefault(){}});assert.notEqual(JSON.stringify(arcs.slice(-2)),beforeZoom);assert.equal(el('zoomMode')['aria-pressed'],'true');click('zoomMode');click('fit');
 el('exclude').value='beta';el('exclude').oninput();assert(el('shown').textContent.startsWith('1 of 2'));
 assert.equal((await exported(app)).assignments.contig_b,'Beta');
 el('q').value='beta';el('q').oninput();assert(el('shown').textContent.startsWith('0 of 2'));click('resetFilters');assert(el('shown').textContent.startsWith('2 of 2'));
 click('binsTab');el('rows').children[1].children[0].children[0].click();assert.equal(el('plotPanel').hidden,false);assert.equal(el('selected').textContent,'1 selected');assert.equal(el('plotTitle').textContent,'Contig explorer · 1 selected');assert(el('status').textContent.includes('from Beta'));
 click('backToBins');el('rows').children[0].children.at(-1).children[0].click();assert.equal(el('binDetails').hidden,false);assert.equal(el('binContigs').children[0].children[0].textContent,'contig_a');
 click('plotTab');click('clear');click('fit');
 el('x').value='bin_completeness';el('color').value='taxonomy_genus';let prior=arcs.length;el('color').onchange();assert.equal(arcs.length-prior,2);
 el('color').value='curated';prior=arcs.length;el('color').onchange();assert.equal(arcs.length,prior,'edited curation must not borrow candidate quality scores');

 const bins=boot();bins.el('rows').children[0].children[0].children[0].click();assert.equal(bins.el('assign').disabled,false);
 assert.equal(bins.el('label').value,'','opening a candidate must not silently choose its name as the destination');
 bins.el('label').value='From bin link';bins.click('assign');assert.deepEqual((await exported(bins)).assignments,{contig_a:'From bin link',contig_b:'Beta'});
 assert.deepEqual((await exported(bins,'exportSaved')).assignments,{contig_a:'From bin link'});assert(bins.el('shown').textContent.startsWith('1 of 2'));

 // Saving an unchanged candidate name is still an explicit save and hides it.
 const same=boot({...data,scg:{total_markers:4},points:data.points.map((p,i)=>({...p,scg:i?{A:1,B:1}:{A:1}}))});same.click('plotTab');selectFirst(same);const remaining=same.currentArcs()[1].slice(0,2);same.el('label').value='Alpha';same.click('assign');
 assert(same.el('savedBins').children[0].children[1].textContent.includes('25.0% complete · 0.0% redundant'));
 assert.deepEqual(same.currentArcs()[0].slice(0,2),remaining,'saving must preserve the working view');
 assert.deepEqual((await exported(same,'exportSaved')).assignments,{contig_a:'Alpha'});
 assert.deepEqual((await exported(same)).assignments,{contig_a:'Alpha',contig_b:'Beta'});
 same.el('hideSaved').checked=false;same.el('hideSaved').onchange();assert.equal(same.currentArcs().length,2);
 same.el('hideSaved').checked=true;same.el('hideSaved').onchange();assert.equal(same.currentArcs().length,1);
 selectFirst(same);same.el('label').value='Alpha';same.click('assign');assert.equal(same.currentArcs().length,0);
 assert.equal(same.el('savedBins').children.length,1);assert.deepEqual((await exported(same,'exportSaved')).assignments,{contig_a:'Alpha',contig_b:'Alpha'});
 assert(same.el('savedBins').children[0].children[1].textContent.includes('50.0% complete · 25.0% redundant'));
 same.click('undo');assert.equal(same.currentArcs().length,1);assert.deepEqual((await exported(same,'exportSaved')).assignments,{contig_a:'Alpha'});
 assert(same.el('savedBins').children[0].children[1].textContent.includes('25.0% complete · 0.0% redundant'),'undo recalculates markers from restored membership');

 // Unsave restores the initial candidate assignment and returns the contigs.
 const remove=boot();remove.click('plotTab');remove.el('color').value='metabat2_standard';remove.el('color').onchange();selectFirst(remove);
 assert.equal(remove.el('unassign').disabled,true);remove.el('label').value='Saved Alpha';remove.click('assign');saved=await exported(remove,'exportSaved');
 assert.equal(saved.baseline,'metabat2_standard');assert.deepEqual(saved.assignments,{contig_a:'Saved Alpha'});
 remove.el('savedBins').children[0].children[0].click();assert.equal(remove.el('hideSaved').checked,false);assert.equal(remove.el('label').value,'Saved Alpha');
 assert.equal(remove.el('unassign').disabled,false);remove.click('unassign');assert.equal(remove.el('exportSaved').disabled,true);
 assert.deepEqual((await exported(remove)).assignments,{contig_a:'Binner Alpha',contig_b:'Binner Beta'});
 remove.click('undo');assert.deepEqual((await exported(remove,'exportSaved')).assignments,{contig_a:'Saved Alpha'});

 const unchanged=boot();unchanged.el('color').value='metabat2_standard';unchanged.el('color').onchange();saved=await exported(unchanged);
 assert.equal(saved.baseline,'metabat2_standard');assert.deepEqual(saved.assignments,{contig_a:'Binner Alpha',contig_b:'Binner Beta'});
 unchanged.el('set').value='taxonomy_genus';unchanged.click('start');assert.deepEqual((await exported(unchanged)).assignments,{contig_a:'Alpha',contig_b:'Beta'});

 // Maximization supports native fullscreen and a CSS fallback, keeping data and controls.
 const full=boot();full.click('plotTab');const panel=full.el('plotPanel');
 panel.requestFullscreen=async()=>{full.document.fullscreenElement=panel;full.handlers.fullscreenchange();};
 full.document.exitFullscreen=async()=>{full.document.fullscreenElement=null;full.handlers.fullscreenchange();};
 full.el('canvas').clientHeight=720;await full.click('fullscreen');assert.equal(full.el('fullscreen')['aria-pressed'],'true');
 assert(panel.classList.contains('maximized'));assert.equal(full.document.body.style.overflow,'hidden');assert.equal(full.el('canvas').height,720);
 assert.equal(typeof full.el('canvas').wheel,'function');assert.equal(typeof full.el('canvas').onpointerdown,'function');
 full.handlers.keydown({key:'Escape'});assert.equal(full.el('fullscreen')['aria-pressed'],'false');assert.equal(full.document.body.style.overflow,'');
 panel.requestFullscreen=async()=>{throw Error('unsupported');};await full.click('fullscreen');assert(panel.classList.contains('maximized'));
 full.el('canvas').clientHeight=650;full.windowHandlers.resize();assert.equal(full.el('canvas').height,650);
 selectFirst(full);full.el('label').value='Fullscreen bin';full.click('assign');assert.deepEqual((await exported(full,'exportSaved')).assignments,{contig_a:'Fullscreen bin'});
 full.click('backToBins');assert.equal(panel.hidden,true);assert(!panel.classList.contains('maximized'));assert.equal(full.document.body.style.overflow,'');

 // The reported billion-scale coverage was ~2,215 cubed. Tick labels must stay
 // in original depth units for every transform, while signed PCA keeps negatives.
 const coverageData={...data,points:data.points.map((p,i)=>({...p,coverage:i?2214.9131:1.4973,kmer_4_pca1:i?8:-8}))};
 const sourceValues=JSON.stringify(coverageData.points),scales=boot(coverageData);scales.click('plotTab');
 for(const id of ['xs','ys']){
   const choices=scales.el(id).children.flatMap(node=>node.tag==='optgroup'?node.children:[node]);
   assert.deepEqual(choices.map(node=>node.value),['log1p','log','cbrt','sqrt','lin','sq','cube']);
   assert.deepEqual(scales.el(id).children.filter(node=>node.tag==='optgroup').map(node=>node.label),['Compress large values','Expand large values']);
   assert.equal(scales.el(id).value,id==='ys'?'log1p':'lin');
 }
 for(const mode of ['lin','cbrt','sqrt','sq','cube','log']){
   scales.el('ys').value=mode;scales.texts.length=0;scales.el('ys').onchange();
   const titles=scales.texts.slice(0,2).map(item=>item[0]);
   assert(titles[1].startsWith('Coverage (×)'));if(mode!=='lin')assert(titles[1].includes('scale'));
   const ticks=scales.texts.slice(2).filter((_,i)=>i%2===1).map(item=>Number(item[0].replace(/,/g,'')));
   assert.equal(ticks.length,5);assert(ticks.every(value=>Number.isFinite(value)&&value>=0&&value<5000),mode+' must display raw coverage, without negative padding');
 }
 scales.el('x').value='kmer_4_pca1';
 for(const mode of ['lin','cbrt','sqrt','sq','cube']){
   scales.el('xs').value=mode;scales.texts.length=0;scales.el('xs').onchange();
   const ticks=scales.texts.slice(2).filter((_,i)=>i%2===0).map(item=>Number(item[0].replace(/,/g,'')));
   assert(ticks[0]<0&&ticks.at(-1)>0,mode+' must keep signed PCA coordinates');
 }
 assert.equal(JSON.stringify(coverageData.points),sourceValues,'display scaling must not change coverage or other saved values');
 const zero=boot({...data,points:data.points.map((p,i)=>({...p,coverage:i?100000:0}))});zero.click('plotTab');
 assert.equal(zero.el('ys').value,'log1p');assert.equal(zero.currentArcs().length,2,'zero coverage stays visible on the default log scale');
 for(const value of [0,.00001,1,100,100000])assert(Math.abs(V2.inverseScale(V2.scale(value,'log1p'),'log1p')-value)<Math.max(1,value)*1e-10);
 // Vary tick widths through repeated zooms; a point under the cursor must stay there.
 const stable=boot({...data,points:data.points.map((p,i)=>({...p,coverage:i?9999:1}))});stable.click('plotTab');stable.click('zoomMode');
 const anchor=stable.currentArcs()[1].slice(0,2);
 for(let i=0;i<20;i++){stable.el('canvas').wheel({deltaY:-12,clientX:anchor[0],clientY:anchor[1],preventDefault(){}});const point=stable.currentArcs().at(-1);assert(Math.abs(point[0]-anchor[0])<1e-7&&Math.abs(point[1]-anchor[1])<1e-7,'zoom must keep the cursor anchored despite changing labels');}
 const batched=boot(coverageData,true);batched.click('plotTab');batched.click('zoomMode');const before=batched.arcs.length,cursor=batched.currentArcs()[1].slice(0,2);
 for(let i=0;i<10;i++)batched.el('canvas').wheel({deltaY:-1,deltaMode:1,clientX:cursor[0],clientY:cursor[1],preventDefault(){}});
 assert.equal(batched.frames.length,1,'a burst of wheel events schedules one redraw');assert.equal(batched.arcs.length,before);
 batched.flush();assert(batched.arcs.length>before);assert(Math.abs(batched.currentArcs().at(-1)[0]-cursor[0])<1e-7);

 assert(!saved.text.includes('ACGTACGT'));assert(!saved.text.includes('GGCC'));
 assert.throws(()=>V2.exportText(data,{},'taxonomy_genus'),/No curated bins/);
 const manifest=V2.selection(data,{contig_a:'Alpha'},'taxonomy_genus');
 assert.throws(()=>V2.validateSelection({...manifest,candidate_signature:'other'},data),/different/);
 assert.throws(()=>V2.validateSelection({...manifest,assignments:{unknown:'a'}},data),/Invalid/);
 assert.throws(()=>V2.validateSelection({...manifest,assignments:{contig_a:'bad\tlabel'}},data),/Invalid/);
 assert.equal(V2.inPolygon(1,1,[[0,0],[3,0],[3,3],[0,3]]),true);assert.equal(V2.inPolygon(4,4,[[0,0],[3,0],[3,3],[0,3]]),false);
 console.log('V2 browser: saved-bin visibility and exports, undo, fullscreen, lasso, zoom and raw-unit axes passed');
})().catch(error=>{console.error(error);process.exitCode=1;});
