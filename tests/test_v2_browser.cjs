// Exercise the actual V2 UI and exported handoff with synthetic contigs; no network or ML.
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const code=fs.readFileSync(path.join(__dirname,'../helper_script/_internal/metahopper_v2.js'),'utf8');
const htmlSource=fs.readFileSync(path.join(__dirname,'../helper_script/_internal/metahopper_v2_report.py'),'utf8');
const V2=require('../helper_script/_internal/metahopper_v2.js');
const data={catalogue_sha256:'catalogue',candidate_signature:'signature',backend_status:[{method:'comebin',status:'skipped',reason:'COMEbin skipped: insufficient marker seeds (seed-selector median 1; requires at least 2).'}],points:[
 {id:'contig_a',length:8,GC:40,coverage:10,coding_density:.7,taxon_genus:'Alpha'},
 {id:'contig_b',length:4,GC:60,coverage:20,coding_density:.9,taxon_genus:'Beta'}],bins:[
 {id:'set_a',set:'taxonomy_genus',label:'Alpha',members:['contig_a'],quality:{completeness_percent:90,contamination_percent:1,N50:8,num_contigs:1}},
 {id:'set_b',set:'taxonomy_genus',label:'Beta',members:['contig_b'],quality:{completeness_percent:90,contamination_percent:1,N50:8,num_contigs:1}},
 {id:'set_c',set:'metabat2_standard',label:'Binner Alpha',members:['contig_a'],quality:{}},
 {id:'set_d',set:'metabat2_standard',label:'Binner Beta',members:['contig_b'],quality:{}}]};

function boot(){
 const elements=new Map(),arcs=[],paths=[];let lastBlob,currentPath=[];
 const context=new Proxy({
   arc:(...args)=>arcs.push(args),beginPath:()=>{currentPath=[];},
   moveTo:(...args)=>currentPath.push(['M',...args]),lineTo:(...args)=>currentPath.push(['L',...args]),
   closePath:()=>currentPath.push(['Z']),stroke:()=>paths.push([...currentPath])
 },{get:(o,k)=>o[k]||(()=>{})});
 class Element {
  constructor(tag='div'){this.tag=tag;this.style={};this.children=[];this.value='';this.hidden=false;this.disabled=false;this.clientWidth=800;this.classList={add(){},remove(){}};}
  append(...nodes){this.children.push(...nodes);}
  replaceChildren(...nodes){this.children=nodes;if(this.tag==='select')this.value=nodes[0]?.value||'';}
  addEventListener(name,fn){this[name]=fn;}
  getContext(){return context;}
  getBoundingClientRect(){return {left:0,top:0};}
  setPointerCapture(){}
  setAttribute(key,value){this[key]=value;}
  click(){if(!this.disabled)this.onclick?.();}
 }
 for(const match of htmlSource.matchAll(/id="([^"]+)"/g))elements.set(match[1],new Element());
 for(const match of htmlSource.matchAll(/<select id="([^"]+)"/g))elements.set(match[1],new Element('select'));
 elements.get('power').value='1';elements.get('plotPanel').hidden=true;elements.get('data').textContent=JSON.stringify(data);
 const document={getElementById:id=>elements.get(id),createElement:tag=>new Element(tag),createTextNode:text=>({textContent:text})};
 vm.runInNewContext(code,{document,module:{exports:{}},window:{addEventListener(){}},console,Blob,TextEncoder,TextDecoder,DataView,Uint8Array,Map,Set,
   devicePixelRatio:1,innerWidth:1200,innerHeight:900,confirm:()=>true,setTimeout:fn=>fn(),URL:{createObjectURL:blob=>{lastBlob=blob;return 'blob:x';},revokeObjectURL(){}},globalThis:{}});
 const el=id=>elements.get(id),click=id=>el(id).click();
 return {el,click,arcs,paths,blob:()=>lastBlob};
}

async function exported(app){
 app.click('export');
 const blob=app.blob(),text=await blob.text(),lines=text.trimEnd().split('\n');
 assert.equal(blob.type,'text/tab-separated-values;charset=utf-8');
 assert.equal(lines[0],'# metahopper-v2-curation\t1');assert.equal(lines[2],'contig\tbin');
 return {text,...JSON.parse(lines[1].slice('# metadata\t'.length)),assignments:Object.fromEntries(lines.slice(3).map(line=>line.split('\t')))};
}
function selectFirst(app){const[x,y]=app.arcs.at(-2);app.el('canvas').onpointerdown({clientX:x,clientY:y,pointerId:1});app.el('canvas').onpointerup({clientX:x,clientY:y,pointerId:1});}

(async()=>{
 const app=boot(),{el,click,arcs,paths}=app;
 assert.equal(el('load'),undefined);assert(!htmlSource.includes('Load assignments'));assert.equal(V2.parseText,undefined);
 assert.equal(el('assign').disabled,true);assert.equal(el('unassign').disabled,true);
 assert.equal(el('backendStatus').hidden,false);assert(el('backendStatus').textContent.includes('COMEbin skipped: insufficient marker seeds'));
 assert.equal(el('rows').children.length,2);click('plotTab');assert.equal(el('plotPanel').hidden,false);

 // Reproduce the screenshot: lasso plus a name works without pressing the set-copy button.
 // Hidden dots remain in the copied baseline and in the full backend export.
 el('exclude').value='beta';el('exclude').oninput();const[x,y]=arcs.at(-1),canvas=el('canvas');
 const start=[x-20,y-15],corner=[x+20,y-15],end=[x+20,y+30];
 canvas.onpointerdown({clientX:start[0],clientY:start[1],pointerId:1});
 canvas.onpointermove({clientX:corner[0],clientY:corner[1]});
 canvas.onpointermove({clientX:end[0],clientY:end[1]});
 const preview=paths.at(-1);assert.deepEqual(preview[0],['M',...start]);assert.deepEqual(preview.at(-1),['Z'],'lasso must close back to its start while drawing');
 canvas.onpointerup({clientX:end[0],clientY:end[1]});
 assert.equal(el('selected').textContent,'1 selected');assert.equal(el('assign').disabled,false);
 el('label').value='Merged';click('assign');assert.equal(el('status').textContent,'Assigned 1 contigs to Merged.');
 let saved=await exported(app);assert.deepEqual(saved.assignments,{contig_a:'Merged',contig_b:'Beta'});assert.equal(saved.baseline,'taxonomy_genus');
 click('undo');saved=await exported(app);assert.deepEqual(saved.assignments,{contig_a:'Alpha',contig_b:'Beta'},'first assignment must undo to the complete baseline');
 click('clear');assert.equal(el('selected').textContent,'0 selected');assert.equal(el('assign').disabled,true);
 click('resetFilters');click('fit');

 assert.equal(V2.nameMatches('k141_123','Unclassified Bacteria','','UNCLASSIFIED'),false);
 assert.equal(V2.nameMatches('alpha','Beta','gamma, beta',''),true);
 assert.equal(V2.scale(-4,'sq'),-16);assert.equal(V2.scale(-8,'cbrt'),-2);
 const beforeZoom=JSON.stringify(arcs.slice(-2));click('zoomMode');canvas.wheel({deltaY:-50,clientX:400,clientY:250,preventDefault(){}});assert.notEqual(JSON.stringify(arcs.slice(-2)),beforeZoom);assert.equal(el('zoomMode')['aria-pressed'],'true');click('zoomMode');click('fit');
 el('exclude').value='beta';el('exclude').oninput();assert(el('shown').textContent.startsWith('1 of 2'));
 assert.equal((await exported(app)).assignments.contig_b,'Beta');
 el('q').value='beta';el('q').oninput();assert(el('shown').textContent.startsWith('0 of 2'));click('resetFilters');assert(el('shown').textContent.startsWith('2 of 2'));
 click('binsTab');el('rows').children[1].children[0].children[0].click();assert.equal(el('plotPanel').hidden,false);assert.equal(el('selected').textContent,'1 selected');assert(el('plotTitle').textContent.startsWith('Beta'));
 click('backToBins');el('rows').children[0].children[8].children[0].click();assert.equal(el('binDetails').hidden,false);assert.equal(el('binContigs').children[0].children[0].textContent,'contig_a');
 click('plotTab');click('clear');click('fit');
 el('x').value='bin_completeness';el('color').value='taxonomy_genus';let prior=arcs.length;el('color').onchange();assert.equal(arcs.length-prior,2);
 el('color').value='curated';prior=arcs.length;el('color').onchange();assert.equal(arcs.length,prior,'edited curation must not borrow candidate quality scores');

 const bins=boot();bins.el('rows').children[0].children[0].children[0].click();assert.equal(bins.el('assign').disabled,false);
 bins.el('label').value='From bin link';bins.click('assign');assert.deepEqual((await exported(bins)).assignments,{contig_a:'From bin link',contig_b:'Beta'});

 // First edits use the plot's displayed candidate set, even when the Bins selector differs.
 const remove=boot();remove.click('plotTab');remove.el('color').value='metabat2_standard';remove.el('color').onchange();selectFirst(remove);
 assert.equal(remove.el('unassign').disabled,false);remove.click('unassign');saved=await exported(remove);
 assert.equal(saved.baseline,'metabat2_standard');assert.deepEqual(saved.assignments,{contig_b:'Binner Beta'});
 remove.click('undo');assert.deepEqual((await exported(remove)).assignments,{contig_a:'Binner Alpha',contig_b:'Binner Beta'});

 const unchanged=boot();unchanged.el('color').value='metabat2_standard';unchanged.el('color').onchange();saved=await exported(unchanged);
 assert.equal(saved.baseline,'metabat2_standard');assert.deepEqual(saved.assignments,{contig_a:'Binner Alpha',contig_b:'Binner Beta'});
 unchanged.el('set').value='taxonomy_genus';unchanged.click('start');assert.deepEqual((await exported(unchanged)).assignments,{contig_a:'Alpha',contig_b:'Beta'});

 assert(!saved.text.includes('ACGTACGT'));assert(!saved.text.includes('GGCC'));
 assert.throws(()=>V2.exportText(data,{},'taxonomy_genus'),/No curated bins/);
 const manifest=V2.selection(data,{contig_a:'Alpha'},'taxonomy_genus');
 assert.throws(()=>V2.validateSelection({...manifest,candidate_signature:'other'},data),/different/);
 assert.throws(()=>V2.validateSelection({...manifest,assignments:{unknown:'a'}},data),/Invalid/);
 assert.throws(()=>V2.validateSelection({...manifest,assignments:{contig_a:'bad\tlabel'}},data),/Invalid/);
 assert.equal(V2.inPolygon(1,1,[[0,0],[3,0],[3,3],[0,3]]),true);assert.equal(V2.inPolygon(4,4,[[0,0],[3,0],[3,3],[0,3]]),false);
 console.log('V2 browser: direct assign/remove, complete baseline and undo, closed lasso preview, no upload, TSV export, zoom and bin focus passed');
})().catch(error=>{console.error(error);process.exitCode=1;});
