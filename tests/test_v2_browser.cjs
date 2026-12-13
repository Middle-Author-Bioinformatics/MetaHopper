// Exercise the actual V2 export and UI code with synthetic contigs; no network or ML.
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const code=fs.readFileSync(require('node:path').join(__dirname,'../helper_script/_internal/metahopper_v2.js'),'utf8');
const V2=require('../helper_script/_internal/metahopper_v2.js');
const data={catalogue_sha256:'catalogue',candidate_signature:'signature',backend_status:[{method:'comebin',status:'skipped',reason:'COMEbin skipped: insufficient marker seeds (seed-selector median 1; requires at least 2).'}],points:[
 {id:'contig_a',length:8,GC:40,coverage:10,coding_density:.7,taxon_genus:'Alpha'},
 {id:'contig_b',length:4,GC:60,coverage:20,coding_density:.9,taxon_genus:'Beta'}],bins:[
 {id:'set_a',set:'taxonomy_genus',label:'Alpha',members:['contig_a'],quality:{completeness_percent:90,contamination_percent:1,N50:8,num_contigs:1}},
 {id:'set_b',set:'taxonomy_genus',label:'Beta',members:['contig_b'],quality:{completeness_percent:90,contamination_percent:1,N50:8,num_contigs:1}}]};
const elements=new Map(),arcs=[];let lastBlob;
class Element {
 constructor(tag='div'){this.tag=tag;this.style={};this.children=[];this.value='';this.hidden=false;this.checked=false;this.files=[];this.disabled=false;this.clientWidth=800;this.classList={add(){},remove(){}};}
 append(...nodes){this.children.push(...nodes);}
 replaceChildren(...nodes){this.children=nodes;if(this.tag==='select')this.value=nodes[0]?.value||'';}
 addEventListener(name,fn){this[name]=fn;}
 getContext(){return new Proxy({arc:(...args)=>arcs.push(args)}, {get:(o,k)=>o[k]||(()=>{})});}
 getBoundingClientRect(){return {left:0,top:0};}
 setPointerCapture(){}
 setAttribute(key,value){this[key]=value;}
 click(){this.onclick?.();}
}
const htmlSource=fs.readFileSync(require('node:path').join(__dirname,'../helper_script/_internal/metahopper_v2_report.py'),'utf8');
for(const match of htmlSource.matchAll(/id="([^"]+)"/g))elements.set(match[1],new Element());
for(const match of htmlSource.matchAll(/<select id="([^"]+)"/g))elements.set(match[1],new Element('select'));
elements.get('power').value='1';elements.get('plotPanel').hidden=true;elements.get('data').textContent=JSON.stringify(data);
const document={getElementById:id=>elements.get(id),createElement:tag=>new Element(tag),createTextNode:text=>({textContent:text})};
vm.runInNewContext(code,{document,module:{exports:{}},window:{addEventListener(){}},console,Blob,TextEncoder,TextDecoder,DataView,Uint8Array,Map,Set,
  devicePixelRatio:1,innerWidth:1200,innerHeight:900,confirm:()=>true,setTimeout:fn=>fn(),URL:{createObjectURL:blob=>{lastBlob=blob;return 'blob:x';},revokeObjectURL(){}},globalThis:{}});
const el=id=>elements.get(id),click=id=>el(id).onclick();
(async()=>{
 assert.equal(el('backendStatus').hidden,false);assert(el('backendStatus').textContent.includes('COMEbin skipped: insufficient marker seeds'));
 assert.equal(el('rows').children.length,2);el('rows').children[0].children[0].children[0].onclick();assert.equal(el('selected').textContent,'1 selected');click('clear');click('start');assert(el('curatedSummary').textContent.includes('2 bins'));click('fit');
 click('plotTab');assert.equal(el('plotPanel').hidden,false);assert(arcs.length>=2);
 assert(V2.nameMatches('k141_123','Unclassified Bacteria','','UNCLASSIFIED')===false);
 assert(V2.nameMatches('alpha','Beta','gamma, beta','')===true);
 assert.equal(V2.scale(-4,'sq'),-16);assert.equal(V2.scale(-8,'cbrt'),-2);
 const beforeZoom=JSON.stringify(arcs.slice(-2));click('zoomMode');el('canvas').wheel({deltaY:-50,clientX:400,clientY:250,preventDefault(){}});assert.notEqual(JSON.stringify(arcs.slice(-2)),beforeZoom);assert.equal(el('zoomMode')['aria-pressed'],'true');click('zoomMode');click('fit');
 const [x,y]=arcs[arcs.length-2];el('canvas').onpointerdown({clientX:x,clientY:y,pointerId:1});el('canvas').onpointerup({clientX:x,clientY:y,pointerId:1});assert.equal(el('selected').textContent,'1 selected');
 el('label').value='Merged';click('assign');click('export');let saved=V2.parseText(await lastBlob.text());assert.equal(saved.assignments.contig_a,'Merged');assert.equal(saved.assignments.contig_b,'Beta');
 click('clear');assert.equal(el('selected').textContent,'0 selected');click('undo');click('export');saved=V2.parseText(await lastBlob.text());assert.equal(saved.assignments.contig_a,'Alpha');
 click('export');assert(el('status').textContent.startsWith('Exported'));
 const text=await lastBlob.text(),manifest=V2.parseText(text);
 assert(text.startsWith('# metahopper-v2-curation\t1\n'));assert(text.includes('contig\tbin\n'));
 assert.deepEqual({...manifest.assignments},{contig_a:'Alpha',contig_b:'Beta'});
 el('exclude').value='beta';el('exclude').oninput();assert(el('shown').textContent.startsWith('1 of 2'));
 click('export');assert.equal(V2.parseText(await lastBlob.text()).assignments.contig_b,'Beta','filtering must preserve curated assignments');
 el('q').value='beta';el('q').oninput();assert(el('shown').textContent.startsWith('0 of 2'));
 click('resetFilters');assert(el('shown').textContent.startsWith('2 of 2'));
 click('binsTab');el('rows').children[1].children[0].children[0].onclick();assert.equal(el('plotPanel').hidden,false);assert.equal(el('selected').textContent,'1 selected');assert(el('plotTitle').textContent.startsWith('Beta'));
 click('backToBins');el('rows').children[0].children[8].children[0].onclick();assert.equal(el('binDetails').hidden,false);assert.equal(el('binContigs').children[0].children[0].textContent,'contig_a');
 click('plotTab');click('clear');click('fit');
 assert.equal(manifest.baseline,'taxonomy_genus');assert.equal(lastBlob.type,'text/tab-separated-values;charset=utf-8');
 assert(!text.includes('ACGTACGT'));assert(!text.includes('GGCC'));
 assert.deepEqual(V2.parseText(text.replace(/\n/g,'\r\n')).assignments,manifest.assignments);
 assert.throws(()=>V2.parseText(text+'contig_a\tAlpha\n'),/duplicate/);
 assert.throws(()=>V2.exportText(data,{},'taxonomy_genus'),/No curated bins/);
 assert.throws(()=>V2.validateSelection({...manifest,candidate_signature:'other'},data),/different/);
 assert.throws(()=>V2.validateSelection({...manifest,assignments:{unknown:'a'}},data),/Invalid/);
 assert.throws(()=>V2.validateSelection({...manifest,assignments:{contig_a:'bad\tlabel'}},data),/Invalid/);
 assert.equal(V2.inPolygon(1,1,[[0,0],[3,0],[3,3],[0,3]]),true);assert.equal(V2.inPolygon(4,4,[[0,0],[3,0],[3,3],[0,3]]),false);
 el('x').value='bin_completeness';el('color').value='taxonomy_genus';let prior=arcs.length;el('color').onchange();assert.equal(arcs.length-prior,2);
 el('color').value='curated';prior=arcs.length;el('color').onchange();assert.equal(arcs.length,prior,'edited curation must not borrow candidate quality scores');
 el('load').files=[new Blob([text])];await el('load').onchange();assert.equal(el('status').textContent,'Curation restored.');
 el('load').files=[new Blob([JSON.stringify({...manifest,candidate_signature:'wrong'})])];await el('load').onchange();assert(el('status').textContent.includes('different'));
 console.log('V2 browser: standalone curation, full-set TSV export/load, undo and quality-axis checks passed');
})().catch(error=>{console.error(error);process.exitCode=1;});
