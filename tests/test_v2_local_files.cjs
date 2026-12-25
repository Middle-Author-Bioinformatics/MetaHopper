// Exercise UI handlers and the actual generated worker programs with local Files.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),{File}=require('node:buffer'),{webcrypto,createHash}=require('node:crypto');
const root=path.join(__dirname,'../bin/_internal'),html=fs.readFileSync(path.join(root,'metahopper_v2_report.py'),'utf8');
const hash=s=>createHash('sha256').update(s).digest('hex'),seqs={a:'ACGTT',bridge:'TTACC',b:'CCGGG'};
const data={phase:'candidate',catalogue_sha256:'catalogue',candidate_signature:'signature',sets:['taxonomy_genus'],points:Object.entries(seqs).map(([id,s],i)=>({id,length:s.length,sequence_sha256:hash(s),coverage:[10,4,1000][i],GC:40+i*10,coding_density:.5+i*.1})),bins:[{id:'alpha',set:'taxonomy_genus',label:'Alpha',members:['a','b'],quality:{}},{id:'beta',set:'taxonomy_genus',label:'Beta',members:['bridge'],quality:{}}]};
const primaryGraph={name:'megahit/assembly.gfa',source_sha256:hash('native saved GFA'),mapped_contigs:['a','b'],gfa:'S\traw_a\t*\tLN:i:5\nS\tbridge\t*\tLN:i:5\nS\traw_b\t*\tLN:i:5\nL\traw_a\t+\tbridge\t+\t2M\nL\tbridge\t+\traw_b\t+\t2M\nP\ta\traw_a+\t*\nP\tb\traw_b+\t*\n'};
const alternateGraph={name:'reassembly/genus/Beta/assembly.gfa',source_sha256:hash('SPAdes Beta graph'),mapped_contigs:['bridge'],gfa:'S\t1\t*\tLN:i:5\nP\tbridge\t1+\t*\n'};
data.assembly_graph={graphs:[primaryGraph,alternateGraph]};
data.scg={total_markers:3};for(const p of data.points)p.scg=p.id==='a'?{M1:2}:p.id==='b'?{M2:1}:{M3:1};
data.reports={phyloflash:'<!doctype html><svg><text>Native phyloFlash report</text></svg>',kraken2:'<!doctype html><h1>Kraken2 profile</h1>'};
const elements=new Map(),blobs=new Map(),downloads=[],errors=[];let serial=0,arcs=[];
class Element {
 constructor(tag='div'){this.tag=tag;this.children=[];this.style={};this.value='';this.checked=false;this.hidden=false;this.disabled=false;this.clientWidth=800;this.clientHeight=540;this.attributes={};const classes=new Set();this.classList={add:c=>classes.add(c),remove:c=>classes.delete(c),contains:c=>classes.has(c)};}
 append(...nodes){this.children.push(...nodes);for(const n of nodes)n.parentNode=this;}
 prepend(...nodes){this.children.unshift(...nodes);for(const n of nodes)n.parentNode=this;}
 replaceChildren(...nodes){this.children=[];this.append(...nodes);if(this.tag==='select')this.value=nodes[0]?.value||'';}
 addEventListener(name,fn){this[name]=fn;}
 setAttribute(name,value){this.attributes[name]=String(value);}
 getAttribute(name){return this.attributes[name]??null;}
 querySelectorAll(selector){const attribute=/^\[([^\]]+)\]$/.exec(selector)?.[1];return this.children.flatMap(n=>[...(attribute?n.getAttribute?.(attribute)!==null&&n.getAttribute?.(attribute)!==undefined:n.tag===selector)?[n]:[],...n.querySelectorAll?.(selector)||[]]);}
 querySelector(selector){return this.querySelectorAll(selector)[0]||null;}
 closest(selector){return selector==='[data-segment]'&&this.getAttribute('data-segment')!==null?this:this.parentNode?.closest(selector);}
 getBoundingClientRect(){return {left:0,top:0,width:this.clientWidth,height:this.clientHeight};}
 setPointerCapture(){}
 showModal(){this.open=true;}
 close(){this.open=false;this.closeEvent?.();}
 focus(){}
 getContext(){return new Proxy({clearRect:()=>{arcs=[];},arc:(...a)=>arcs.push(a),measureText:s=>({width:s.length*7})},{get:(o,k)=>o[k]||(()=>{})});}
 click(){if(this.disabled)return;if(this.tag==='a')downloads.push({name:this.download,blob:blobs.get(this.href)});return this.onclick?.();}
}
for(const match of html.matchAll(/id="([^"]+)"/g))elements.set(match[1],new Element());
for(const match of html.matchAll(/<select id="([^"]+)"/g))elements.set(match[1],new Element('select'));
elements.get('graphLimit').value='500';elements.get('plotPanel').hidden=true;elements.get('hideSaved').checked=true;elements.get('data').textContent=JSON.stringify(data);
const URLmock={createObjectURL:blob=>{const id='blob:'+ ++serial;blobs.set(id,blob);return id;},revokeObjectURL(){}};
class Worker {
 constructor(url){this.stopped=false;const owner=this;this.ready=blobs.get(url).text().then(code=>{const self={postMessage:data=>{if(!owner.stopped)owner.onmessage?.({data});}};this.context=vm.createContext({self,crypto:webcrypto,Blob,File,TextEncoder,TextDecoder,DecompressionStream,console});vm.runInContext(code,this.context);});}
 postMessage(data){this.ready.then(()=>{if(!this.stopped)return this.context.self.onmessage({data});}).catch(error=>{errors.push(error);this.onerror?.(error);});}
 terminate(){this.stopped=true;}
}
const document={body:new Element(),documentElement:new Element(),getElementById:id=>elements.get(id),createElement:tag=>new Element(tag),createElementNS:(_,tag)=>new Element(tag),createTextNode:text=>({textContent:text}),addEventListener(){}};
const context=vm.createContext({document,window:{addEventListener(){}},crypto:webcrypto,Worker,console,Blob,File,TextEncoder,TextDecoder,DecompressionStream,URL:URLmock,devicePixelRatio:1,innerWidth:1200,innerHeight:900,confirm:()=>true,setTimeout:(fn,ms)=>{const t=setTimeout(fn,ms);t.unref();return t;}});
for(const name of ['metahopper_v2_sequences.js','metahopper_v2_graph.js','metahopper_v2.js'])vm.runInContext(fs.readFileSync(path.join(root,name),'utf8'),context);
const el=id=>elements.get(id),click=id=>el(id).click();
async function until(check){for(let i=0;i<400;i++){if(check())return;await new Promise(r=>setTimeout(r,5));}throw Error('Timed out; '+el('assemblyStatus').textContent+' / '+el('graphStatus').textContent+' / '+el('graphPathStatus').textContent);}
function graphClick(id,move=0){const svg=el('graphStage').children[0],node=svg.querySelectorAll('[data-segment]').find(n=>n.getAttribute('data-segment')===id);assert(node,'graph segment '+id+' must be displayed');svg.onpointerdown({button:0,target:node.querySelector('rect'),clientX:100,clientY:100,pointerId:1});svg.onpointerup({clientX:100+move,clientY:100,pointerId:1});}
(async()=>{
 assert(!el('phyloflashPanel').hidden);assert(el('binsPanel').hidden);assert(el('binControls').hidden);
 assert.equal(el('phyloflashFrame').srcdoc,data.reports.phyloflash);
 assert.equal(el('kraken2Frame').srcdoc,undefined,'optional report iframe is loaded on demand');
 assert.equal(el('kraken2Tab').hidden,false);click('kraken2Tab');assert.equal(el('kraken2Frame').srcdoc,data.reports.kraken2);
 assert(!el('kraken2Panel').hidden);assert(el('phyloflashPanel').hidden);
 click('binsTab');assert(!el('binsPanel').hidden);assert(!el('binControls').hidden);
 const firstRow=el('rows').children[0].children;
 assert.equal(firstRow[3].textContent,'5','N50 is available from saved contig lengths');
 assert.equal(firstRow[4].textContent,'50','GC is length weighted');
 assert.equal(firstRow[7].textContent,'—','SCG estimates must not masquerade as CheckM scores');
 assert.equal(firstRow[9].textContent,'66.67');
 assert.equal(firstRow[10].textContent,'33.33');
 assert(!elements.has('graphFile'));assert(!elements.has('graphPathFasta'));
 el('rows').children[0].children[0].children[0].click();assert.equal(el('selected').textContent,'2 selected');
 assert.equal(el('selectionScg').textContent,'66.7% complete · 33.3% redundant');
 // The backend topology must open offline without a file upload, including renamed report IDs.
 click('showGraph');
 await until(()=>el('graphStage').children.length>0);
 assert(el('graphStatus').textContent.includes('2/2 contigs mapped'));
 assert(el('graphStage').children[0].querySelectorAll('[data-segment]').some(n=>n.getAttribute('data-segment')==='bridge'));
 const bridge=el('graphStage').children[0].querySelectorAll('[data-segment]').find(n=>n.getAttribute('data-segment')==='bridge');bridge.onpointermove({clientX:10,clientY:20});assert(el('graphTip').textContent.includes('4.00× (mapped contig)'),'unselected report contig supplies connector coverage');
 graphClick('raw_a',20);assert(el('graphPathStatus').textContent.includes('Click a segment'),'panning cannot select a path');
 graphClick('raw_a');
 assert.equal(el('graphPathNext').hidden,false);
 assert.equal(el('graphPathNext').querySelectorAll('[data-next-segment]')[0].textContent,'bridge+ · 5 bp');
 assert.equal(bridge.querySelector('rect').getAttribute('stroke'),'#36b68a');
 graphClick('raw_b');assert(el('graphPathStatus').textContent.includes('not linked directly'));
 assert(el('graphPathStatus').textContent.includes('Current path: raw_a+'));
 el('graphPathNext').querySelectorAll('[data-next-segment]')[0].click();
 graphClick('raw_b');assert.equal(el('graphPathStatus').textContent,'raw_a+ → bridge+ → raw_b+');
 click('graphPathReverse');assert.equal(el('graphPathStatus').textContent,'raw_b- → bridge- → raw_a-');click('graphPathReverse');
 click('graphPathTsv');await until(()=>downloads.some(d=>d.name==='metahopper_graph_path.tsv'));
 const tsv=await downloads.at(-1).blob.text();assert(tsv.includes('2\tbridge\t+\t2M\t5\t\n'));
 const metadata=JSON.parse(tsv.split('\n')[1].slice('# metadata\t'.length));
 assert.equal(metadata.source_graph,primaryGraph.name);assert.equal(metadata.source_sha256,primaryGraph.source_sha256);
 assert.equal(metadata.catalogue_sha256,data.catalogue_sha256);assert.equal(metadata.candidate_signature,data.candidate_signature);
 click('graphPathUndo');assert.equal(el('graphPathStatus').textContent,'raw_a+ → bridge+');click('graphPathClear');assert.equal(el('graphPathTsv').disabled,true);assert.equal(el('graphPathNext').hidden,true);
 click('closeGraph');el('label').value='Saved';click('assign');assert.equal(el('exportFasta').disabled,true);
 el('assemblyFile').files=[new File(['>a\nACGTA\n>b\nCCGGG\n'],'wrong.fa')];await el('assemblyFile').onchange();assert(el('assemblyStatus').textContent.includes('sequence differs'));assert.equal(el('exportFasta').disabled,true);
 el('assemblyFile').files=[new File([Object.entries(seqs).map(([id,s])=>'>'+id+'\n'+s+'\n').join('')],'assembly.fa')];await el('assemblyFile').onchange();assert(el('assemblyStatus').textContent.includes('3 / 3'));assert.equal(el('exportFasta').disabled,false);
 await click('exportFasta');assert.equal(downloads.at(-1).name,'metahopper_saved_bins.zip');assert.equal(downloads.at(-1).blob.type,'application/zip');assert(el('status').textContent.includes('Exported 1 bins'));
 el('rows').children[1].children[0].children[0].click();assert.equal(el('selectionScg').textContent,'33.3% complete · 0.0% redundant');
 click('showGraph');await until(()=>el('graphStatus').textContent.includes('1/1 contigs mapped'));
 assert.equal(el('graphSource').value,'1');graphClick('1');click('graphPathTsv');
 const alternate=await downloads.at(-1).blob.text(),alternateMetadata=JSON.parse(alternate.split('\n')[1].slice('# metadata\t'.length));
 assert.equal(alternateMetadata.source_graph,alternateGraph.name);assert.equal(alternateMetadata.source_sha256,alternateGraph.source_sha256);
 assert.equal(errors.length,0);console.log('V2 local UI: native survey tabs, embedded graph aliases, path click/drag/reverse/server TSV and verified local bin ZIP passed');
})().catch(error=>{console.error(error);process.exitCode=1;});
