// Synthetic regression data: binary presence, assessment exclusions and portable exports.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const targetsOnly=process.argv.includes('--targets'),coreOnly=process.argv.includes('--core');
if(!targetsOnly&&!coreOnly)for(const mode of ['--targets','--core'])require('node:child_process').execFileSync(process.execPath,[__filename,mode],{stdio:'inherit'});
const code=fs.readFileSync(path.join(__dirname,'../bin/_internal/metahopper_pathway_heatmap.js'),'utf8');
const states=['detected','pseudogene','partial','candidate_only','not_detected'];
const bins=['A','B','Failed','Stale','Unverified','Running'].map(bin_id=>({sample:'Synthetic',symbiont:bin_id,bin_id,status:bin_id==='Failed'?'failed':bin_id==='Running'?'running':'ok',source_state:bin_id==='Stale'?'stale_input':bin_id==='Unverified'?'unverified':'current'}));
const definition=(component,assay_scope='targeted')=>({pathway:'p1',component,label:component,assay_scope});
const definitions=[...states.map(component=>definition(component)),definition('mixed'),definition('unknown'),definition('missing'),definition('untested','not_assayed'),definition('fusion','fusion_only')];
const components=bins.flatMap(bin=>definitions.filter(d=>d.component!=='missing').map(d=>({...bin,...d,state:d.component==='mixed'?(bin.bin_id==='A'?'detected':'not_detected'):d.component==='unknown'?(bin.bin_id==='A'?'detected':'unknown'):d.component==='untested'?'not_assayed':d.component==='fusion'?'fusion_only_not_detected':d.component,copies:d.component==='detected'?1:0,proteins:d.component==='detected'?'INTACT':'',pseudogene_proteins:d.component==='pseudogene'?'PSEUDO':'',partial_proteins:d.component==='partial'?'PARTIAL':''})));
const hit=(component,extra={})=>({sample:'Synthetic',bin_id:'A',components:component,protein:component.toUpperCase(),target_gene:component,contig:'synthetic_contig',start:1,end:300,strand:1,model_accession:'SYNTHETIC_'+component,status:'accepted',sequence_bit_score:100,hmm_coverage:0.8,...extra});
const data={samples:['Synthetic'],bins,definitions,components,pathways:[{id:'p1',label:'Synthetic pathway'},{id:'p2',label:'Unscored pathway'}],summary:bins.flatMap(b=>[{...b,pathway:'p1',panel_percent:b.bin_id==='A'?60:0},{...b,pathway:'p2',panel_percent:null}]),hits:[hit('detected'),hit('pseudogene',{pseudogene:true}),hit('partial',{annotation_partial:true}),hit('candidate_only',{status:'fragment_candidate'})],methods:{},warnings:[]};
if(targetsOnly||coreOnly){
  data.gene_definitions=[{component:'geneA',label:'geneA',pathway:'p1',pathways:['p1','p2'],model_accessions:['MODEL_A1','MODEL_A2']},{component:'geneB',label:'geneB',pathway:'p1',pathways:['p1'],model_accessions:['CONTEXT_B']},{component:'geneC',label:'geneC',pathway:'other',pathways:['other'],model_accessions:['ZERO_C']}];
  data.model_catalog=['MODEL_A1','MODEL_A2','CONTEXT_B','ZERO_C'].map(accession=>({accession}));
  data.gene_presence=bins.flatMap(b=>data.gene_definitions.map(d=>({...b,...d,state:(b.bin_id==='A'&&d.component==='geneA')||(b.bin_id==='B'&&d.component==='geneB')?'detected':'not_detected'})));
  data.hits=[hit('',{target_gene:'geneA',model_accession:'MODEL_A2'}),hit('',{bin_id:'B',target_gene:'geneB',model_accession:'CONTEXT_B',status:'context_candidate'})];
}
if(coreOnly){
  // Extra raw targets remain available as evidence, not main matrix columns.
  const extras=[{component:'ribBA',label:'ribBA',pathway:'b2',pathways:['b2'],model_accessions:['FUSION_RIBAB']},{component:'ribF',label:'ribF',pathway:'b2',pathways:['b2'],model_accessions:['DOWNSTREAM_RIBF']}];
  data.gene_definitions.push(...extras);
  data.gene_presence.push(...bins.flatMap(b=>extras.map(d=>({...b,...d,state:'detected'}))));
  // A vitamin-first inventory still opens on All pathways.
  data.pathways=[{id:'b2',label:'Riboflavin',vitamin:'B2'},{id:'p1',label:'Tryptophan'},{id:'p2',label:'Histidine'}];
  data.core_gene_definitions=[{component:'geneA',label:'geneA',pathway:'p1',pathways:['p1'],model_accessions:['MODEL_A1','MODEL_A2','FUSION_AB']},{component:'geneB',label:'geneB',pathway:'p2',pathways:['p2'],model_accessions:['CONTEXT_B']},{component:'ribA',label:'ribA',pathway:'b2',pathways:['b2'],model_accessions:['FUSION_RIBAB']}];
  data.core_gene_presence=bins.flatMap(b=>data.core_gene_definitions.map(d=>({...b,...d,state:b.bin_id==='A'?'detected':'not_detected'})));
  data.hits=[hit('',{target_gene:'fusionAB',model_accession:'FUSION_AB'}),hit('',{target_gene:'ribBA',model_accession:'FUSION_RIBAB'})];
  data.summary=bins.flatMap(b=>data.pathways.map(p=>({...b,pathway:p.id,panel_percent:b.bin_id==='A'?100:0})));
}
class Element {
  constructor(tag){this.tagName=tag;this.children=[];this.listeners={};this.style={};this.value='';this._text='';this.hidden=false;this.clientWidth=1200;this.clientHeight=600;this.scrollLeft=0;this.scrollTop=0;}
  set textContent(value){this._text=String(value);this.children=[];}
  get textContent(){return this._text+this.children.map(c=>c.textContent).join('');}
  append(...nodes){for(const node of nodes){node.parent=this;this.children.push(node);}}
  replaceChildren(...nodes){this.children=[];this._text='';this.append(...nodes);}
  get lastChild(){return this.children.at(-1);}
  remove(){this.parent.children.splice(this.parent.children.indexOf(this),1);}
  addEventListener(type,fn){(this.listeners[type]||=[]).push(fn);}
  click(){this.onclick?.();for(const fn of this.listeners.click||[])fn();if(this.tagName==='a')filename=this.download;}
  getBoundingClientRect(){return {left:0,top:0};}
}
let downloaded,filename;
const fills=[];
const context={fillRect(x,y,w,h){fills.push({x,y,w,h,color:this.fillStyle});},measureText(text){return {width:String(text).length*5};}};
for(const name of ['setTransform','save','beginPath','rect','clip','strokeRect','moveTo','lineTo','stroke','restore','fillText','translate','rotate'])context[name]=()=>{};
const elements=new Map();
for(const id of ['pathway-data','sample','symbiont','pathway','view','query','size','reset','counts','methods','warnings','viewport','heatmap','spacer','empty','shown','detail','close-detail','legend','download-tsv','download-svg','section-title','section-note'])elements.set(id,new Element(id==='heatmap'?'canvas':'div'));
const el=id=>elements.get(id);
el('pathway-data').textContent=JSON.stringify(data);el('view').value='genes';el('size').value='21';el('detail').append(new Element('div'));
el('heatmap').getContext=()=>context;
const document={getElementById:el,createElement:tag=>new Element(tag),createTextNode:text=>{const node=new Element('#text');node.textContent=text;return node;}};
vm.runInNewContext(code,{document,window:{devicePixelRatio:1,addEventListener(){}},requestAnimationFrame:fn=>fn(),Blob,URL:{createObjectURL(blob){downloaded=blob;return 'blob:synthetic';},revokeObjectURL(){}},setTimeout:fn=>fn()});
const input=(id,value)=>{el(id).value=value;for(const fn of el(id).listeners.input||[])fn();};
const inspect=(row,col)=>el('heatmap').listeners.click[0]({clientX:300+col*21+5,clientY:170+row*25+5});
const tsv=async()=>{el('download-tsv').click();assert.equal(filename,'pathway_selection.tsv');const text=await downloaded.text();const [header,...lines]=text.trim().split('\n').map(l=>l.split('\t'));return lines.map(line=>Object.fromEntries(header.map((k,i)=>[k,line[i]])));};
(async()=>{
  assert.equal(el('pathway').value,'__all_pathways__','all pathways open by default');
  assert.equal(el('section-title').textContent,'All pathways');
  assert.equal(el('pathway').children[0].value,'__all_pathways__');
  assert.equal(el('pathway').children[0].textContent,'All pathways');
  assert(el('pathway').children.slice(1).every(c=>c.tagName==='optgroup'),'individual sections retain their groups');
  const defaultCells=fills.filter(c=>c.w===18&&c.h===19&&c.y===173);
  assert.deepEqual(defaultCells.map(c=>c.x),coreOnly?[301.5,334.5,367.5]:targetsOnly?[301.5,322.5,355.5]:[301.5,322.5,343.5,364.5,385.5,406.5],
    'only pathway boundaries add a 12-pixel gap');
  fills.length=0;input('pathway','p1');
  if(coreOnly){
    assert.deepEqual(el('pathway').children.slice(1).map(c=>c.label),['Amino acids','B vitamins']);
    assert.equal(el('section-title').textContent,'Tryptophan');
    assert(el('shown').textContent.startsWith('2 bins × 1 genes'));
    let rows=await tsv();assert.equal(rows.length,2);assert(rows.every(r=>r.component==='geneA'));
    inspect(0,0);assert(el('detail').textContent.includes('FUSION_AB'),'fusion evidence remains attached to its core gene');
    input('pathway','b2');assert.equal(el('section-title').textContent,'Riboflavin');
    rows=await tsv();assert.equal(rows.length,2);assert(rows.every(r=>r.component==='ribA'));
    assert(!rows.some(r=>r.component==='ribBA'||r.component==='ribF'||r.component==='geneC'),'alternative and downstream targets are not main columns');
    el('download-svg').click();const svg=await downloaded.text();assert(svg.includes('Riboflavin'));assert(!svg.includes('geneA'));
    inspect(0,0);assert(el('detail').textContent.includes('FUSION_RIBAB'));
    input('view','pathways');rows=await tsv();assert(rows.every(r=>r.pathway==='b2'));
    el('reset').click();assert.equal(el('pathway').value,'__all_pathways__');assert.equal(el('section-title').textContent,'All pathways');
    input('pathway','p2');rows=await tsv();assert(rows.every(r=>r.component==='geneB'));
    el('viewport').scrollLeft=200;input('pathway','b2');assert.equal(el('viewport').scrollLeft,0,'section switches reset the matrix scroll');
    input('pathway','__all_pathways__');assert.equal(el('section-title').textContent,'All pathways');
    assert(el('shown').textContent.startsWith('2 bins × 3 genes'));
    rows=await tsv();assert.equal(rows.length,6);assert.deepEqual([...new Set(rows.map(r=>r.pathway))],['p1','p2','b2']);
    assert(!rows.some(r=>['ribBA','ribF','geneC'].includes(r.component)),'All pathways keeps the core biosynthesis columns');
    el('download-svg').click();const allSvg=await downloaded.text();assert(allSvg.includes('All pathways'));assert(allSvg.includes('geneA'));assert(allSvg.includes('ribA'));
    assert.deepEqual([...allSvg.matchAll(/<rect x="([\d.]+)" y="173"/g)].map(m=>Number(m[1])),[301.5,334.5,367.5],
      'SVG cells preserve the same pathway gaps as the canvas');
    const click=x=>el('heatmap').listeners.click[0]({clientX:x,clientY:175});
    click(372);assert(el('detail').textContent.includes('FUSION_RIBAB'),'cells after multiple gaps open the correct evidence');
    el('close-detail').click();click(327);assert.equal(el('close-detail').hidden,true,'gap clicks do not select a cell');
    el('viewport').scrollLeft=50;el('viewport').listeners.scroll[0]();
    click(322);assert(el('detail').textContent.includes('FUSION_RIBAB'),'scrolling preserves hit testing after gaps');
    el('close-detail').click();click(310);assert.equal(el('close-detail').hidden,true,'scrolled gaps do not select a cell');
    el('viewport').scrollLeft=0;
    fills.length=0;input('size','30');
    assert.deepEqual(fills.filter(c=>c.w===27&&c.h===19&&c.y===173).map(c=>c.x),[301.5,343.5,385.5]);
    click(391);assert(el('detail').textContent.includes('FUSION_RIBAB'),'cell resizing preserves gap-aware hit testing');
    input('size','21');
    el('viewport').clientWidth=350;el('viewport').scrollLeft=66;fills.length=0;el('viewport').listeners.scroll[0]();
    input('size','21');assert.equal(el('spacer').style.width,'412px','scroll width includes both pathway gaps');
    fills.length=0;el('viewport').listeners.scroll[0]();
    assert.deepEqual(fills.filter(c=>c.w===18&&c.h===19&&c.y===173).map(c=>c.x),[301.5],
      'virtualized rendering finds the correct column after scrolling across multiple gaps');
    click(305);assert(el('detail').textContent.includes('FUSION_RIBAB'));
    el('download-svg').click();assert((await downloaded.text()).includes('width="412"'),'SVG covers the full matrix after viewport scrolling');
    el('viewport').clientWidth=1200;el('viewport').scrollLeft=0;
    input('query','ribA');rows=await tsv();assert.equal(rows.length,2);assert(rows.every(r=>r.component==='ribA'));
    input('query','');input('symbiont','B');rows=await tsv();assert.equal(rows.length,3);assert(rows.every(r=>r.bin_id==='B'&&r.state==='absent'));
    input('symbiont','');input('view','pathways');rows=await tsv();assert.equal(rows.length,6);assert.deepEqual([...new Set(rows.map(r=>r.pathway))],['b2','p1','p2']);
    el('reset').click();assert.equal(el('pathway').value,'__all_pathways__');assert.equal(el('view').value,'genes');assert.equal(el('section-title').textContent,'All pathways');
    console.log('Core biosynthesis sections passed: All pathways default/reset, group gaps, gap-aware clicks/scroll/size, fusion evidence, filters and TSV/SVG.');
    return;
  }
  if(targetsOnly){
    assert.deepEqual(el('legend').children.map(c=>c.textContent),['Present','Absent']);
    assert(el('counts').textContent.includes('4 HMMs · 2 sections'));
    assert(el('shown').textContent.startsWith('2 bins × 2 genes'));
    assert(!el('shown').textContent.includes('untested'));
    let rows=await tsv();assert.equal(rows.length,4);
    assert.equal(rows.filter(r=>r.component==='geneA').length,2,'alternative models produce one gene column');
    assert.equal(rows.find(r=>r.bin_id==='B'&&r.component==='geneB').state,'present');
    inspect(0,0);assert(el('detail').textContent.includes('MODEL_A1, MODEL_A2'));
    inspect(1,1);assert(el('detail').textContent.includes('Present.'));assert(el('detail').textContent.includes('CONTEXT_B'));
    input('pathway','p2');rows=await tsv();assert.equal(rows.length,2);assert(rows.every(r=>r.component==='geneA'));
    input('pathway','p1');input('query','ZERO_C');rows=await tsv();assert.equal(rows.length,0,'search remains limited to the current section');
    el('reset').click();assert.equal(el('pathway').value,'__all_pathways__');
    input('pathway','__all_pathways__');rows=await tsv();assert.equal(rows.length,6);
    assert.equal(rows.filter(r=>r.component==='geneA').length,2,'All pathways does not duplicate genes with pathway aliases');
    input('query','ZERO_C');rows=await tsv();assert.equal(rows.length,2);assert(rows.every(r=>r.component==='geneC'));
    input('query','');input('view','pathways');rows=await tsv();assert.equal(rows.length,2);assert(rows.every(r=>r.pathway==='p1'));
    assert(el('shown').textContent.includes('1 unscored pathways omitted'));
    el('reset').click();assert.equal(el('pathway').value,'__all_pathways__');
    console.log('Searched gene targets passed: one column per gene, all alternative HMMs, context hits, zero hits and pathway aliases.');
    return;
  }
  assert.deepEqual(el('legend').children.map(c=>c.textContent),['Present','Absent']);
  assert(el('shown').textContent.startsWith('2 bins × 6 gene components'));
  assert(el('shown').textContent.includes('4 bins without valid results omitted'));
  assert(el('shown').textContent.includes('4 untested genes omitted'));
  const cells=fills.filter(c=>c.w===18&&c.h===19);
  assert.equal(cells.length,12);assert(cells.every(c=>['#161c1a','#ffffff'].includes(c.color)));
  assert.deepEqual(cells.slice(0,6).map(c=>c.color),['#161c1a','#161c1a','#161c1a','#ffffff','#ffffff','#161c1a']);
  assert(!fills.some(c=>c.w===4&&c.h===4),'there must be no pseudogene category marker');
  let rows=await tsv();assert.equal(rows.length,12);
  assert(rows.every(r=>r.bin_id==='A'||r.bin_id==='B'));
  assert.deepEqual(Object.keys(rows[0]),['sample','symbiont','bin_id','pathway','component','label','state']);
  assert.deepEqual(rows.filter(r=>r.bin_id==='A').map(r=>r.state),['present','present','present','absent','absent','present']);
  assert(rows.every(r=>!['unknown','missing','untested','fusion'].includes(r.component)));
  inspect(0,1);assert(el('detail').textContent.includes('Present.'));assert(el('detail').textContent.includes('Pseudogene'));
  inspect(0,3);assert(el('detail').textContent.includes('Absent.'));
  el('download-svg').click();const svg=await downloaded.text();assert.equal(filename,'pathway_heatmap.svg');
  assert(svg.includes('Black: present; white: absent'));assert(!svg.includes('blue-gray'));assert(!svg.includes('fill="#d33d3d"'));
  input('symbiont','A');assert(el('shown').textContent.startsWith('1 bins × 7 gene components'));
  rows=await tsv();assert(rows.some(r=>r.component==='unknown'&&r.state==='present'),'a gene with a valid result is restored when the comparison is narrowed');
  input('query','candidate_only');rows=await tsv();assert.equal(rows.length,1);assert.equal(rows[0].state,'absent');
  el('reset').click();assert(el('shown').textContent.startsWith('2 bins × 6'));
  input('pathway','p1');
  input('view','pathways');assert.deepEqual(el('legend').children.map(c=>c.textContent),['0%','100% of scored components']);
  assert(el('shown').textContent.startsWith('2 bins × 1 pathways'));assert(!el('shown').textContent.includes('unscored pathways omitted'));
  rows=await tsv();assert.deepEqual(rows.map(r=>r.panel_percent),['60','0'],'pathway completeness retains intact-only percentages');
  input('pathway','__all_pathways__');rows=await tsv();assert.equal(rows.length,2);assert(rows.every(r=>r.pathway==='p1'));
  assert(el('shown').textContent.includes('1 unscored pathways omitted'));
  input('symbiont','Failed');assert.equal(el('viewport').hidden,true);rows=await tsv();assert.equal(rows.length,0);
  el('reset').click();input('query','not-a-synthetic-gene');assert.equal(el('empty').hidden,false);
  console.log('Binary pathway heatmap passed: status mapping, valid assessment filters, evidence, canvas, TSV/SVG and pathway percentages.');
})().catch(error=>{console.error(error);process.exitCode=1;});
