// Test the actual offline sunburst: honest counts, zoom, labels and empty inputs.
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const script=fs.readFileSync(require('node:path').join(__dirname,'../helper_scripts/_internal/metahopper_krona.js'),'utf8');
class Element{
 constructor(tag){this.tag=tag;this.children=[];this.attrs={};this.textContent='';}
 setAttribute(k,v){this.attrs[k]=String(v);}
 append(...items){this.children.push(...items);}
 replaceChildren(...items){this.children=[...items];}
}
function render(tree){
 const elements=new Map(['taxonomy','chart','breadcrumbs','levels','current','details','children'].map(id=>[id,new Element(id)]));
 elements.get('taxonomy').textContent=JSON.stringify(tree);elements.get('levels').value='5';
 const document={getElementById:id=>elements.get(id),createElement:tag=>new Element(tag),createElementNS:(_,tag)=>new Element(tag)};
 vm.runInNewContext(script,{document});return id=>elements.get(id);
}
const taxon=(id,name,count,direct,children=[])=>({id,name,count,direct,rank:'G',children});
const species=taxon('3','<img src=x onerror=alert(1)>',4,4),bacteria=taxon('2','Bacteria',8,4,[species]);
const root=taxon('all','All sequences',10,0,[bacteria,taxon('0','unclassified',2,2)]);
const el=render(root),paths=()=>el('chart').children.filter(n=>n.tag==='path');
assert.equal(paths().length,3);assert.equal(el('current').textContent,'All sequences');
assert(paths().every(n=>!n.attrs.d.includes('NaN')));assert(paths()[0].attrs['aria-label'].includes('80.00%'));
paths()[1].onpointerenter();assert(el('details').textContent.includes('4 sequences (40.00% of all input)'));
paths()[0].onclick();assert.equal(el('current').textContent,'Bacteria');assert.equal(el('breadcrumbs').children.length,2);
assert.equal(paths().length,1);assert(el('children').children[0].textContent.startsWith('<img src=x'));
paths()[0].onkeydown({key:'Enter',preventDefault(){}});assert.equal(el('current').textContent,species.name);
assert.equal(paths().length,0);assert.equal(el('breadcrumbs').children.length,3);
el('breadcrumbs').children[0].onclick();assert.equal(el('current').textContent,'All sequences');
el('levels').value='3';el('levels').onchange();assert.equal(paths().length,3);
const zero=render(taxon('all','No sequences',0,0));assert.equal(zero('chart').children.filter(n=>n.tag==='path').length,0);
assert(zero('details').textContent.includes('0.00%'));console.log('Kraken2 sunburst counts, safe labels, zoom, breadcrumbs, keyboard and empty input passed');
