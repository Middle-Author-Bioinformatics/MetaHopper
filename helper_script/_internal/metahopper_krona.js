/* Standalone taxonomic sunburst from Kraken2's own clade counts. */
'use strict';
(() => {
  const tree=JSON.parse(document.getElementById('taxonomy').textContent),svg=document.getElementById('chart');
  const parents=new Map();
  function index(node,parent=null){parents.set(node,parent);for(const child of node.children)index(child,node);}
  index(tree);
  let current=tree;
  const node=(tag,attrs={},text)=>{const item=document.createElementNS('http://www.w3.org/2000/svg',tag);for(const [k,v]of Object.entries(attrs))item.setAttribute(k,v);if(text!==undefined)item.textContent=text;return item;};
  const number=n=>n.toLocaleString(),percent=n=>(tree.count?100*n/tree.count:0).toFixed(2)+'%';
  function details(item){document.getElementById('details').textContent=item.name+'\n'+number(item.count)+' sequences ('+percent(item.count)+' of all input)\nAssigned directly: '+number(item.direct)+(item.rank?'\nRank: '+item.rank:'')+(item.id!=='all'?'\nTaxonomy ID: '+item.id:'');}
  function colour(item){let value=0;for(const c of item.id)value=(Math.imul(value,31)+c.charCodeAt(0))>>>0;return 'hsl('+(value%360)+' 57% 56%)';}
  function arc(inner,outer,start,end){const xy=(r,a)=>[r*Math.sin(a),-r*Math.cos(a)];const a=xy(outer,start),b=xy(outer,end),c=xy(inner,end),d=xy(inner,start),large=end-start>Math.PI?1:0;return `M${a}A${outer},${outer} 0 ${large} 1 ${b}L${c}A${inner},${inner} 0 ${large} 0 ${d}Z`;}
  function show(item){
    current=item;svg.replaceChildren();details(item);document.getElementById('current').textContent=item.name;
    const trail=[];for(let p=item;p;p=parents.get(p))trail.unshift(p);
    document.getElementById('breadcrumbs').replaceChildren(...trail.map(p=>{const b=document.createElement('button');b.textContent=p.name;b.onclick=()=>show(p);return b;}));
    const levels=Number(document.getElementById('levels').value),width=330/levels;
    function draw(parent,start,end,depth){if(depth>levels||!parent.count)return;let angle=start;for(const child of parent.children){if(!child.count)continue;const stop=angle+(end-start)*child.count/parent.count;const path=node('path',{d:arc(55+(depth-1)*width,55+depth*width,angle,Math.min(stop,2*Math.PI-.000001)),fill:colour(child),tabindex:'0','aria-label':child.name+' '+percent(child.count)});path.append(node('title',{},child.name+' · '+number(child.count)+' · '+percent(child.count)));path.onclick=()=>show(child);path.onpointerenter=()=>details(child);path.onfocus=()=>details(child);path.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();show(child);}};svg.append(path);draw(child,angle,stop,depth+1);angle=stop;}}
    draw(item,0,2*Math.PI,1);
    svg.append(node('text',{'text-anchor':'middle',y:'-3','font-size':'15'},number(item.count)),node('text',{'text-anchor':'middle',y:'18','font-size':'11'},percent(item.count)));
    document.getElementById('children').replaceChildren(...item.children.map(child=>{const b=document.createElement('button');b.textContent=child.name+' · '+number(child.count)+' · '+percent(child.count);b.onclick=()=>show(child);return b;}));
  }
  document.getElementById('levels').onchange=()=>show(current);
  show(tree);
})();
