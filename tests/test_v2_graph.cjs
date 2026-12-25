// GFA connectivity is independent of taxonomy and must never invent links.
const assert=require('node:assert/strict'),{File}=require('node:buffer'),{gzipSync}=require('node:zlib'),{createHash,webcrypto}=require('node:crypto');
if(!globalThis.crypto)globalThis.crypto=webcrypto;
const {Parser,load,extract,extendPath,nextSteps,reversePath,possibleRoutes,pathText}=require('../bin/_internal/metahopper_v2_graph.js').core;
const sha=seq=>createHash('sha256').update(seq).digest('hex');
const parse=(text,limits)=>{const p=new Parser([],limits);text.trimEnd().split('\n').forEach(line=>p.add(line));return p.finish();};
const gfa=[
 'H\tVN:Z:1.0\tTS:Z:megahit_kmer_overlaps\tSC:Z:intermediates',
 'S\ta\tACGT\tDP:f:12.5','S\tbridge\tAAAA','S\tb\tCCCC','S\tisolated\tGGGG',
 'L\ta\t+\tbridge\t-\t1M','L\tbridge\t-\tb\t+\t1M',
 'P\treported_path\ta+,bridge-,b+\t1M,1M','J\tb\t+\tisolated\t+\t100'
].join('\n')+'\n';
const points=[{id:'a',length:4,coverage:20},{id:'b',length:4,coverage:30},{id:'isolated',length:4,coverage:0}];

(async()=>{
 const graph=parse(gfa);
 let result=extract(graph,points.slice(0,2));
 assert.equal(result.matched,2);assert.equal(result.components,1);assert.equal(result.complete,true);
 assert.deepEqual(new Set(result.nodes.map(n=>n.id)),new Set(['a','bridge','b']));
 assert.equal(result.nodes.find(n=>n.id==='bridge').selected,false);assert.equal(result.edges.length,2);
 assert.equal(result.nodes.find(n=>n.id==='a').depth,12.5);assert.equal(result.nodes.find(n=>n.id==='a').depthSource,'GFA depth');
 assert.equal(result.nodes.find(n=>n.id==='b').depth,30);assert.equal(result.nodes.find(n=>n.id==='b').depthSource,'mapped contig');
 assert(result.metadata.includes('end-overlap'));assert(result.ignored.includes('J records ignored'));
 result=extract(graph,points);
 assert.equal(result.components,2,'J gaps must not be used as overlap connections');assert.equal(result.complete,true);
 assert.equal(result.nodes.find(n=>n.id==='isolated').depth,0);
 assert.equal(extract(graph,[{id:'reported_path',length:10}]).matched,1);
 assert.equal(extract(graph,[{id:'reported_path',length:11}]).matched,0);
 assert.equal(extract(graph,[{id:'a',length:5}]).matched,0);
 assert.equal(extract(graph,[{id:'wrong_name',length:4}]).matched,0,'equal length cannot establish a graph match');
 assert.throws(()=>extract(graph,points.slice(0,2),2),/Connecting paths exceed/);
 assert.throws(()=>extract(graph,points,2),/selected segments exceed/);
 result=extract(graph,points.slice(0,2),500,1);
 assert.equal(result.complete,false,'search exhaustion must not be reported as disconnection');
 const noEdges=parse('S\ta\tAAAA\nS\tb\tCCCC\nP\tpath\ta+,b+\t0M\n');
 assert.equal(extract(noEdges,[{id:'path',length:8}]).components,2,'P records alone must not fabricate L links');
 assert.equal(extract(noEdges,points.slice(0,2)).edges.length,0);
 const loop=parse('S\ta\tAAAA\nS\tb\tCCCC\nS\tc\tGGGG\nL\ta\t+\tb\t+\t1M\nL\tb\t+\tc\t+\t1M\nL\tc\t+\ta\t+\t1M\nL\ta\t+\ta\t+\t1M\n');
 assert.equal(extract(loop,[{id:'a',length:4},{id:'c',length:4}]).components,1);
 // Hundreds of selected contigs must all survive the display; long connectors are bounded.
 const chain=parse(Array.from({length:600},(_,i)=>'S\tn'+i+'\tAAAA').concat(Array.from({length:599},(_,i)=>'L\tn'+i+'\t+\tn'+(i+1)+'\t+\t0M')).join('\n'));
 const many=Array.from({length:500},(_,i)=>({id:'n'+i,length:4}));
 assert.equal(extract(chain,many).nodes.filter(n=>n.selected).length,500);
 assert.throws(()=>extract(chain,[many[0],{id:'n599',length:4}]),/Connecting paths exceed/);
 assert.equal(extract(chain,[many[0],{id:'n599',length:4}],1000).nodes.length,600);
 const star=parse('S\ta\t*\tLN:i:4\nS\tb\t*\nL\ta\t-\tb\t+\t*\n');
 assert.equal(extract(star,points.slice(0,2)).matched,2);
 assert.equal(extract(star,points.slice(0,2)).nodes.find(n=>n.id==='b').length,null);
 const walk=parse('S\ta\tAAAA\nS\tb\tCCCC\nL\ta\t+\tb\t+\t0M\nW\tsample\t0\tchrom\t0\t8\t>a>b\n');
 assert.equal(extract(walk,[{id:'sample#0#chrom#0#8',length:8}]).matched,1);
 for(const bad of [
   'H\tVN:Z:2.0\nS\ta\t4\tACGT',
   'S\ta\tAAAA\nS\ta\tCCCC',
   'S\ta\tACGT\tLN:i:8',
   'S\ta\t*\tLN:i:-1',
   'S\ta\t4\tACGT',
   'S\ta\tAAAA\nL\ta\t?\ta\t+\t1M',
   'S\ta\tAAAA\nL\ta\t+\tmissing\t+\t1M',
   'S\ta\tAAAA\nP\tpath\tmissing+\t*'
 ])assert.throws(()=>parse(bad),/GFA|segment|Path|Link/);
 assert.throws(()=>parse('S\ta\tAAAA\nS\tb\tCCCC',{nodes:1}),/segment limit/);
 // Compare the bounded path view with an independent union/find connectivity oracle.
 let randomState=31;const rand=n=>(randomState=(Math.imul(randomState,1664525)+1013904223)>>>0)%n;
 for(let round=0;round<20;round++){
   const parent=Array.from({length:60},(_,i)=>i),root=i=>parent[i]===i?i:(parent[i]=root(parent[i]));
   const lines=parent.map(i=>'S\tn'+i+'\tAAAA');
   for(let i=0;i<100;i++){const a=rand(60),b=Math.floor(a/20)*20+rand(20);parent[root(a)]=root(b);lines.push('L\tn'+a+'\t+\tn'+b+'\t-\t0M');}
   const chosen=[...new Set(Array.from({length:20},()=>rand(60)))],view=extract(parse(lines.join('\n')),chosen.map(i=>({id:'n'+i,length:4})),100,1000);
   assert.equal(view.complete,true);assert.equal(view.components,new Set(chosen.map(root)).size);
   assert.deepEqual(new Set(view.nodes.filter(n=>n.selected).map(n=>n.id)),new Set(chosen.map(i=>'n'+i)));
   const displayed=new Map(view.nodes.map(n=>[n.id,n.id])),find=id=>displayed.get(id)===id?id:find(displayed.get(id));
   for(const edge of view.edges)displayed.set(find(edge.source),find(edge.target));
   for(const a of chosen)for(const b of chosen)assert.equal(find('n'+a)===find('n'+b),root(a)===root(b));
 }
 // File streaming, gzip, CRLF and both-strand sequence verification are the real loader.
 const identities=[{id:'a',sequence_sha256:sha('ACGT')},{id:'b',sequence_sha256:sha('GGGG')}];
 let loaded=await load(new File([gfa.replace(/\n/g,'\r\n')],'test.gfa'),identities);
 assert.equal(loaded.nodes.get('a').verified,true);assert.equal(loaded.nodes.get('b').verified,true);
 loaded=await load(new File([gzipSync(gfa)],'test.gfa.gz'),[{id:'a',sequence_sha256:sha('AAAA')}]);
 assert.equal(extract(loaded,[points[0]]).matched,0);assert(extract(loaded,[points[0]]).missing[0].includes('fingerprint mismatch'));
 assert(!loaded.nodes.get('a').sequence,'loaded graphs retain metadata without segment sequences');
 // A connector has its own measured depth even if it was outside the lasso.
 loaded=await load(new File([gfa],'test.gfa'),[...points,{id:'bridge',length:4,coverage:7,sequence_sha256:sha('AAAA')}]);
 result=extract(loaded,points.slice(0,2));assert.equal(result.nodes.find(n=>n.id==='bridge').depth,7);
 assert.equal(result.nodes.find(n=>n.id==='bridge').selected,false);
 loaded=await load(new File([gfa],'test.gfa'),[{id:'bridge',length:4,coverage:7,sequence_sha256:sha('CCCC')}]);
 assert.equal(extract(loaded,points.slice(0,2)).nodes.find(n=>n.id==='bridge').depth,null,'mismatched contig sequences cannot supply connector coverage');
 let selectedPath=extendPath([],'a',graph.nodes.get('a').edges);
 selectedPath=extendPath(selectedPath,'bridge',result.edges);selectedPath=extendPath(selectedPath,'b',result.edges);
 assert.deepEqual(selectedPath,[{id:'a',orientation:'+',overlap:''},{id:'bridge',orientation:'-',overlap:'1M'},{id:'b',orientation:'+',overlap:'1M'}]);
 assert.deepEqual(reversePath(reversePath(selectedPath)),selectedPath);
 assert.equal(extendPath(reversePath(selectedPath).slice(0,1),'bridge',result.edges)[1].orientation,'+');
 assert.throws(()=>extendPath(selectedPath,'isolated',result.edges),/not linked/);
 assert.throws(()=>extendPath(selectedPath.slice(0,1),'bridge',[...result.edges,{source:'a',source_orient:'+',target:'bridge',target_orient:'-',overlap:'0M'}]),/Multiple/);
 assert(pathText(selectedPath,{schema:'metahopper-graph-path-1'}).includes('2\tbridge\t-\t1M'));
 // A tiny connector must be an explicit step; undirected connectivity is insufficient.
 const tiny=parse('S\t1\t*\tLN:i:500000\nS\t9\t*\tLN:i:1\nS\t5\t*\tLN:i:40000\nS\t6\t*\tLN:i:50000\nS\t4\t*\tLN:i:100000\nL\t1\t+\t9\t+\t0M\nL\t9\t+\t5\t+\t0M\nL\t9\t+\t6\t-\t0M\n');
 const tinyView=extract(tiny,['1','5','6','4'].map(id=>({id,length:tiny.nodes.get(id).length})));
 assert.equal(tinyView.components,2);
 let route=extendPath([],'1',tinyView.edges);
 assert.deepEqual(nextSteps(route,tinyView.edges),[{id:'9',orientation:'+',overlap:'0M'}]);
 assert.throws(()=>extendPath(route,'5',tinyView.edges),/Segment 5 is not linked directly from path end 1\+/);
 route=extendPath(route,'9',tinyView.edges);
 assert.deepEqual(nextSteps(route,tinyView.edges),[{id:'5',orientation:'+',overlap:'0M'},{id:'6',orientation:'-',overlap:'0M'}]);
 assert(!nextSteps(route,tinyView.edges).some(s=>s.id==='4'));
 assert.equal(extendPath(route,'6',tinyView.edges).at(-1).orientation,'-');
 assert.equal(nextSteps(extendPath(route,'5',tinyView.edges),tinyView.edges).length,0);
 assert.deepEqual(nextSteps(reversePath(extendPath(route,'5',tinyView.edges)),tinyView.edges),[]);
 assert.deepEqual(nextSteps([] ,tinyView.edges),[]);
 const ambiguous=[...tinyView.edges,{source:'1',source_orient:'+',target:'9',target_orient:'-',overlap:'0M'}];
 assert.deepEqual(nextSteps(route.slice(0,1),ambiguous),[],'ambiguous orientations must not become continuation buttons');
 const previews=possibleRoutes(tinyView.nodes,tinyView.edges);
 assert.equal(previews.limited,false);assert.equal(previews.found,2);
 assert.deepEqual(new Set(previews.routes.map(r=>r.steps.map(s=>s.id).join(','))),new Set(['1,9,5','1,9,6']));
 assert(previews.routes.every(r=>new Set(r.steps.map(s=>s.id)).size===r.steps.length));
 assert.equal(possibleRoutes(tinyView.nodes,tinyView.edges,{start:'1',end:'6'}).routes[0].steps.at(-1).orientation,'-');
 assert.equal(possibleRoutes(tinyView.nodes,tinyView.edges,{start:'1',end:'4'}).found,0,'disconnected pieces cannot become route suggestions');
 assert.equal(possibleRoutes(tinyView.nodes,tinyView.edges,{start:'5',end:'6'}).found,0,'sharing a component is insufficient when links use the same segment end');
 assert.equal(possibleRoutes(tinyView.nodes,tinyView.edges,{start:'5',end:'1'}).routes[0].steps[0].id,'5');
 const three=[{id:'a',selected:true},{id:'b',selected:true},{id:'c',selected:true}];
 const chainEdges=[{source:'a',source_orient:'+',target:'b',target_orient:'+',overlap:'0M'},{source:'b',source_orient:'+',target:'c',target_orient:'+',overlap:'0M'}];
 assert.equal(possibleRoutes(three,chainEdges).routes[0].selectedCount,3,'routes spanning more selected segments are shown first');
 const cycleRoutes=possibleRoutes(three,[...chainEdges,{source:'c',source_orient:'+',target:'a',target_orient:'+',overlap:'0M'}]);
 assert.equal(cycleRoutes.cycles,true);assert(cycleRoutes.routes.every(r=>r.steps.length<=3));
 const alternatives=possibleRoutes(three.slice(0,2),[chainEdges[0],{...chainEdges[0],target_orient:'-'}]);
 assert.equal(alternatives.routes.length,2,'explicit route previews can distinguish alternative orientations');
 const badOverlap=possibleRoutes(three.slice(0,2),[chainEdges[0],{...chainEdges[0],overlap:'1M'}]);
 assert.equal(badOverlap.found,0);assert(badOverlap.ambiguous>0,'contradictory overlaps require review');
 assert.equal(possibleRoutes(tinyView.nodes,tinyView.edges,{maxStates:1}).limited,true);
 assert.equal(possibleRoutes(tinyView.nodes,tinyView.edges,{maxRoutes:1}).limited,true);
 const longNodes=Array.from({length:80},(_,i)=>({id:'s'+i,selected:i===0||i===79}));
 const longEdges=longNodes.slice(1).map((n,i)=>({source:'s'+i,source_orient:'+',target:n.id,target_orient:'+',overlap:'0M'}));
 assert.equal(possibleRoutes(longNodes,longEdges).routes[0].steps.length,80);
 const shortSearch=possibleRoutes(longNodes,longEdges,{maxSteps:10});assert.equal(shortSearch.found,0);assert.equal(shortSearch.limited,true);
 assert.throws(()=>possibleRoutes(tinyView.nodes,tinyView.edges,{start:'missing'}),/endpoints/);
 console.log('V2 graph: streaming/gzip, verified mapping, real connecting paths, disconnected/unknown cases, limits, cycles, paths and malformed inputs passed');
})().catch(error=>{console.error(error);process.exitCode=1;});
