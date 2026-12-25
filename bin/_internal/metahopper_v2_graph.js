/* Offline GFA1 inspection. Parsing and bounded path searches stay in a worker. */
'use strict';
const V2Graph = (() => {
  function graphCore() {
    class Parser {
      constructor(identities = [], limits = {}) {
        this.identities = new Map(identities.map(p => [p.id, p]));
        this.nodes = new Map(); this.paths = new Map(); this.links = [];
        this.ignored = new Map(); this.line = 0; this.metadata = '';
        this.maxNodes = limits.nodes || 4000000; this.maxLinks = limits.links || 10000000;
      }
      add(text) {
        this.line++;
        const f = text.replace(/\r$/, '').split('\t'), kind = f[0];
        if (!kind || kind.startsWith('#')) return;
        const fail = message => { throw Error('GFA line ' + this.line + ': ' + message); };
        const tags = fields => new Map(fields.filter(t => /^[A-Za-z][A-Za-z0-9]:[AifZ]:/.test(t)).map(t => [t.slice(0,2), t.slice(5)]));
        if (kind === 'H') {
          const t = tags(f.slice(1));
          if (t.get('VN')?.startsWith('2')) fail('GFA2 is unsupported; provide GFA1.');
          if (t.get('TS') === 'megahit_kmer_overlaps') this.metadata = 'MEGAHIT end-overlap graph (' + (t.get('SC') || 'unknown scope') + ').';
        } else if (kind === 'S') {
          if (f.length < 3 || !f[1] || this.nodes.has(f[1])) fail('Missing or duplicate segment identifier.');
          if (this.nodes.size >= this.maxNodes) fail('Graph exceeds the ' + this.maxNodes.toLocaleString() + ' segment limit.');
          const seq = f[2].toUpperCase(), t = tags(f.slice(3));
          if (seq !== '*' && !/^[ACGTRYSWKMBDHVN]+$/.test(seq)) fail('Invalid GFA1 sequence; GFA2 is unsupported.');
          const length = seq === '*' ? (t.has('LN') ? Number(t.get('LN')) : null) : seq.length;
          if (length !== null && (!Number.isSafeInteger(length) || length < 0)) fail('Invalid segment length.');
          if (seq !== '*' && t.has('LN') && Number(t.get('LN')) !== length) fail('Sequence and LN lengths disagree.');
          let depth = null;
          for (const tag of ['dp','DP']) if (t.has(tag)) {
            const value = Number(t.get(tag)); if (Number.isFinite(value) && value >= 0) { depth = value; break; }
          }
          const node = {id:f[1], length, depth, edges:[]};
          if (this.identities.get(node.id)?.sequence_sha256 && seq !== '*') node.sequence = seq;
          this.nodes.set(node.id, node);
        } else if (kind === 'L') {
          if (f.length < 6 || !['+','-'].includes(f[2]) || !['+','-'].includes(f[4])) fail('Malformed link.');
          if (this.links.length >= this.maxLinks) fail('Graph exceeds the link limit.');
          this.links.push({source:f[1], source_orient:f[2], target:f[3], target_orient:f[4], overlap:f[5]});
        } else if (kind === 'P' || kind === 'W') {
          let id, steps, overlap;
          if (kind === 'P') {
            if (f.length < 4 || !f[1]) fail('Malformed path.');
            id = f[1]; overlap = f[3];
            steps = f[2].split(/(?<=[+-])[,;]/).map(s => [s.slice(0,-1), s.slice(-1)]);
          } else {
            if (f.length < 7) fail('Malformed walk.');
            id = f.slice(1,6).join('#');
            steps = [...f[6].matchAll(/([><])([^><]+)/g)].map(m => [m[2], m[1] === '>' ? '+' : '-']);
            if (steps.map(([n,o]) => (o === '+' ? '>' : '<') + n).join('') !== f[6]) fail('Malformed walk steps.');
            overlap = steps.slice(1).map(() => '0M').join(',');
          }
          if (!steps.length || steps.some(([id,o]) => !id || !['+','-'].includes(o)) || this.paths.has(id)) fail('Malformed or duplicate path/walk.');
          this.paths.set(id, {steps, overlap});
        } else this.ignored.set(kind, (this.ignored.get(kind) || 0) + 1);
      }
      finish() {
        if (!this.nodes.size) throw Error('No GFA1 segments found.');
        for (const e of this.links) {
          if (!this.nodes.has(e.source) || !this.nodes.has(e.target)) throw Error('Link references an absent segment.');
          this.nodes.get(e.source).edges.push(e);
          if (e.target !== e.source) this.nodes.get(e.target).edges.push(e);
        }
        for (const path of this.paths.values()) {
          if (path.steps.some(([id]) => !this.nodes.has(id))) throw Error('Path references an absent segment.');
          const lengths = path.steps.map(([id]) => this.nodes.get(id).length);
          const overlaps = path.overlap === '*' ? null : path.overlap.split(',');
          path.length = lengths.length === 1 ? lengths[0] :
            lengths.every(n => n !== null) && overlaps?.length === lengths.length - 1 && overlaps.every(s => /^\d+M$/.test(s)) ?
              lengths.reduce((a,b) => a+b, 0) - overlaps.reduce((n,s) => n+Number(s.slice(0,-1)), 0) : null;
        }
        const graph = {nodes:this.nodes, paths:this.paths, identities:this.identities, linkCount:this.links.length,
          ignored:[...this.ignored].map(([k,n]) => n + ' ' + k + ' records ignored').join('; '), metadata:this.metadata};
        this.links = []; return graph;
      }
    }
    async function load(file, identities, progress = () => {}) {
      const parser = new Parser(identities);
      let stream = file.stream();
      if (/\.gz$/i.test(file.name || '')) {
        if (typeof DecompressionStream === 'undefined') throw Error('Decompress this GFA before loading it in this browser.');
        stream = stream.pipeThrough(new DecompressionStream('gzip'));
      }
      const reader = stream.getReader(), decoder = new TextDecoder(); let tail = '', last = 0;
      try {
        while (true) {
          const chunk = await reader.read();
          tail += decoder.decode(chunk.value || new Uint8Array(), {stream:!chunk.done});
          const lines = tail.split('\n'); tail = lines.pop();
          for (const line of lines) parser.add(line);
          if (parser.line - last > 100000) { last = parser.line; progress('Read ' + last.toLocaleString() + ' GFA records…'); }
          if (chunk.done) { if (tail) parser.add(tail); break; }
        }
      } finally { await reader.cancel(); reader.releaseLock(); }
      progress('Checking segment names, lengths and available sequence fingerprints…');
      const graph = parser.finish();
      for (const node of graph.nodes.values()) if (node.sequence) {
        if (!globalThis.crypto?.subtle) throw Error('Sequence verification requires a current browser with Web Crypto support.');
        const bytes = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(node.sequence));
        const hash = [...new Uint8Array(bytes)].map(x => x.toString(16).padStart(2,'0')).join('');
        const expected = parser.identities.get(node.id).sequence_sha256;
        node.sequenceMismatch = hash !== expected;
        if (node.sequenceMismatch) {
          const alphabet = 'ACGTRYSWKMBDHVN', complement = 'TGCAYRSWMKVHDBN';
          const reverse = [...node.sequence].reverse().map(c => complement[alphabet.indexOf(c)]).join('');
          const reverseBytes = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(reverse));
          node.sequenceMismatch = [...new Uint8Array(reverseBytes)].map(x => x.toString(16).padStart(2,'0')).join('') !== expected;
        }
        node.verified = !node.sequenceMismatch; delete node.sequence;
      }
      return graph;
    }
    function extract(graph, selection, limit = 500, budget = 250000) {
      const seeds = new Set(), owners = new Map(), missing = [], mappings = [], coverage = new Map();
      const add = (id,p) => {
        seeds.add(id); if (!owners.has(id)) owners.set(id, []); if (!owners.get(id).includes(p.id)) owners.get(id).push(p.id);
      };
      for (const p of selection) {
        const path = graph.paths.get(p.id), node = graph.nodes.get(p.id);
        if (path) {
          if (path.length !== null && path.length !== p.length) { missing.push(p.id + ': path length mismatch'); continue; }
          for (const [id] of path.steps) add(id,p);
          if(path.steps.length===1&&graph.nodes.get(path.steps[0][0]).length===p.length)coverage.set(path.steps[0][0],p.coverage);
          mappings.push(p.id + ': exact path name (sequence not verified)');
        } else if (node) {
          if (node.sequenceMismatch) { missing.push(p.id + ': sequence fingerprint mismatch'); continue; }
          if (node.length !== null && node.length !== p.length) { missing.push(p.id + ': segment length mismatch'); continue; }
          add(node.id,p); coverage.set(node.id,p.coverage);
          mappings.push(p.id + ': exact segment name' + (node.verified ? ', sequence verified' : ' (sequence not verified)'));
        } else missing.push(p.id + ': no matching segment/path name');
      }
      const result = {nodes:[], edges:[], missing, mappings, matched:mappings.length, requested:selection.length,
        metadata:graph.metadata, ignored:graph.ignored, complete:true, components:0, visited:0};
      if (!seeds.size) return result;
      if (seeds.size > limit) throw Error(seeds.size + ' selected segments exceed the ' + limit + ' node limit. Raise the limit or select fewer contigs; no selection was dropped.');
      // One BFS per selected connected component; retain actual connecting paths,
      // not the whole component. Connectivity here deliberately ignores orientation.
      const remaining = new Set(seeds), chosen = new Set(seeds), visited = new Set();
      while (remaining.size) {
        const root = remaining.values().next().value, queue = [root], parents = new Map([[root,null]]);
        remaining.delete(root); visited.add(root); result.components++;
        for (let at = 0; at < queue.length; at++) {
          if (!remaining.size) break;
          const id = queue[at];
          for (const edge of graph.nodes.get(id).edges) {
            const next = edge.source === id ? edge.target : edge.source;
            if (visited.has(next)) continue;
            if (visited.size >= budget) { result.complete = false; break; }
            visited.add(next); parents.set(next,id); queue.push(next);
            if (remaining.delete(next)) {
              let cursor = parents.get(next);
              while (cursor !== null && !chosen.has(cursor)) {
                chosen.add(cursor); cursor = parents.get(cursor);
                if (chosen.size > limit) throw Error('Connecting paths exceed the ' + limit + ' node limit. Raise the limit or select fewer contigs; no selection was dropped.');
              }
              if (!remaining.size) break;
            }
          }
          if (!result.complete) break;
        }
        if (!result.complete) break;
      }
      result.visited = visited.size;
      const edges = new Set();
      for (const id of chosen) {
        const n = graph.nodes.get(id), p=graph.identities?.get(id);
        // Context segments can match other report contigs, not only the lasso seeds.
        if(p&&p.length===n.length&&!n.sequenceMismatch&&Number.isFinite(p.coverage)&&p.coverage>=0)coverage.set(id,p.coverage);
        const mapped=coverage.get(id), depth=n.depth??(Number.isFinite(mapped)&&mapped>=0?mapped:null);
        result.nodes.push({id, length:n.length, depth, depthSource:n.depth !== null ? 'GFA depth' : depth!==null ? 'mapped contig' : '',
          selected:seeds.has(id), owners:owners.get(id) || []});
        for (const e of n.edges) if (chosen.has(e.source) && chosen.has(e.target)) edges.add(e);
      }
      result.edges = [...edges];
      return result;
    }
    const flip=o=>o==='+'?'-':'+';
    const reversible=overlap=>overlap==='*'||/^\d+[M=]$/.test(overlap);
    function extendPath(path,target,edges) {
      if(!path.length)return [{id:target,orientation:'+',overlap:''}];
      function candidates(last) {
        const result=[];
        for(const e of edges) {
          if(e.source===last.id&&e.source_orient===last.orientation&&e.target===target)result.push({id:target,orientation:e.target_orient,overlap:e.overlap});
          if(e.target===last.id&&flip(e.target_orient)===last.orientation&&e.source===target){
            if(!reversible(e.overlap))throw Error('Reverse traversal of a complex overlap needs review on the backend. Choose another route.');
            result.push({id:target,orientation:flip(e.source_orient),overlap:e.overlap});
          }
        }
        return [...new Map(result.map(s=>[s.orientation+'\t'+s.overlap,s])).values()];
      }
      let base=path.map(s=>({...s})),choices=candidates(base.at(-1));
      if(!choices.length&&base.length===1){base[0].orientation=flip(base[0].orientation);choices=candidates(base[0]);}
      if(!choices.length)throw Error('Segment '+target+' is not linked directly from path end '+path.at(-1).id+path.at(-1).orientation+'. Include connecting segments in order, or reverse/clear the path.');
      if(choices.length!==1)throw Error('Multiple orientations or overlaps connect these segments. Choose another route or review the GFA on the backend.');
      return [...base,choices[0]];
    }
    function nextSteps(path,edges) {
      if(!path.length)return [];
      const last=path.at(-1).id,neighbors=new Set(),steps=[];
      for(const e of edges){if(e.source===last)neighbors.add(e.target);if(e.target===last)neighbors.add(e.source);}
      for(const id of neighbors){
        try{steps.push(extendPath(path,id,edges).at(-1));}catch(error){/* Only offer unambiguous, supported continuations. */}
      }
      return steps;
    }
    function reversePath(path) {
      if(path.slice(1).some(s=>!reversible(s.overlap)))throw Error('A path with complex overlaps cannot be reversed automatically. Export the TSV for review.');
      return path.map((s,i)=>({id:s.id,orientation:flip(s.orientation),overlap:i<path.length-1?path[i+1].overlap:''})).reverse();
    }
    function possibleRoutes(nodes,edges,{start='',end='',maxRoutes=12,maxSteps=Math.max(2,nodes.length),maxStates=10000}={}) {
      if(!Number.isInteger(maxRoutes)||maxRoutes<1||!Number.isInteger(maxSteps)||maxSteps<2||!Number.isInteger(maxStates)||maxStates<1)throw Error('Invalid route preview limits.');
      const selected=new Set(nodes.filter(n=>n.selected).map(n=>n.id)),ids=new Set(nodes.map(n=>n.id));
      if(start&&!selected.has(start)||end&&!selected.has(end))throw Error('Choose selected segments as route endpoints.');
      const result={routes:[],limited:false,cycles:false,ambiguous:0,explored:0,found:0};
      if(selected.size<2||start&&start===end)return result;
      const adjacent=new Map(),key=(id,orientation)=>JSON.stringify([id,orientation]);
      function add(id,orientation,step){const k=key(id,orientation);if(!adjacent.has(k))adjacent.set(k,new Map());adjacent.get(k).set(JSON.stringify(step),step);}
      for(const e of edges){
        if(!ids.has(e.source)||!ids.has(e.target))continue;
        add(e.source,e.source_orient,{id:e.target,orientation:e.target_orient,overlap:e.overlap});
        if(reversible(e.overlap))add(e.target,flip(e.target_orient),{id:e.source,orientation:flip(e.source_orient),overlap:e.overlap});
      }
      // Distinct orientations are explicit alternatives; contradictory overlaps need review.
      for(const [k,steps]of adjacent){
        const groups=new Map();for(const step of steps.values()){const id=key(step.id,step.orientation);if(!groups.has(id))groups.set(id,[]);groups.get(id).push(step);}
        const supported=[];for(const group of groups.values())if(group.length===1)supported.push(group[0]);else result.ambiguous++;
        adjacent.set(k,supported);
      }
      const starts=start?[start]:[...selected].sort(),queue=[];
      for(const id of starts)for(const orientation of ['+','-'])if(queue.length<maxStates)queue.push([{id,orientation,overlap:''}]);else result.limited=true;
      const found=new Map();
      for(let at=0;at<queue.length;at++){
        const path=queue[at],last=path.at(-1);result.explored++;
        if(path.length>1&&selected.has(last.id)&&(!end||last.id===end)){
          let signature=JSON.stringify(path);
          try{const reverse=JSON.stringify(reversePath(path));if(reverse<signature)signature=reverse;}catch(error){/* Complex overlaps have no automatic reverse. */}
          if(!found.has(signature))found.set(signature,{steps:path,selectedCount:path.filter(s=>selected.has(s.id)).length});
        }
        for(const step of adjacent.get(key(last.id,last.orientation))||[]){
          if(path.some(s=>s.id===step.id)){result.cycles=true;continue;}
          if(path.length>=maxSteps||queue.length>=maxStates){result.limited=true;continue;}
          queue.push([...path,step]);
        }
      }
      const routes=[...found].sort(([ka,a],[kb,b])=>b.selectedCount-a.selectedCount||a.steps.length-b.steps.length||ka.localeCompare(kb)).map(([,route])=>route);
      result.found=routes.length;result.limited||=routes.length>maxRoutes;result.routes=routes.slice(0,maxRoutes);return result;
    }
    function pathText(steps,metadata) {
      return '# metahopper-graph-path\t1\n# metadata\t'+JSON.stringify(metadata)+'\nstep\tsegment\torientation\toverlap_from_previous\tlength_bp\tsequence_sha256\n'+
        steps.map((s,i)=>[i+1,s.id,s.orientation,s.overlap,s.length??'',s.sha256||''].join('\t')).join('\n')+'\n';
    }
    return {Parser, load, extract,extendPath,nextSteps,reversePath,possibleRoutes,pathText};
  }
  function workerMain(core) {
    let graph = null;
    self.onmessage = async event => {
      const request = event.data;
      try {
        if (request.type === 'load') {
          graph = null;
          graph = await core.load(request.file, request.identities, text => self.postMessage({type:'progress',text}));
          self.postMessage({type:'loaded', name:request.file.name, nodes:graph.nodes.size, links:graph.linkCount});
        } else {
          if (!graph) throw Error('Load a GFA graph first.');
          self.postMessage({type:'result', requestId:request.requestId, result:core.extract(graph, request.selection, request.limit)});
        }
      } catch (error) { self.postMessage({type:'error',requestId:request.requestId,text:error.message}); }
    };
  }
  function mount({points, getSelection,savedGraph=null,identity={}}) {
    const $ = id => document.getElementById(id), dialog = $('graphDialog'), stage = $('graphStage'), tip = $('graphTip');
    let worker = null, loaded = false, snapshot = [], requestId = 0, currentResult = null, svg = null, group = null, drag = null;
    let transform = {x:0,y:0,k:1}, bounds = null, source = '',chosenPath=[];
    let displayedNodes=new Map(),routePreviews=[];
    const sources=savedGraph?.graphs||(savedGraph?.gfa?[savedGraph]:[]);
    const sourceMembers=new Map(sources.map(g=>[g,new Set(g.mapped_contigs||[])]));
    let activeSource=null;
    const message = text => { $('graphStatus').textContent = text; };
    const element = (tag, attrs = {}, text) => {
      const node = document.createElementNS('http://www.w3.org/2000/svg', tag);
      for (const [k,v] of Object.entries(attrs)) node.setAttribute(k,String(v));
      if (text !== undefined) node.textContent = text;
      return node;
    };
    $('graphSourceLabel').hidden=sources.length<2;
    for(let i=0;i<sources.length;i++){const option=document.createElement('option');option.value=String(i);option.textContent=sources[i].name;$('graphSource').append(option);}
    function chooseSource(index){activeSource=sources[index];$('graphSource').value=String(index);if(activeSource)loadFile(new File([activeSource.gfa],activeSource.name));}
    $('graphSource').onchange=()=>chooseSource(Number($('graphSource').value));
    function apply() {
      group?.setAttribute('transform','translate(' + transform.x + ' ' + transform.y + ') scale(' + transform.k + ')');
      if(group)for(const node of group.querySelectorAll('[data-segment]')){
        const body=node.querySelector('rect'),hit=node.querySelector('[data-segment-hit]');
        const width=Math.max(Number(body.getAttribute('width')),24/transform.k),height=Math.max(16,28/transform.k);
        hit.setAttribute('x',-width/2);hit.setAttribute('y',-height/2);hit.setAttribute('width',width);hit.setAttribute('height',height);
      }
    }
    function fit() {
      if (!bounds || !svg) return;
      const w = stage.clientWidth || 1000, h = svg.clientHeight || 500;
      transform.k = Math.min(2,(w-40)/Math.max(1,bounds.w),(h-40)/Math.max(1,bounds.h));
      transform.x = (w-bounds.w*transform.k)/2 - bounds.x*transform.k;
      transform.y = (h-bounds.h*transform.k)/2 - bounds.y*transform.k; apply();
    }
    function save(name,blob){const a=document.createElement('a'),url=URL.createObjectURL(blob);a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),5000);}
    function pathSummary(error='') {
      for(const id of ['graphPathUndo','graphPathClear','graphPathReverse','graphPathTsv'])$(id).disabled=!chosenPath.length;
      const route=chosenPath.map(s=>s.id+s.orientation).join(' → ');
      $('graphPathStatus').textContent=error?(error+(route?' Current path: '+route:'')):(route||'Click a segment to start, then follow directly linked segments, including gray connectors.');
      const next=currentResult?V2Graph.core.nextSteps(chosenPath,currentResult.edges):[],nextIds=new Set(next.map(s=>s.id));
      const controls=$('graphPathNext');controls.replaceChildren();controls.hidden=!chosenPath.length;
      if(chosenPath.length){
        const label=document.createElement('span');
        label.textContent=next.length?'Next linked segments:':'No unambiguous continuation at this end. Reverse the path to try its other end, or clear it.';
        controls.append(label);
        for(const step of next){
          const button=document.createElement('button'),node=displayedNodes.get(step.id);
          button.textContent=step.id+step.orientation+(node?.length!==null&&node?.length!==undefined?' · '+node.length.toLocaleString()+' bp':'');
          button.setAttribute('data-next-segment',step.id);button.onclick=()=>choose(step.id);controls.append(button);
        }
      }
      if(group)for(const node of group.querySelectorAll('[data-segment]')) {
        const id=node.getAttribute('data-segment'),selected=chosenPath.some(s=>s.id===id),available=nextIds.has(id),rect=node.querySelector('rect');
        rect.setAttribute('stroke',selected?'#258bd2':available?'#36b68a':'#314853');rect.setAttribute('stroke-width',selected||available?'3':'1');rect.setAttribute('vector-effect','non-scaling-stroke');
        node.setAttribute('aria-label','Segment '+id+(selected?', in chosen path':'')+(available?', valid next segment':'')+'. Add to path');
        node.querySelector('[data-path-order]').textContent=chosenPath.flatMap((s,i)=>s.id===id?[(i+1)+(s.orientation==='+'?' →':' ←')]:[]).join(', ');
      }
      const edgeKey=(a,ao,b,bo,overlap)=>JSON.stringify([a,ao,b,bo,overlap]),used=new Set();
      for(let i=1;i<chosenPath.length;i++){
        const a=chosenPath[i-1],b=chosenPath[i];used.add(edgeKey(a.id,a.orientation,b.id,b.orientation,b.overlap));
        if(b.overlap==='*'||/^\d+[M=]$/.test(b.overlap))used.add(edgeKey(b.id,b.orientation==='+'?'-':'+',a.id,a.orientation==='+'?'-':'+',b.overlap));
      }
      if(group)for(const edge of group.querySelectorAll('[data-graph-edge]')){
        const selected=used.has(edge.getAttribute('data-graph-edge'));edge.setAttribute('stroke',selected?'#258bd2':'#879aa5');edge.setAttribute('stroke-width',selected?'4':'2');edge.setAttribute('vector-effect','non-scaling-stroke');
      }
      for(const button of $('graphRouteList').querySelectorAll('[data-route-index]'))button.setAttribute('aria-pressed',String(JSON.stringify(routePreviews[Number(button.getAttribute('data-route-index'))]?.steps)===JSON.stringify(chosenPath)));
    }
    function showRoutes(){
      const nodes=[...displayedNodes.values()],selected=nodes.filter(n=>n.selected),edges=(currentResult?.edges||[]).filter(e=>displayedNodes.has(e.source)&&displayedNodes.has(e.target));
      $('graphRouteList').replaceChildren();routePreviews=[];
      if(selected.length<2){$('graphRouteSummary').textContent='Select at least two contigs to compare routes between their segments.';return;}
      if($('graphRouteStart').value&&$('graphRouteStart').value===$('graphRouteEnd').value){$('graphRouteSummary').textContent='Choose different start and end segments.';return;}
      const result=V2Graph.core.possibleRoutes(nodes,edges,{start:$('graphRouteStart').value,end:$('graphRouteEnd').value});
      routePreviews=result.routes;
      const a=displayedNodes.get($('graphRouteStart').value),b=displayedNodes.get($('graphRouteEnd').value);
      const empty=a&&b&&a.component!==b.component?'These segments are in separate components; no link connects them in this view.':result.ambiguous?'Some links have conflicting overlaps and need review.':'No continuous route was found. A route must enter and leave each intermediate segment through opposite ends.';
      $('graphRouteSummary').textContent=(result.routes.length?'Select a route below to highlight it and use it as your path.':empty)+
        (result.limited?' Preview limit reached; choose Start and End to narrow the search.':'')+
        (result.cycles?' Loops are present; previews visit each segment once.':'')+
        (result.ambiguous?' Links with conflicting overlaps require manual review.':'');
      if(!result.routes.length&&result.limited)$('graphRouteSummary').textContent='No route found within the preview limits. Choose Start and End to narrow the search.';
      result.routes.forEach((route,index)=>{
        const button=document.createElement('button');button.type='button';button.className='graph-route';button.setAttribute('data-route-index',index);button.setAttribute('aria-pressed','false');
        const label=document.createElement('strong');label.textContent=route.steps.map(s=>s.id).join(' → ');
        const detail=document.createElement('span');detail.textContent=route.selectedCount+' of '+selected.length+' selected segments · directions '+route.steps.map(s=>s.orientation==='+'?'→':'←').join(' ');
        button.title=route.steps.map(s=>s.id+s.orientation).join(' → ');button.append(label,detail);button.onclick=()=>{chosenPath=route.steps.map(s=>({...s}));pathSummary();};$('graphRouteList').append(button);
      });
      pathSummary();
    }
    function choose(id) {
      if(!currentResult)return;
      try{chosenPath=V2Graph.core.extendPath(chosenPath,id,currentResult.edges);pathSummary();}catch(error){pathSummary(error.message);}
    }
    function clear() { currentResult=null;displayedNodes.clear();routePreviews=[];$('graphRouteList').replaceChildren();$('graphRouteSummary').textContent='';$('graphComponent').disabled=true;stage.replaceChildren();tip.hidden=true;bounds=null;svg=null;group=null;$('graphDownload').disabled=true;pathSummary(); }
    function request() {
      chosenPath=[];clear(); $('graphMapping').textContent = ''; if (!loaded) return;
      message('Finding connecting paths for ' + snapshot.length + ' selected contigs…');
      worker.postMessage({type:'extract',requestId:++requestId,selection:snapshot,limit:Number($('graphLimit').value) || 500});
    }
    function render(result, active='all') {
      clear(); currentResult=result;
      $('graphMapping').textContent = result.mappings.concat(result.missing).join('\n');
      const details = [source + ': ' + result.matched + '/' + result.requested + ' contigs mapped.'];
      if (!result.nodes.length) {
        message(details.join(' ') + ' No matching segments to display. Use the graph from this exact preliminary assembly.');
        return;
      }
      if (!result.complete) details.push('Search reached 250,000 segments; connectivity is unresolved for some selected segments. Missing paths are not evidence of disconnection.');
      else if (result.components > 1) details.push('Mapped selection spans ' + result.components + ' disconnected components; no path connects those components in the loaded graph.');
      else details.push('Mapped selected segments are connected in the loaded graph.');
      if (result.metadata) details.push(result.metadata);
      if (result.ignored) details.push(result.ignored + '.');
      const nodes = new Map(result.nodes.map(n => [n.id,{...n,adj:[]}])), seen = new Set();
      for (const e of result.edges) { nodes.get(e.source).adj.push(e.target); nodes.get(e.target).adj.push(e.source); }
      let top = 35, component = 0; const components=[];
      const maxLength = Math.max(1,...result.nodes.map(n => n.length || 0));
      for (const root of nodes.values()) {
        if (seen.has(root.id)) continue;
        const queue = [[root.id,0]], layers = []; seen.add(root.id);
        for (let at=0; at<queue.length; at++) {
          const [id,level] = queue[at]; (layers[level] ||= []).push(nodes.get(id));
          for (const other of nodes.get(id).adj) if (!seen.has(other)) { seen.add(other); queue.push([other,level+1]); }
        }
        const height = Math.max(85,...layers.map(layer => layer.length*60));
        let left = 20;
        for (const layer of layers) {
          const width = Math.max(...layer.map(n => Math.max(n.length === null ? 20 : 240*n.length/maxLength, n.id.length*6, 1)));
          layer.forEach((n,i) => { n.x=left+width/2; n.y=top+(i+.5)*height/layer.length; n.width=n.length===null?20:Math.max(.5,240*n.length/maxLength); });
          left += width+75;
        }
        const members=layers.flat(); for(const n of members)n.component=component;
        components.push(members); component++; top += height+50;
      }
      const choice=document.createElement('option');choice.value='all';choice.textContent='All components ('+components.length+')';
      $('graphComponent').replaceChildren(choice,...components.map((members,i)=>{
        const option=document.createElement('option');option.value=String(i);option.textContent='Component '+(i+1)+' · '+members.length+' segments';return option;
      }));
      if(active!=='all'&&!components[Number(active)])active='all';
      $('graphComponent').value=active;$('graphComponent').disabled=false;
      const shownNodes=[...nodes.values()].filter(n=>active==='all'||n.component===Number(active)), shownIds=new Set(shownNodes.map(n=>n.id));
      displayedNodes=new Map(shownNodes.map(n=>[n.id,n]));
      for(const id of ['graphRouteStart','graphRouteEnd']){
        const any=document.createElement('option');any.value='';any.textContent='Any selected segment';
        $(id).replaceChildren(any,...shownNodes.filter(n=>n.selected).map(n=>{const option=document.createElement('option');option.value=n.id;option.textContent=n.id;return option;}));$(id).value='';
      }
      const connectors=shownNodes.filter(n=>!n.selected).length;
      details.push(shownNodes.length+' segments displayed, including '+connectors+' connecting '+(connectors===1?'segment':'segments')+'.');
      if(active!=='all')details.push('Showing component '+(Number(active)+1)+' of '+components.length+' displayed groups.');
      message(details.join(' '));
      const minX=Math.min(...shownNodes.map(n=>n.x-Math.max(n.width/2,n.id.length*3)-15)), minY=Math.min(...shownNodes.map(n=>n.y-25));
      bounds={x:minX,y:minY,w:Math.max(...shownNodes.map(n=>n.x+Math.max(n.width/2,n.id.length*3)+15))-minX,h:Math.max(...shownNodes.map(n=>n.y+40))-minY};
      const w = stage.clientWidth || 1000, h = Math.max(240,Math.min(500,innerHeight*.55));
      svg = element('svg',{viewBox:'0 0 '+w+' '+h,role:'img','aria-label':'Selected contigs and connecting GFA segments'});
      group = element('g'); svg.append(group); stage.append(svg);
      for (const e of result.edges) {
        if(!shownIds.has(e.source)||!shownIds.has(e.target))continue;
        const a=nodes.get(e.source), b=nodes.get(e.target), ax=a.x+(e.source_orient==='+'?a.width/2:-a.width/2), bx=b.x+(e.target_orient==='+'?-b.width/2:b.width/2);
        const d=a===b?'M '+ax+' '+a.y+' C '+(ax+45)+' '+(a.y-55)+' '+(bx-45)+' '+(b.y-55)+' '+bx+' '+b.y:
          'M '+ax+' '+a.y+' C '+(ax+(e.source_orient==='+'?45:-45))+' '+a.y+' '+(bx+(e.target_orient==='+'?-45:45))+' '+b.y+' '+bx+' '+b.y;
        const path=element('path',{d,fill:'none',stroke:'#879aa5','stroke-width':2,'data-graph-edge':JSON.stringify([e.source,e.source_orient,e.target,e.target_orient,e.overlap])});
        path.append(element('title',{},e.source+e.source_orient+' → '+e.target+e.target_orient+'; overlap '+e.overlap)); group.append(path);
      }
      for (const n of shownNodes) {
        const node = element('g',{'data-segment':n.id,transform:'translate('+n.x+' '+n.y+')',role:'button',tabindex:0,'aria-label':'Add '+n.id+' to path'});
        node.append(element('rect',{x:-n.width/2,y:-8,width:n.width,height:16,rx:3,fill:n.selected?'#c57a30':'#98a9b4',stroke:'#314853'}));
        node.append(element('rect',{'data-segment-hit':'',x:-n.width/2,y:-14,width:n.width,height:28,fill:'transparent','pointer-events':'all'}));
        node.append(element('text',{x:0,y:27,'text-anchor':'middle',fill:'var(--ink)','font-size':12},n.id));
        node.append(element('text',{'data-path-order':'',x:0,y:-14,'text-anchor':'middle',fill:'#258bd2','font-size':11}));
        node.onkeydown=event=>{if(event.key==='Enter'||event.key===' '){event.preventDefault();choose(n.id);}};
        node.onpointermove = event => {
          tip.textContent = n.id+'\nLength: '+(n.length===null?'unknown':n.length.toLocaleString()+' bp')+
            '\nCoverage: '+(Number.isFinite(n.depth)?n.depth.toFixed(2)+'× ('+n.depthSource+')':'unavailable — no GFA depth or matching mapped report contig')+
            '\n'+(n.selected?'Selected contigs: '+n.owners.join(', '):'Connecting segment');
          tip.hidden=false; tip.style.left=Math.max(4,Math.min(event.clientX+12,innerWidth-(tip.offsetWidth||320)-12))+'px';
          tip.style.top=Math.max(4,Math.min(event.clientY+12,innerHeight-(tip.offsetHeight||120)-12))+'px';
        };
        node.onpointerleave = () => { tip.hidden=true; }; group.append(node);
      }
      svg.addEventListener('wheel',event => {
        event.preventDefault(); tip.hidden=true;
        const rect=svg.getBoundingClientRect(), x=(event.clientX-rect.left)*w/rect.width, y=(event.clientY-rect.top)*h/rect.height;
        const next=Math.max(.005,Math.min(100,transform.k*Math.exp(-Math.max(-300,Math.min(300,event.deltaY))*.002))), ratio=next/transform.k;
        transform.x=x-(x-transform.x)*ratio; transform.y=y-(y-transform.y)*ratio; transform.k=next; apply();
      },{passive:false});
      svg.onpointerdown=event => { if(event.button!==0)return;drag={x:event.clientX,y:event.clientY,tx:transform.x,ty:transform.y,node:event.target.closest('[data-segment]')?.getAttribute('data-segment'),moved:false};svg.setPointerCapture(event.pointerId);tip.hidden=true; };
      svg.onpointermove=event => { if(!drag)return;const r=svg.getBoundingClientRect();transform.x=drag.tx+(event.clientX-drag.x)*w/r.width;transform.y=drag.ty+(event.clientY-drag.y)*h/r.height;apply(); };
      svg.onpointerup=event => {if(drag&&Math.hypot(event.clientX-drag.x,event.clientY-drag.y)<4&&drag.node)choose(drag.node);drag=null;};
      svg.onpointercancel=()=>{drag=null;};
      $('graphDownload').disabled=false;fit();showRoutes();pathSummary();
    }
    $('showGraph').onclick=() => {
      snapshot=getSelection().map(p => ({id:p.id,length:p.length,coverage:p.coverage}));
      if (!snapshot.length) return;
      dialog.showModal();
      const score=graph=>snapshot.filter(p=>sourceMembers.get(graph).has(p.id)).length;
      const best=sources.reduce((a,g,i)=>score(g)>score(sources[a])?i:a,0);
      if(sources.length&&sources[best]!==activeSource)chooseSource(best);
      else if(loaded)request();
      else message('No saved graph is available in this report. Refresh the completed report on the server to include its assembly graph.');
    };
    function loadFile(file) {
      if(!file)return;
      worker?.terminate();worker=null;loaded=false;source='';chosenPath=[];clear();$('graphMapping').textContent='';
      if(typeof Worker==='undefined'){message('Local graph loading requires browser Web Worker support.');return;}
      try {
        const url=URL.createObjectURL(new Blob(['('+workerMain.toString()+')(('+graphCore.toString()+')());'],{type:'text/javascript'}));
        worker=new Worker(url); URL.revokeObjectURL(url);
        worker.onmessage=event => {
          const reply=event.data;
          if(reply.type==='progress')message(reply.text);
          else if(reply.type==='error'){clear();message(reply.text);}
          else if(reply.type==='loaded'){loaded=true;source=reply.name+' ('+reply.nodes.toLocaleString()+' segments, '+reply.links.toLocaleString()+' links)';request();}
          else if(reply.type==='result'&&reply.requestId===requestId)render(reply.result);
        };
        worker.onerror=() => { loaded=false;chosenPath=[];clear();message('Graph worker failed. Try a current browser.'); };
        message('Reading '+file.name+' locally…');
        worker.postMessage({type:'load',file,identities:points.map(p => ({id:p.id,length:p.length,coverage:p.coverage,sequence_sha256:p.sequence_sha256}))});
      } catch(error){message('Could not start the local graph reader: '+error.message);}
    }
    $('graphComponent').onchange=()=>{if(currentResult){chosenPath=[];render(currentResult,$('graphComponent').value);}};
    $('graphLimit').onchange=request; $('graphFit').onclick=fit;
    $('graphRouteStart').onchange=showRoutes;$('graphRouteEnd').onchange=showRoutes;
    $('graphPathUndo').onclick=()=>{chosenPath.pop();pathSummary();};
    $('graphPathClear').onclick=()=>{chosenPath=[];pathSummary();};
    $('graphPathReverse').onclick=()=>{try{chosenPath=V2Graph.core.reversePath(chosenPath);pathSummary();}catch(error){pathSummary(error.message);}};
    $('graphPathTsv').onclick=()=>{
      if(!chosenPath.length||!loaded)return;
      const steps=chosenPath.map(step=>({...step,length:displayedNodes.get(step.id)?.length,sha256:''}));
      const metadata={schema:'metahopper-graph-path-1',...identity,source_graph:activeSource.name,source_sha256:activeSource.source_sha256};
      save('metahopper_graph_path.tsv',new Blob([V2Graph.core.pathText(steps,metadata)],{type:'text/tab-separated-values;charset=utf-8'}));
      pathSummary('Exported '+steps.length+' ordered segments. Generate FASTA on the server with metahopper_export.py -i RUN --path metahopper_graph_path.tsv -o path.fasta.');
    };
    $('closeGraph').onclick=() => { dialog.close();tip.hidden=true; };
    dialog.addEventListener('close',() => {tip.hidden=true;});
    $('graphDownload').disabled=true;
    $('graphDownload').onclick=() => {
      if(!svg)return;
      const copy=svg.cloneNode(true), style=element('style',{},'text{fill:#16222b;font-family:system-ui,sans-serif}');
      copy.setAttribute('xmlns','http://www.w3.org/2000/svg');copy.prepend(style);
      const a=document.createElement('a'),url=URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(copy)],{type:'image/svg+xml'}));
      a.href=url;a.download='metahopper_selected_graph.svg';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
    };
    return {open:$('showGraph').onclick};
  }
  return {core:graphCore(),mount};
})();
if(typeof module!=='undefined')module.exports=V2Graph;
