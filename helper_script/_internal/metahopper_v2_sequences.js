/* Local sequence files are read on demand; they are never embedded or uploaded. */
'use strict';
const V2Sequences = (() => {
  function sequenceCore() {
    const alphabet='ACGTRYSWKMBDHVN', complement='TGCAYRSWMKVHDBN';
    const reverse=seq=>[...seq].reverse().map(c=>complement[alphabet.indexOf(c)]).join('');
    async function sha(seq) {
      if(!globalThis.crypto?.subtle)throw Error('Sequence verification needs a current browser with Web Crypto support.');
      return [...new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(seq)))].map(n=>n.toString(16).padStart(2,'0')).join('');
    }
    async function lines(file,consume) {
      let stream=file.stream();
      if(/\.gz$/i.test(file.name||'')) {
        if(typeof DecompressionStream==='undefined')throw Error('Decompress this file before loading it in this browser.');
        stream=stream.pipeThrough(new DecompressionStream('gzip'));
      }
      const reader=stream.getReader(),decoder=new TextDecoder();let tail='';
      try {
        while(true) {
          const chunk=await reader.read();tail+=decoder.decode(chunk.value||new Uint8Array(),{stream:!chunk.done});
          const parts=tail.split('\n');tail=parts.pop();for(const line of parts)await consume(line.replace(/\r$/,''));
          if(chunk.done){if(tail)await consume(tail.replace(/\r$/,''));break;}
        }
      } finally { await reader.cancel();reader.releaseLock(); }
    }
    async function readFasta(file,wanted,{collect=true,requireAll=true}={}) {
      const found=new Map(),seen=new Set();let id=null,parts=[],invalid=false;
      async function finish() {
        if(id===null)return;
        if(invalid)throw Error('Invalid DNA sequence in '+id+'.');
        if(!wanted.has(id))return;
        const seq=parts.join(''),expected=wanted.get(id);
        if(!seq)throw Error('Empty FASTA record: '+id);
        if(expected.length!==undefined&&expected.length!==null&&seq.length!==expected.length)throw Error('FASTA length differs from the report: '+id);
        if(expected.sequence_sha256&&await sha(seq)!==expected.sequence_sha256)throw Error('FASTA sequence differs from the report: '+id);
        found.set(id,collect?seq:true);
      }
      await lines(file,async line=>{
        if(!line.trim())return;
        if(line.startsWith('>')) {
          await finish();id=line.slice(1).trim().split(/\s+/)[0];parts=[];invalid=false;
          if(!id||seen.has(id))throw Error('Empty or duplicate FASTA identifier: '+id);seen.add(id);
        } else {
          if(id===null)throw Error('Sequence before the first FASTA header.');
          const seq=line.trim().toUpperCase();if(!/^[ACGTRYSWKMBDHVN]+$/.test(seq))invalid=true;
          if(wanted.has(id))parts.push(seq);
        }
      });await finish();
      if(requireAll) {
        const missing=[...wanted.keys()].filter(id=>!found.has(id));
        if(missing.length)throw Error(missing.length+' requested sequence(s) missing from the FASTA, including '+missing.slice(0,3).join(', ')+'. No partial export was made.');
      }
      return found;
    }
    async function readGfa(file,wanted) {
      const found=new Map(),seen=new Set();
      await lines(file,line=>{
        if(!line.startsWith('S\t'))return;
        const f=line.split('\t'),id=f[1];if(!wanted.has(id))return;
        if(seen.has(id))throw Error('Duplicate GFA segment: '+id);seen.add(id);
        const seq=(f[2]||'').toUpperCase();if(seq==='*')return;
        if(!/^[ACGTRYSWKMBDHVN]+$/.test(seq))throw Error('Invalid GFA sequence: '+id);
        const expected=wanted.get(id);
        if(expected.length!==undefined&&expected.length!==null&&seq.length!==expected.length)throw Error('GFA segment length changed: '+id);
        found.set(id,seq);
      });return found;
    }
    const wrap=seq=>seq.match(/.{1,80}/g).join('\n');
    function assemble(steps,sequences) {
      let result='',previous='';
      for(let i=0;i<steps.length;i++) {
        const step=steps[i],source=sequences.get(step.id);
        if(!source)throw Error('Sequence unavailable for '+step.id+'. Load a segment FASTA or export the path TSV.');
        const seq=step.orientation==='-'?reverse(source):source;
        if(i) {
          if(!/^\d+[M=]$/.test(step.overlap))throw Error('Path overlap '+step.overlap+' cannot be joined safely. Export the TSV for review.');
          const overlap=Number(step.overlap.slice(0,-1));
          if(overlap>Math.min(previous.length,seq.length)||overlap&&(previous.slice(-overlap)!==seq.slice(0,overlap)))throw Error('Sequences disagree at the overlap before '+step.id+'. No joined FASTA was exported.');
          result+=seq.slice(overlap);
        } else result=seq;
        previous=seq;
      }
      if(!result)throw Error('Select a graph path first.');return result;
    }
    const crcTable=Array.from({length:256},(_,n)=>{for(let k=0;k<8;k++)n=(n>>>1)^((n&1)?0xedb88320:0);return n>>>0;});
    function crc32(bytes){let crc=0xffffffff;for(const b of bytes)crc=(crc>>>8)^crcTable[(crc^b)&255];return (crc^0xffffffff)>>>0;}
    function zip(entries) {
      if(entries.length>65535)throw Error('Too many bin files for this ZIP format.');
      const blocks=[],central=[],names=new Set();let offset=0,centralSize=0;
      for(const [name,text] of entries) {
        if(names.has(name)||name.startsWith('/')||name.split('/').includes('..')||name.includes('\\'))throw Error('Invalid ZIP filename.');names.add(name);
        const filename=new TextEncoder().encode(name),content=new TextEncoder().encode(text),crc=crc32(content);
        if(content.length+offset+filename.length+30>0xffffffff)throw Error('Export exceeds the 4 GB ZIP limit. Export fewer bins at a time.');
        const local=new Uint8Array(30),l=new DataView(local.buffer);l.setUint32(0,0x04034b50,true);l.setUint16(4,20,true);l.setUint16(6,0x800,true);l.setUint16(12,33,true);l.setUint32(14,crc,true);l.setUint32(18,content.length,true);l.setUint32(22,content.length,true);l.setUint16(26,filename.length,true);
        const directory=new Uint8Array(46),d=new DataView(directory.buffer);d.setUint32(0,0x02014b50,true);d.setUint16(4,20,true);d.setUint16(6,20,true);d.setUint16(8,0x800,true);d.setUint16(14,33,true);d.setUint32(16,crc,true);d.setUint32(20,content.length,true);d.setUint32(24,content.length,true);d.setUint16(28,filename.length,true);d.setUint32(42,offset,true);
        blocks.push(local,filename,content);central.push(directory,filename);offset+=local.length+filename.length+content.length;centralSize+=directory.length+filename.length;
      }
      if(offset+centralSize+22>0xffffffff)throw Error('Export exceeds the 4 GB ZIP limit.');
      const end=new Uint8Array(22),e=new DataView(end.buffer);e.setUint32(0,0x06054b50,true);e.setUint16(8,entries.length,true);e.setUint16(10,entries.length,true);e.setUint32(12,centralSize,true);e.setUint32(16,offset,true);
      return new Blob([...blocks,...central,end],{type:'application/zip'});
    }
    function binZip(manifest,tsv,sequences) {
      const groups=new Map(),entries=[];manifest={...manifest,bins:[]};
      for(const [id,label]of Object.entries(manifest.assignments)) {if(!groups.has(label))groups.set(label,[]);groups.get(label).push(id);}
      if(!groups.size)throw Error('Save a bin before exporting FASTAs.');
      for(const [i,[label,members]]of [...groups].sort(([a],[b])=>a.localeCompare(b)).entries()) {
        members.sort();const safe=label.normalize('NFKD').replace(/[^A-Za-z0-9._-]+/g,'_').replace(/^\.+/,'').slice(0,80)||'bin';
        const name='bins/'+String(i+1).padStart(4,'0')+'_'+safe+'.fasta';manifest.bins.push({label,members,file:name});
        entries.push([name,members.map(id=>{if(!sequences.has(id))throw Error('Sequence missing for '+id+'. No partial export was made.');return '>'+id+'\n'+wrap(sequences.get(id))+'\n';}).join('')]);
      }
      entries.push(['selection.json',JSON.stringify(manifest,null,2)+'\n'],['assignments.tsv',tsv]);return zip(entries);
    }
    return {sha,reverse,lines,readFasta,readGfa,wrap,assemble,zip,crc32,binZip};
  }
  function workerMain(core) {
    self.onmessage=async event=>{
      const r=event.data;
      try {
        const found=await core.readFasta(r.file,new Map(r.wanted),{collect:r.type==='export',requireAll:r.type==='export'});
        self.postMessage({id:r.id,found:[...found]});
      }catch(error){self.postMessage({id:r.id,error:error.message});}
    };
  }
  function mount({data,getAssignments,getBaseline,status,download}) {
    const $=id=>document.getElementById(id),core=sequenceCore();let file=null,ready=false,busy=false,worker=null,serial=0;
    const identities=new Map(data.points.map(p=>[p.id,p]));
    async function read(wanted,collect) {
      if(typeof Worker==='undefined')throw Error('Local FASTA loading needs browser Web Worker support.');
      if(!worker){const url=URL.createObjectURL(new Blob(['('+workerMain.toString()+')(('+sequenceCore.toString()+')());'],{type:'text/javascript'}));worker=new Worker(url);URL.revokeObjectURL(url);}
      const id=++serial;
      return new Promise((resolve,reject)=>{worker.onmessage=e=>{if(e.data.id!==id)return;e.data.error?reject(Error(e.data.error)):resolve(new Map(e.data.found));};worker.onerror=()=>{worker?.terminate();worker=null;reject(Error('Local FASTA reader failed. Try a smaller file or a current browser.'));};worker.postMessage({id,type:collect?'export':'validate',file,wanted:[...wanted].map(([id,p])=>[id,{length:p.length,sequence_sha256:p.sequence_sha256}])});});
    }
    function update(){for(const id of ['loadAssembly','exportFasta','exportCompleteFasta'])$(id).disabled=busy||(id!=='loadAssembly'&&!ready);}
    $('loadAssembly').onclick=()=>$('assemblyFile').click();
    $('assemblyFile').onchange=async()=>{
      const selected=$('assemblyFile').files?.[0];if(!selected||busy)return;
      busy=true;ready=false;file=selected;update();$('assemblyStatus').textContent='Checking '+file.name+' against report sequence fingerprints…';
      try{const found=await read(identities,false);if(!found.size)throw Error('No report contig IDs match this FASTA. Use the assembly from this run.');ready=true;$('assemblyStatus').textContent=file.name+': '+found.size.toLocaleString()+' / '+identities.size.toLocaleString()+' report contigs verified. Files stay on this computer.';}
      catch(error){file=null;$('assemblyStatus').textContent=error.message;}finally{busy=false;update();}
    };
    async function exportBins(complete) {
      if(busy||!ready)return;const assignments=getAssignments(complete),groups=V2.groups(assignments);
      if(!groups.length){status('Save a bin before exporting FASTAs.');return;}
      busy=true;update();status('Reading bin sequences from the local FASTA…');
      try {
        const wanted=new Map(Object.keys(assignments).map(id=>[id,identities.get(id)])),sequences=await read(wanted,true);
        const manifest=V2.selection(data,assignments,getBaseline());
        download(complete?'metahopper_complete_bins.zip':'metahopper_saved_bins.zip',core.binZip(manifest,V2.exportText(data,assignments,getBaseline()),sequences));status('Exported '+groups.length+' bins as FASTAs, with their assignment TSV and manifest.');
      }catch(error){status('FASTA export failed: '+error.message);}finally{busy=false;update();}
    }
    $('exportFasta').onclick=()=>exportBins(false);$('exportCompleteFasta').onclick=()=>exportBins(true);update();
    return {getFile:()=>ready?file:null};
  }
  return {core:sequenceCore(),factory:sequenceCore,mount};
})();
if(typeof module!=='undefined')module.exports=V2Sequences;
