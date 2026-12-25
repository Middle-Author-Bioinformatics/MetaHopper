"""Current run layout, with read compatibility for earlier curation runs."""
import json
import gzip
import shutil
from pathlib import Path


def state_path(root):
    root=Path(root)
    return root/'v2_run.json' if (root/'v2_run.json').is_file() else root/'run.json'


def state(root):
    return json.loads(state_path(root).read_text())


def is_curation(root):
    root=Path(root)
    if (root/'v2_run.json').is_file(): return True
    try: return state(root).get('workflow')=='curation'
    except (OSError,ValueError): return False


def analysis_root(root):
    root=Path(root)
    return root/'initial' if (root/'v2_run.json').is_file() else root


def binning_work(root):
    root=Path(root)
    return run_path(root,'work/binning') if not (root/'v2_run.json').is_file() else root/'binning'


def bins_directory(root,rank='genus',stage='final'):
    root=Path(root)
    try:
        record=state(root)
        flat=record.get('workflow')=='curation'
    except (OSError,ValueError):flat=False
    expansion=root/'expansion_run.json'
    if expansion.is_file():flat=flat or json.loads(expansion.read_text()).get('flat_layout',False)
    if stage=='preliminary' and (flat or modern(root)):
        return run_path(root,'work/preliminary_bins')/rank
    if flat or modern(root):
        return root/'bins'/('curated' if rank=='curated' else 'spraynpray/'+rank)
    return (root/'final' if stage=='final' else root)/'bins'/rank


def modern(root):
    return (Path(root) / 'intermediate_files/layout.json').is_file()


def initialize(root):
    """Use the tidy layout for new runs; retain the saved layout for existing runs."""
    root=Path(root)
    if modern(root) or any((root/name).exists() for name in ('run.json','v2_run.json','expansion_run.json','standalone_inputs.json')):
        return
    directory=root/'intermediate_files';directory.mkdir(parents=True,exist_ok=True)
    (directory/'layout.json').write_text(json.dumps({'schema':'metahopper-layout-1'})+'\n')


def run_path(root, relative):
    """Resolve shared logical paths for current and historical output layouts."""
    root,relative=Path(root),Path(relative)
    if relative==Path('preliminary'):
        return root/'intermediate_files' if modern(root) else root
    if not modern(root):return root/relative
    parts=relative.parts
    if parts and parts[0]=='phyloflash' and (root/'run.json').is_file():
        if state(root).get('workflow')=='phyloflash_only':return root/relative
    if parts and parts[0]=='final':
        parts=parts[1:]
        if parts and parts[0]=='assembly':
            parts=parts[1:]
            if parts and parts[0]=='consolidated_contigs.fasta':parts=('assembly.fasta',*parts[1:])
        if parts and parts[0]=='bins' and not any((root/name).is_file() for name in ('expansion_run.json','standalone_inputs.json')):
            parts=('bins','spraynpray',*parts[1:])
        return root.joinpath(*parts)
    working={'work','logs','qc','megahit','assembly','classification','binarena','diamond','reassembly','phyloflash','host_filter','host_filtering','recruited_reads','matched_nr','nr_subset','versions','selection','scg','pipeline.lock','pipeline_status.json','pipeline.log','postprocess_status.json','postprocess.log'}
    return root/'intermediate_files'/relative if parts and parts[0] in working else root/relative


def retain(source,destination):
    """Publish a separate exact copy so edits cannot change saved source files."""
    source,destination=Path(source),Path(destination)
    if source.resolve()==destination.resolve():return
    destination.parent.mkdir(parents=True,exist_ok=True)
    temporary=destination.with_name('.'+destination.name+'.writing');temporary.unlink(missing_ok=True)
    try:
        if source.suffix=='.gz' and destination.suffix!='.gz':
            with gzip.open(source,'rb') as src,temporary.open('wb') as dst:shutil.copyfileobj(src,dst)
        else:shutil.copy2(source,temporary)
        temporary.replace(destination)
    finally:temporary.unlink(missing_ok=True)


def publish_graphs(root):
    """Keep native graphs visible and document how their identifiers relate to contigs."""
    root=Path(root)
    if not modern(root):return
    sources=[path for folder in ('megahit','assembly') for path in sorted(run_path(root,folder).glob('*.gfa*'))]
    raw=next((p for p in sources if p.name.endswith(('.gfa','.gfa.gz'))),None)
    rows=[]
    if raw:
        retain(raw,root/'raw_assembly.gfa')
        rows.append(dict(file='raw_assembly.gfa',source=str(raw.relative_to(root)),identifiers='original graph segment IDs'))
    expanded=sorted(run_path(root,'reassembly').glob('*/*/assembly.gfa'))+sorted(run_path(root,'versions').glob('*/*/assembly.gfa'))
    if len(expanded)==1:
        retain(expanded[0],root/'assembly.gfa')
        rows.append(dict(file='assembly.gfa',source=str(expanded[0].relative_to(root)),identifiers='original graph segment IDs; see contig provenance'))
    elif expanded:
        for path in expanded:
            destination=root/'graphs'/(path.parent.parent.name+'.gfa');retain(path,destination)
            rows.append(dict(file=str(destination.relative_to(root)),source=str(path.relative_to(root)),identifiers='original graph segment IDs; see contig provenance'))
    elif raw:
        retain(raw,root/'assembly.gfa')
        rows.append(dict(file='assembly.gfa',source=str(raw.relative_to(root)),identifiers='original graph segment IDs; see contig_provenance.tsv'))
    (root/'assembly_files.json').write_text(json.dumps(dict(assembly='assembly.fasta',raw_assembly='raw_assembly.fasta' if (root/'raw_assembly.fasta').is_file() else None,graphs=rows,graph_note='Native graphs retain their segment IDs; report mappings and provenance relate them to final contigs.'),indent=2)+'\n')
