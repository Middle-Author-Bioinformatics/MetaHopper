"""Recruit reads competitively, then assemble each curated bin with Unicycler."""
from __future__ import annotations
import argparse
import json
import math
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import zipfile

from bin._internal.metahopper_layout import run_path
from bin._internal import metahopper_pipeline as legacy
from bin import metahopper_binning as b
from bin._internal.core import Pools, stream_mapping, downsample_pool
from bin._internal import taxbin as tb
from bin._internal.metahopper_state import digest, output_lock
from bin._internal.metahopper_v2 import load_config, valid_record, archive_directory
from bin._internal import metahopper_v2_quality as quality
from bin._internal.metahopper_v2_import import read_source, source_lock, verify_import
from bin._internal.metahopper_saved_paths import CandidatePaths

MODES = ('conservative', 'normal', 'bold')
TARGET_COVERAGE=200
MINIMUM_MAPQ=10
RECRUITMENT_POLICY='competitive_catalogue_retain_unmapped_mates_v1'


def parse_fasta_text(text):
    records, cid, sequence = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line: continue
        if line.startswith('>'):
            if cid is not None: records.append((cid, ''.join(sequence).upper()))
            cid = line[1:].split()[0] if line[1:].strip() else ''
            sequence = []
            if not cid: raise ValueError('Empty curated FASTA header')
        elif cid is None: raise ValueError('Sequence before curated FASTA header')
        else: sequence.append(line)
    if cid is not None: records.append((cid, ''.join(sequence).upper()))
    return records


def read_curation_text(source):
    """Read the standalone report's TSV, or a saved V2 curation JSON."""
    text = Path(source).read_text(encoding='utf-8-sig')
    if text.lstrip().startswith('{'):
        return json.loads(text)
    lines = text.splitlines()
    if (len(lines) < 3 or lines[0] != '# metahopper-v2-curation\t1' or
        not lines[1].startswith('# metadata\t') or lines[2] != 'contig\tbin'):
        raise ValueError('Unrecognized curation file; export bin assignments (.tsv) from the V2 report')
    manifest = json.loads(lines[1][len('# metadata\t'):])
    if not isinstance(manifest, dict): raise ValueError('Invalid curation metadata')
    assignments = {}
    for line in lines[3:]:
        if not line: continue
        fields = line.split('\t')
        if len(fields) != 2 or not all(fields): raise ValueError('Invalid curation row; expected contig and bin')
        cid, label = fields
        if cid in assignments: raise ValueError('Duplicate curation contig: ' + cid)
        assignments[cid] = label
    return dict(manifest, assignments=assignments)


def validate_curation_identity(manifest, registry):
    if (not isinstance(manifest, dict) or manifest.get('schema') != 'metahopper-v2-selection-1' or
        manifest.get('catalogue_sha256') != registry['catalogue_sha256'] or
        manifest.get('candidate_signature') != registry['signature']):
        raise ValueError('Curation file belongs to a different V2 catalogue')
    baseline = manifest.get('baseline')
    if baseline is not None and (not isinstance(baseline, str) or len(baseline) > 200 or any(c in baseline for c in '\t\r\n')):
        raise ValueError('Invalid curation baseline')


def import_selection(source, registry, calls, *, catalogue_path=None):
    """Never extract arbitrary archive members. Validate every selected sequence and owner."""
    source = Path(source)
    catalogue_path=Path(catalogue_path or registry['catalogue'])
    if b.sha(catalogue_path) != registry['catalogue_sha256']: raise ValueError('Candidate catalogue changed')
    catalogue = dict(b.fasta(catalogue_path))
    candidates, manifest = [], None
    if source.is_dir():
        if (source / 'selection.json').is_file():
            manifest = json.loads((source / 'selection.json').read_text())
            validate_curation_identity(manifest, registry)
            used = set()
            for row in manifest['bins']:
                path = b.within(source / row['file'], source)
                if path in used: raise ValueError('Duplicate bin file in selection manifest')
                used.add(path)
                candidates.append((row['label'], list(b.fasta(path)), row['members']))
            present = {path.resolve() for path in source.rglob('*') if path.is_file() and path.suffix.lower() in ('.fasta', '.fna', '.fa')}
            if present != used: raise ValueError('FASTA directory and selection manifest list different bin files; export a fresh directory')
        else:
            for path in sorted(source.iterdir()):
                if path.is_file() and path.suffix.lower() in ('.fasta', '.fna', '.fa'):
                    candidates.append((path.stem, list(b.fasta(path)), None))
    elif not zipfile.is_zipfile(source):
        manifest = read_curation_text(source); validate_curation_identity(manifest, registry)
        assignments = manifest.get('assignments')
        if not isinstance(assignments, dict) or not assignments: raise ValueError('No curated assignments in curation file')
        grouped = {}
        for cid, label in assignments.items():
            if cid not in catalogue: raise ValueError('Unknown curated contig: ' + cid)
            if not isinstance(label, str): raise ValueError('Invalid curated bin label')
            grouped.setdefault(label, []).append((cid, catalogue[cid]))
        candidates = [(label, records, None) for label, records in grouped.items()]
    else:
        with zipfile.ZipFile(source) as archive:
            names = archive.namelist()
            if len(names) != len(set(names)): raise ValueError('Duplicate ZIP member')
            for info in archive.infolist():
                name = PurePosixPath(info.filename)
                if name.is_absolute() or '..' in name.parts or '\\' in info.filename or (info.external_attr >> 16) & 0o170000 == 0o120000:
                    raise ValueError('Unsafe curated ZIP member')
            manifest = json.loads(archive.read('selection.json'))
            validate_curation_identity(manifest, registry)
            used = set()
            for row in manifest['bins']:
                filename = row['file']
                if filename in used or not filename.startswith('bins/') or filename not in names: raise ValueError('Invalid bin file in selection manifest')
                used.add(filename)
                candidates.append((row['label'], parse_fasta_text(archive.read(filename).decode('utf-8')), row['members']))
    if not candidates: raise ValueError('No curated bin FASTAs found')
    seen, labels, filenames, result, actual_assignments = set(), set(), set(), [], {}
    for n, (label, records, declared) in enumerate(candidates, 1):
        if not isinstance(label, str) or not label.strip() or len(label) > 200 or any(c in label for c in '\t\r\n'): raise ValueError('Invalid curated bin label')
        if label in labels: raise ValueError('Duplicate curated bin label: ' + label)
        labels.add(label)
        stem = re.sub('[^A-Za-z0-9._-]+', '_', label).lstrip('.')[:80] or 'bin'
        filename = stem + '.fasta'; suffix = 0
        while filename.casefold() in filenames:
            suffix += 1; filename = f'{stem}_{suffix}.fasta'
        filenames.add(filename.casefold())
        if not records: raise ValueError('Empty curated bin: ' + label)
        members = []
        for cid, seq in records:
            if cid in seen: raise ValueError('Contig has multiple curated owners: ' + cid)
            if cid not in catalogue or catalogue[cid].upper() != seq.upper(): raise ValueError('Curated sequence differs from original V2 catalogue: ' + cid)
            seen.add(cid); members.append(cid); actual_assignments[cid] = label
        if declared is not None and (len(declared) != len(members) or set(declared) != set(members)): raise ValueError('Manifest and FASTA membership differ')
        # Manual bin membership is authoritative; identity and ownership checks still apply.
        baseline = manifest.get('baseline') if manifest else None
        seed_rank = baseline.removeprefix('taxonomy_') if isinstance(baseline, str) and baseline.startswith('taxonomy_') else 'curated'
        member_set = set(members)
        origins = [dict(candidate_id=r['id'], candidate_set=r['set'], rank=r['rank'], label=r['label'],
                        selected_members=sum(c in member_set for c in r['members'])) for r in registry['bins']
                   if (baseline is None or r['set'] == baseline) and member_set.intersection(r['members'])]
        result.append(dict(id=f'curated_{n:04d}', label=label, filename=filename, members=members, records=records, baseline=baseline, seed_rank=seed_rank, source_candidates=origins))
    if manifest is not None and manifest.get('assignments') != actual_assignments: raise ValueError('Curation assignments differ from exported FASTAs')
    return result


def inherited_taxonomy(members, calls):
    result = {}
    for rank in tb.ORDER:
        values = {calls[c].get(rank, 'Unclassified') for c in members}
        result[rank] = next(iter(values)) if len(values) == 1 else 'Unclassified'
    return result


def recruit_reads(root, out, selected, runner, args, context):
    """One competitive mapping pass; cache verified pools for assembly retries."""
    work = run_path(out, 'work'); work.mkdir(exist_ok=True)
    pooldir = work / 'read_pools'
    signature=digest(dict(context=context,stage='competitive_recruitment'))
    proof=pooldir/'result.json'
    if valid_record(proof,signature):
        legacy.note('Reuse verified competitive read pools')
        record=json.loads(proof.read_text())
        b.atomic_json(out/'recruitment.json',{k:v for k,v in record.items() if k!='files'})
        return record
    if pooldir.exists(): shutil.rmtree(pooldir)
    pool=Pools(pooldir)
    reference=Path(context['recruitment_reference']['path'])
    # Keep the source assembly immutable, including its BWA index sidecars.
    mapping_reference=work/'recruitment_reference.fasta'
    shutil.copyfile(reference,mapping_reference)
    reads = b.read_libraries([read_source(root)])[0]['reads']
    owners={cid:seed['id'] for seed in selected for cid in seed['members']}
    legacy.note('Recruit QC reads competitively against the full candidate assembly; assign each template to at most one curated bin')
    try:
        _,routing=stream_mapping(runner,mapping_reference,reads,args.threads,'competitive_recruitment',
                                contig_bins=owners,pools=pool,recruit_mates=True,minimum_mapq=MINIMUM_MAPQ)
    finally:pool.close()
    bins={}
    for seed in selected:
        bid=seed['id'];counts=dict(pool.suffix_counts.get(bid,{}))
        bins[bid]=dict(label=seed['label'],read_records=pool.counts.get(bid,0),
                       read_bases=pool.bases.get(bid,0),suffix_counts=dict(counts))
        depth=pool.bases.get(bid,0)/sum(len(s) for _,s in seed['records'])
        if depth>args.target_coverage:
            fraction=args.target_coverage/depth
            if counts.get('R1'):counts['R1']=counts['R2']=downsample_pool(pooldir,bid,['R1','R2'],fraction)
            if counts.get('SE'):counts['SE']=downsample_pool(pooldir,bid,['SE'],fraction)
        bins[bid]['assembly_suffix_counts']=counts
    record=dict(status='completed',signature=signature,reference_basis='full_candidate_catalogue',
                reference=context['recruitment_reference'],policy=RECRUITMENT_POLICY,
                minimum_mapq=MINIMUM_MAPQ,retain_mates=True,exclusive_templates=True,
                routing=routing,bins=bins,files={p.name:b.sha(p) for p in pooldir.glob('*.fq.gz')})
    b.atomic_json(proof,record)
    b.atomic_json(out/'recruitment.json',{k:v for k,v in record.items() if k!='files'})
    mapping_reference.unlink()
    return record


def expand_versions(root, out, selected, config, args, context):
    runner = legacy.Runner(config, out, args.memory)
    pooldir=run_path(out,'work/read_pools')
    pooled=None
    all_rows, recruitment = [], {}
    for seed in selected:
        bid = seed['id']; folder = run_path(out, 'versions') / bid; folder.mkdir(parents=True, exist_ok=True)
        seed_path = run_path(out, 'selection/bins') / (bid + '.fasta')
        seed_row = dict(id=bid + '__seed', seed=bid, mode='seed', label=seed['label'], fasta=str(seed_path), evaluate=True)
        all_rows.append(seed_row)
        mode = args.mode; directory = folder / mode
        signature = digest(dict(context=context, bin=bid, mode=mode))
        if valid_record(directory / 'result.json', signature):
            saved = json.loads((directory / 'result.json').read_text())
            all_rows.append(saved['candidate']); recruitment[bid] = saved['recruitment']
            continue
        if pooled is None:pooled=recruit_reads(root,out,selected,runner,args,context)
        recruitment[bid]=pooled['bins'][bid]
        counts=recruitment[bid]['assembly_suffix_counts']
        archive_directory(directory); directory.mkdir()
        candidate = dict(id=bid + '__' + mode, seed=bid, mode=mode, label=seed['label'], evaluate=True)
        record = dict(status='running', signature=signature, recruitment=recruitment[bid])
        b.atomic_json(directory / 'result.json', record)
        native = directory / 'native'
        try:
            read_args = ['-1', pooldir / (bid + '.R1.fq.gz'), '-2', pooldir / (bid + '.R2.fq.gz')] if counts.get('R1') else []
            if counts.get('SE'): read_args += ['-s', pooldir / (bid + '.SE.fq.gz')]
            if not read_args:
                raise ValueError('No QC reads mapped to bin ' + seed['label'] + '; no expanded assembly was produced')
            else:
                legacy.note('Expand ' + seed['label'] + ' / Unicycler ' + mode)
                runner.run('unicycler', read_args + ['-o', native, '-t', args.threads, '--mode', mode, '--keep', '0',
                           '--verbosity', '2',
                           '--spades_options', '-m ' + str(args.memory)], bid + '_' + mode, timeout=None)
                native_records = [(cid, s) for cid, s in b.fasta(native / 'assembly.fasta') if len(s) >= args.min_contig_len]
                records = [(Path(seed['filename']).stem + '__' + mode + f'_{n:06d}', s.upper()) for n, (_, s) in enumerate(native_records, 1)]
                if not records: raise ValueError('Unicycler emitted no contigs above minimum length')
                path=directory/'assembly.fasta';legacy.write_fasta(path,records)
                from bin._internal.metahopper_contigs import assembler_metrics,write_metrics
                native_metrics=assembler_metrics(native/'assembly.fasta',unicycler=True)
                write_metrics(directory/'contig_metrics.tsv',{r[0]:native_metrics[n[0]] for r,n in zip(records,native_records)})
                b.table(directory / 'contig_graph_aliases.tsv', [dict(contig=record[0], gfa_record=original[0]) for record, original in zip(records, native_records)], ['contig','gfa_record'])
                if (native / 'assembly.gfa').is_file(): shutil.copyfile(native / 'assembly.gfa', directory / 'assembly.gfa')
                candidate.update(fasta=str(path))
            files = [p for p in directory.iterdir() if p.is_file() and p.name != 'result.json']
            record.update(status='completed', candidate=candidate, files={p.name: b.sha(p) for p in files})
            all_rows.append(candidate)
        except BaseException as exc:
            record.update(status='failed', error=str(exc))
            if native.is_dir():
                record['failed_work_directory'] = native.relative_to(out).as_posix()
                legacy.note('Unicycler working files retained at: ' + str(native))
            raise
        finally:
            if record['status'] == 'completed':
                shutil.rmtree(native, ignore_errors=True)
            b.atomic_json(directory / 'result.json', record)
    audit=json.loads((out/'recruitment.json').read_text()) if (out/'recruitment.json').is_file() else {}
    audit.update(reference_basis='full_candidate_catalogue',
                  reference=context['recruitment_reference'],policy=RECRUITMENT_POLICY,
                  minimum_mapq=MINIMUM_MAPQ,retain_mates=True,exclusive_templates=True,bins=recruitment)
    b.atomic_json(out / 'recruitment.json',audit)
    shutil.rmtree(pooldir, ignore_errors=True)
    return all_rows


def final_outputs(root, out, selected, versions, metrics, calls, config, args):
    from bin._internal.metahopper_layout import bins_directory
    folder=bins_directory(out,'curated');folder.mkdir(parents=True, exist_ok=True)
    assemblydir = run_path(out, 'final/assembly'); assemblydir.mkdir(parents=True, exist_ok=True)
    chosen,registry_bins,classes,all_records,provenance,comparison=[],[],[],[],[],[]
    from bin._internal.metahopper_contigs import load_metrics,write_metrics
    final_contig_metrics={}
    comparison_fields=('total_length_bp','num_contigs','N50','L50','completeness_percent','contamination_percent')
    for seed in selected:
        seed_row = next(r for r in versions if r['seed'] == seed['id'] and r['mode'] == 'seed')
        expanded = next(r for r in versions if r['seed'] == seed['id'] and r['mode'] == args.mode)
        if b.sha(expanded['fasta']) != metrics[expanded['id']]['input_sha256']: raise ValueError('Expanded assembly changed after quality assessment')
        records = list(b.fasta(expanded['fasta'])); path = folder / seed['filename']; legacy.write_fasta(path, records)
        if b.sha(path) != metrics[expanded['id']]['input_sha256']: raise ValueError('Expanded FASTA changed during final export')
        version_metrics=load_metrics(run_path(out, 'versions')/seed['id']/expanded['mode']/'contig_metrics.tsv')
        final_contig_metrics.update({cid:version_metrics.get(cid,dict(circular=None,assembler_depth=None)) for cid,_ in records})
        tax=inherited_taxonomy(seed['members'],calls)
        for cid, seq in records:
            all_records.append((cid, seq)); classes.append(dict(contig=cid, **tax))
            provenance.append(dict(contig=cid,final_contig=cid,source_record=cid,source_type='reassembled',source_rank='curated',source_bin=seed['id'],seed=seed['id'], seed_rank=seed['seed_rank'], baseline=seed['baseline'], label=seed['label'], mode=expanded['mode'], source_fasta=expanded['fasta'],
                                   taxonomy_basis='seed_consensus_inherited_not_reclassified', seed_members=';'.join(seed['members'])))
        q = dict(metrics[expanded['id']], input_sha256=b.sha(path))
        before = metrics[seed_row['id']]
        comparison.append(dict(bin=seed['label'],mode=args.mode,
                               **{'before_'+key:before[key] for key in comparison_fields},
                               **{'after_'+key:q[key] for key in comparison_fields}))
        chosen.append(dict(bin=seed['id'], label=seed['label'], seed_rank=seed['seed_rank'], baseline=seed['baseline'], source_candidates=seed['source_candidates'], chosen_version=expanded['id'], mode=expanded['mode'], **q))
        registry_bins.append(dict(id=seed['id'], label=seed['label'], set='curated_final', rank='curated', assembly_mode=expanded['mode'], fasta=str(path), members=[c for c, _ in records],
                                  input_sha256=b.sha(path), evaluate=True, original_quality={key:before[key] for key in comparison_fields},
                                  quality_note='QUAST + CheckM on the new assembly; inherited seed taxonomy'))
    # Remove stale FASTAs only from this owned derived folder; immutable selection is separate.
    keep={seed['filename'] for seed in selected}
    for path in folder.glob('*.fasta'):
        if path.name not in keep: path.unlink()
    legacy.write_fasta(run_path(out,'final/assembly/consolidated_contigs.fasta'), all_records)
    write_metrics(assemblydir/'contig_metrics.tsv',final_contig_metrics)
    b.table(assemblydir / 'contig_provenance.tsv', provenance, ['contig','final_contig','source_record','source_type','source_rank','source_bin','seed','seed_rank','baseline','label','mode','source_fasta','taxonomy_basis','seed_members'])
    classdir = run_path(out, 'final/classification'); classdir.mkdir(exist_ok=True)
    b.table(classdir / 'contig_classification.tsv', classes, ['contig', *tb.ORDER])
    b.table(folder / 'summary.tsv', chosen, ['bin','label','chosen_version','mode','num_contigs','total_length_bp','N50','L50','GC_percent','completeness_percent','contamination_percent'])
    b.table(out / 'bin_comparison.tsv', comparison, ['bin','mode',*['before_'+key for key in comparison_fields],*['after_'+key for key in comparison_fields]])
    b.atomic_json(out / 'chosen_bins.json', chosen)
    # Recompute coverage, coding density and composition on the exact chosen sequences.
    seqs=dict(all_records); runner=legacy.Runner(config,out,args.memory)
    reads=b.read_libraries([read_source(root)])[0]['reads']
    cov,_=stream_mapping(runner, run_path(out,'final/assembly/consolidated_contigs.fasta'), reads, args.threads, 'chosen_coverage', strict=True)
    pdir=run_path(out, 'work/final_prodigal');pdir.mkdir(parents=True,exist_ok=True)
    runner.run('prodigal',['-i',run_path(out,'final/assembly/consolidated_contigs.fasta'),'-a',pdir / 'proteins.faa','-o',pdir / 'genes.gff','-f','gff','-p','meta','-q'],'chosen_prodigal')
    coding,_=legacy.orf_table(pdir/'proteins.faa')
    from bin._internal import metahopper_scg as scg
    scg.configure_tools(config)
    scg.profile(runner,Path(config.get('scg_hmm') or scg.DEFAULT_HMM),run_path(out,'final/assembly/consolidated_contigs.fasta'),pdir/'proteins.faa',run_path(out, 'final/scg'),args.threads,log=legacy.note)
    columns=tb.ordinate(seqs,ks=(4,5,6),methods=('pca',),outdir=pdir,log=legacy.note)
    taxmap={row['contig']:row for row in classes}
    features=[dict(ID=cid,length=len(seq),GC=100*(seq.count('G')+seq.count('C'))/len(seq),coverage=cov.get(cid),
                   coding_density=min(1,coding.get(cid,0)/len(seq)),**{'taxon_'+r:taxmap[cid][r] for r in tb.ORDER},
                   **{key:values.get(cid) for key,values in columns.items()}) for cid,seq in all_records]
    feature_dir=run_path(out, 'final/binarena');feature_dir.mkdir(exist_ok=True)
    b.table(feature_dir/'binarena_input.tsv', features, list(features[0]))
    registry=dict(schema=1,catalogue=str(run_path(out,'final/assembly/consolidated_contigs.fasta')),catalogue_sha256=b.sha(run_path(out,'final/assembly/consolidated_contigs.fasta')),bins=registry_bins)
    registry['signature']=digest(registry)
    b.atomic_json(out / 'candidate_bins.json',registry)
    return registry,{row['id']:dict(metrics[chosen[i]['chosen_version']],input_sha256=row['input_sha256']) for i,row in enumerate(registry_bins)},features


def run(args):
    root=args.input.expanduser().resolve();out=args.out.expanduser().resolve()
    if out==root or root.is_relative_to(out):raise ValueError('Expansion output must not be the input run or a parent of it')
    from bin._internal.metahopper_layout import state,initialize,modern
    previous_context={}
    if (out/'expansion_run.json').is_file():
        previous_context=json.loads((out/'expansion_run.json').read_text()).get('context',{})
        for field,key in (('mode','mode'),('min_contig_len','min_contig')):
            if field not in getattr(args,'provided',set()) and key in previous_context:setattr(args,field,previous_context[key])
        args.target_coverage=previous_context.get('target_coverage',TARGET_COVERAGE)
    manifest=state(root)
    if manifest.get('status')!='completed' or manifest.get('phase')!='awaiting_curation': raise ValueError('Complete the candidate run first')
    registry=json.loads((root / 'candidate_bins.json').read_text())
    if registry['signature'] != digest({k:v for k,v in registry.items() if k!='signature'}) or registry['signature'] != manifest['candidate_signature']: raise ValueError('Candidate registry changed')
    paths=CandidatePaths(root,registry)
    selection_source=args.bins.expanduser().resolve()
    protected=[paths.catalogue.parent,paths.classification.parent,
               root/'bins',root/'quality',run_path(root,'work'),root/'intermediate_files',selection_source]
    for path in protected:
        if path==root:continue
        if out==path or out.is_relative_to(path) or path.is_relative_to(out):
            raise ValueError('Expansion output overlaps source data: '+str(path))
    if b.sha(paths.catalogue)!=registry['catalogue_sha256']: raise ValueError('Candidate catalogue changed')
    if b.sha(paths.classification)!=registry['classification_sha256']: raise ValueError('Candidate classification changed')
    calls={r['contig']:r for r in b.read_table(paths.classification,['contig'])}
    selected=import_selection(selection_source,registry,calls,catalogue_path=paths.catalogue)
    libraries=b.read_libraries([read_source(root)])
    if not any(library['reads'] for library in libraries):
        raise ValueError('Bin expansion requires retained reads. This is an assembly-only run; create a run with reads before expanding bins.')
    config_source=args.config or manifest.get('config_file') or manifest.get('config')
    config=load_config(config_source) if not isinstance(config_source,dict) else config_source
    if not config.get('scg_hmm') and manifest.get('arguments',{}).get('scg_hmm'):
        config['scg_hmm']=manifest['arguments']['scg_hmm']
    tools,identities=quality.preflight(config);config=dict(config,tools=tools)
    identities['unicycler']=b.probe(tools,'unicycler',['--version'])
    context=dict(candidate_signature=registry['signature'],selection=[{k:v for k,v in r.items() if k!='records'} for r in selected],
                 reads=[r['files'] for r in libraries],tools=identities,
                 tool_prefixes={key:tools.get(key,[key]) for key in ('bwa','unicycler','prodigal')},mode=args.mode,
                 recruitment=RECRUITMENT_POLICY,
                 recruitment_reference=dict(path=str(paths.catalogue),sha256=registry['catalogue_sha256']),
                 min_contig=args.min_contig_len,target_coverage=args.target_coverage,timeout=previous_context.get('timeout',0))
    signature=digest(context)
    out.mkdir(parents=True,exist_ok=True)
    if not (out/'expansion_run.json').exists() and any(out.iterdir()):
        raise ValueError('Expansion requires an empty output directory or its own saved expansion')
    initialize(out)
    with output_lock(out), source_lock(read_source(root)):
        verify_import(root)
        statusfile=out / 'expansion_run.json'
        if statusfile.exists():
            old=json.loads(statusfile.read_text())
            if old.get('signature')!=signature: raise ValueError('Expansion inputs/settings changed; use a new output directory')
        record=dict(schema='metahopper-v2-expansion-1',status='running',signature=signature,context=context,execution_timeout_h=None,flat_layout=manifest.get('workflow')=='curation')
        b.atomic_json(statusfile,record)
        try:
            seedfolder=run_path(out, 'selection/bins');seedfolder.mkdir(parents=True,exist_ok=True)
            for row in selected:legacy.write_fasta(seedfolder / (row['id']+'.fasta'),row['records'])
            b.atomic_json(run_path(out, 'selection/selection.json'),dict(schema='metahopper-v2-imported-selection-1',catalogue_sha256=registry['catalogue_sha256'],candidate_signature=registry['signature'],bins=context['selection']))
            if modern(out):legacy.write_fasta(out/'raw_assembly.fasta',[record for row in selected for record in row['records']])
            versions=expand_versions(root,out,selected,config,args,context)
            b.atomic_json(out / 'versions.json',versions)
            metrics=quality.assess([r for r in versions if r.get('evaluate')],out / 'quality',config,args.threads,args.memory,identities)
            final_registry,final_metrics,features=final_outputs(root,out,selected,versions,metrics,calls,config,args)
            from bin._internal.metahopper_layout import publish_graphs
            publish_graphs(out)
            from bin._internal.metahopper_v2_report import write_report
            write_report(out,final_registry,final_metrics,features,phase='expanded')
            # Package only finished products: never walk the root containing the ZIP.
            files=set()
            for name in ('bins','quality','classification','binarena','scg','graphs'):
                files.update(path for path in (out/name).rglob('*') if path.is_file())
            if not modern(out):files.update(path for path in (out/'final').rglob('*') if path.is_file())
            files.update(path for path in out.iterdir() if path.is_file() and path.suffix in ('.fasta','.gfa','.html','.tsv','.json') and path.name!='expansion_run.json')
            with zipfile.ZipFile(out/'metahopper_final_bins.zip','w',zipfile.ZIP_DEFLATED,compresslevel=3,allowZip64=True) as archive:
                for path in sorted(files):archive.write(path,path.relative_to(out).as_posix())
                archive.write(run_path(out,'selection/selection.json'),'selection/selection.json')
            record.update(status='completed')
        except BaseException as exc:
            record.update(status='failed',error=str(exc));raise
        finally:b.atomic_json(statusfile,record)
    from bin._internal.metahopper_layout import bins_directory
    print('Expanded bin FASTAs: '+str(bins_directory(out,'curated')),flush=True)
    print('Before/after QC: '+str(out / 'bin_comparison.tsv'),flush=True)


def cli(argv=None):
    p=argparse.ArgumentParser(description=__doc__, allow_abbrev=False, epilog='Run from any directory. Relative paths are resolved from your current working directory.')
    p.add_argument('-i','--input',required=True,type=Path,help='Completed MetaHopper sample directory; supplies the saved assembly and retained reads')
    p.add_argument('--bins',required=True,type=Path,help='Curated FASTA directory from metahopper_export.py; curation TSV/JSON and legacy ZIPs are also accepted')
    p.add_argument('-o','--out',required=True,type=Path,help='Expansion output folder; a dedicated subfolder of the input run is allowed. Repeating the command continues automatically.');p.add_argument('-c','--config')
    p.add_argument('-t','--threads',type=int,default=16);p.add_argument('--memory',type=int,default=64)
    p.add_argument('--mode',choices=MODES,default='normal',help='Run Unicycler once per bin in this mode (default: normal)')
    p.set_defaults(target_coverage=TARGET_COVERAGE,timeout_h=0)
    p.add_argument('--min-contig-len',type=int,default=1000)
    tokens=list(sys.argv[1:] if argv is None else argv)
    args=p.parse_args(tokens)
    args.provided=legacy.supplied_options(p,tokens)
    if args.threads<1 or args.memory<1 or args.min_contig_len<1 or not math.isfinite(args.target_coverage) or not math.isfinite(args.timeout_h) or args.target_coverage<=0 or args.timeout_h<0:p.error('Invalid resource/expansion limit')
    try:run(args)
    except (OSError,ValueError,RuntimeError,KeyError,zipfile.BadZipFile,subprocess.SubprocessError) as exc:raise SystemExit('ERROR: '+str(exc)) from None
