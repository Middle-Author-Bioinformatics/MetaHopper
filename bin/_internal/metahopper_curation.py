"""The default MetaHopper workflow: analyze, compare candidate bins, then curate."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from bin._internal import metahopper_pipeline as pipeline
from bin._internal import metahopper_v2 as candidates
from bin._internal import metahopper_v2_quality as quality
from bin._internal.metahopper_layout import analysis_root,binning_work,state_path,run_path
from bin._internal.metahopper_state import output_lock,report_path
from bin import metahopper_binning as b

VERSION='3.1.0'


def publish_bins(root, work):
    """Keep public FASTAs together; backend scratch and checkpoints stay in work/."""
    destination=root/'bins'
    destination.mkdir(exist_ok=True)
    for folder in work.iterdir() if work.is_dir() else ():
        proof=folder/'result.json'
        if not proof.is_file() or json.loads(proof.read_text()).get('status')!='completed':continue
        source=folder/'bins'
        if not source.is_dir():continue
        target=destination/folder.name;target.mkdir(exist_ok=True)
        wanted={p.name for p in source.glob('*.fasta')}
        for path in target.glob('*.fasta'):
            if path.name not in wanted:path.unlink()
        for path in source.glob('*.fasta'):
            final=target/path.name
            if not final.exists() or b.sha(final)!=b.sha(path):shutil.copy2(path,final)
        for name in ('summary.tsv','membership.tsv'):
            if (folder/name).is_file():shutil.copy2(folder/name,target/name)


def finish(root, args, config, manifest, ck=None):
    """Scientific analysis has finished; candidate methods and QC can retry alone."""
    root=Path(root);methods=args.binning;work=binning_work(root)
    from bin._internal.metahopper_layout import publish_graphs
    publish_graphs(root)
    manifest.update(version=VERSION,workflow='curation',analysis_complete=True,phase='candidate_binning',status='running',
                    binning=methods,binning_schema=2,taxonomy_ranks=pipeline.taxonomic_bin_ranks(args),
                    config_file=str(Path(args.config).resolve()))
    required=['final/assembly/consolidated_contigs.fasta','final/assembly/contig_provenance.tsv',
              'final/classification/contig_classification.tsv','final/binarena/binarena_input.tsv','final/scg/contig_scgs.json']
    if not manifest.get('analysis_files'):
        manifest['analysis_files']={str(run_path(root,p).relative_to(root)):b.sha(run_path(root,p)) for p in required}
    b.atomic_json(root/'run.json',manifest)
    try:
        tools,identities=(quality.preflight(config) if (args.checkm and methods) or 'comebin' in methods else (config.get('tools',{}),{}))
        config=dict(config,tools=tools)
        if any(m!='spraynpray' for m in methods):
            with b.locked(work):
                b.prepare(root,work,minimum=2500,include_unclassified=True)
                b.map_reads(work,tools,[root],args.threads)
                if 'metabat2' in methods:candidates.metabat_profiles(work,tools,args.threads,getattr(args,'seed',42))
                for method in ('comebin','taxvamb'):
                    if method not in methods:continue
                    folder=work/method
                    if method=='comebin':
                        skipped=candidates.recover_no_seeds(work,tools,args.threads,'cpu',getattr(args,'seed',42),50000)
                        if skipped:print(skipped['reason'],flush=True);continue
                    if (folder/'result.json').is_file() and json.loads((folder/'result.json').read_text()).get('status')!='completed':
                        candidates.archive_directory(folder)
                    previous=os.environ.get('CHECKM_DATA_PATH')
                    try:
                        if method=='comebin':os.environ['CHECKM_DATA_PATH']=identities['checkm_root']
                        try:b.execute_method(work,method,tools,args.threads,'cpu',getattr(args,'seed',42),50000,export_package=False)
                        except subprocess.CalledProcessError:
                            skipped=candidates.recover_no_seeds(work,tools,args.threads,'cpu',getattr(args,'seed',42),50000) if method=='comebin' else None
                            if not skipped:raise
                    finally:
                        if previous is None:os.environ.pop('CHECKM_DATA_PATH',None)
                        else:os.environ['CHECKM_DATA_PATH']=previous
            publish_bins(root,work)
        registry=candidates.candidate_registry(root)
        metrics=quality.assess(registry['bins'],root/'quality',config,args.threads,args.memory,identities) if args.checkm and registry['bins'] else {}
        from bin._internal.metahopper_v2_report import write_report
        write_report(root,registry,metrics)
        manifest.update(status='completed',phase='awaiting_curation',candidate_signature=registry['signature'],
                        candidate_quality=bool(args.checkm and registry['bins']))
        manifest.pop('error',None)
        if ck:ck.finish('completed_with_warnings' if manifest.get('warnings') else 'completed')
        print('Curate bins in '+str(report_path(root)),flush=True)
    except BaseException as exc:
        manifest.update(status='failed',error=str(exc))
        if ck:ck.fail(error=str(exc))
        raise
    finally:b.atomic_json(root/'run.json',manifest)


def complete_analysis(root, manifest):
    return bool(manifest.get('analysis_complete') and manifest.get('analysis_files') and
                all((root/p).is_file() and b.sha(root/p)==digest for p,digest in manifest['analysis_files'].items()))


def cli(argv=None):
    tokens=list(sys.argv[1:] if argv is None else argv)
    parser=pipeline.argument_parser(supervised=True,version=VERSION)
    parser.description='MetaHopper: assemble, compare candidate bins and stop for manual curation.'
    parser.set_defaults(curation_workflow=True)
    parser.epilog='Curate bins in the HTML report, export their assignments, then use helper_scripts/metahopper_export.py and metahopper_expand.py.'
    for group in parser._action_groups:group.title=group.title.replace(' (shared)','').replace('supervised workflow only','report and reproducibility')
    for action in parser._actions:
        if action.help:action.help=action.help.replace('Both workflows default','Defaults').replace('in both workflows','in this workflow')
        if action.dest=='version':action.version='MetaHopper '+VERSION
        if action.dest=='refresh_report':action.help='Refresh a completed curation report without running analyses'
    args=parser.parse_args(tokens)
    try:
        from bin._internal.metahopper_phyloflash import prepare,run
        survey=prepare(args,pipeline.supplied_options(parser,tokens),parser)
        if survey is not None:return run(survey)
        if args.refresh_report:
            from bin._internal.metahopper_v2_report import refresh_report
            return refresh_report(Path(args.refresh_report).resolve())
        if args.out and state_path(Path(args.out).expanduser()).is_file():
            args.resume=str(Path(args.out).expanduser().resolve())
        if args.resume and (Path(args.resume)/'v2_run.json').is_file():
            return candidates.cli(tokens)  # Existing runs retain their recorded layout.
        explicit=pipeline.ignore_resume_reads(args,pipeline.supplied_options(parser,tokens))
        if args.resume:
            root=Path(args.resume).expanduser().resolve()
            manifest=json.loads((root/'run.json').read_text())
            # Identical repeated options are continuation, not analysis changes.
            for key in list(explicit):
                before,after=manifest['arguments'].get(key),getattr(args,key)
                if key in {'assembly','host','trusted_contigs','scg_hmm','diamond_hits','config'} and before and after:
                    before=str(Path(before).expanduser().resolve());after=str(Path(after).expanduser().resolve())
                if before==after:explicit.remove(key)
            saved=dict(vars(parser.parse_args([])),**manifest['arguments'])
            saved.update({k:getattr(args,k) for k in explicit})
            saved.update(out=str(root),resume=str(root),curation_workflow=True)
            saved.setdefault('add_unicycler',False);saved['binning']=pipeline.saved_binning(saved)
            args=argparse.Namespace(**saved)
        else:
            if not args.out or not args.config or not (args.read1 or args.assembly):parser.error('-o and -c plus either -1 or --assembly are required')
            root=Path(args.out).expanduser().resolve();manifest={}

        defaults=vars(pipeline.argument_parser().parse_args([]))
        args=argparse.Namespace(**dict(defaults,**vars(args)))
        args.ranks=['genus'];args.bounded_kmer_walk=False;args.supervised_no_expansion=True
        args.skip_report=True;args.skip_portable=True;args.inspect='off';args.curation_workflow=True
        args.annotate=args.pathways=None
        pipeline.validate_options(args)
        args.requested_binning=args.binning
        args.binning,args.skipped_binning=pipeline.available_binning(args.binning,bool(args.read1))
        if args.resume and complete_analysis(root,manifest) and explicit <= {'resume','out','config','threads','memory','binning','seed','checkm'}:
            config=candidates.load_config(args.config)
            manifest['arguments']=vars(args)
            with output_lock(root):finish(root,args,config,manifest)
            return 0
        return pipeline.main(args)
    except (OSError,ValueError,RuntimeError,KeyError,subprocess.SubprocessError) as exc:
        raise SystemExit('ERROR: '+str(exc)) from None
