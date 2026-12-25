"""Run the existing rich SSU survey without starting the metagenome workflow."""
import argparse
import json
import os
from pathlib import Path
import shutil
import time

from bin._internal.metahopper_layout import initialize,run_path,state_path
from bin._internal.metahopper_state import Checkpoints,atomic_json,fingerprint,output_lock


OPTIONS={'read1','read2','out','config','threads','memory','phyloflash_only','force_overwrite'}


def prepare(args, supplied, parser):
    """Recognize this mode before normal assembly/binning validation or resume."""
    saved={}
    if args.out:
        path=state_path(Path(args.out).expanduser().resolve())
        if path.is_file():saved=json.loads(path.read_text())
    continuing=saved.get('workflow')=='phyloflash_only'
    if not getattr(args,'phyloflash_only',False) and not continuing:return None
    if saved and not continuing:
        raise ValueError('--phyloflash-only requires its own output directory; this folder belongs to another workflow')
    unsupported=supplied-OPTIONS
    if unsupported:
        flags=[next((s for s in action.option_strings if s.startswith('--')),action.option_strings[0])
               for action in parser._actions if action.dest in unsupported]
        raise ValueError('These options do not apply with --phyloflash-only: '+', '.join(flags))
    values=dict(vars(args),**saved.get('arguments',{}))
    values.update({key:getattr(args,key) for key in supplied})
    values.update(phyloflash_only=True,out=args.out,force_overwrite=getattr(args,'force_overwrite',False))
    result=argparse.Namespace(**values)
    if not (result.out and result.config and result.read1):
        raise ValueError('--phyloflash-only requires -1 READS, -o OUT and -c CONFIG; -2 is optional')
    if result.threads<1 or result.memory<4:raise ValueError('Use at least 1 thread and 4 GB memory.')
    return result


def run(args):
    from bin._internal import metahopper_pipeline as pipeline
    config_path=Path(args.config).expanduser().resolve()
    args.config=str(config_path)
    config=json.loads(config_path.read_text())
    database=config.get('phyloflash_db')
    if not database:raise ValueError('Missing config key: phyloflash_db')
    config['phyloflash_db']=str((config_path.parent/Path(os.path.expandvars(database)).expanduser()).resolve())
    if not Path(config['phyloflash_db']).is_dir():
        raise ValueError('phyloflash_db does not exist: '+config['phyloflash_db'])
    command=config.get('tools',{}).get('phyloFlash.pl',['phyloFlash.pl'])
    if not isinstance(command,list) or not command or not all(isinstance(s,str) for s in command):
        raise ValueError('tools.phyloFlash.pl must be an executable/prefix array')
    if not shutil.which(command[0]):raise ValueError('Missing executable for phyloFlash.pl: '+command[0])
    for key in ('read1','read2'):
        if getattr(args,key,None):
            path=Path(getattr(args,key)).expanduser().resolve()
            if not path.is_file():raise ValueError('Input file does not exist: '+str(path))
            setattr(args,key,str(path))
    out=Path(args.out).expanduser().resolve();args.out=str(out)
    previous=state_path(out)
    if previous.is_file():
        if json.loads(previous.read_text()).get('workflow')!='phyloflash_only':
            raise ValueError('--phyloflash-only requires its own output directory')
    elif out.exists() and any(out.iterdir()):
        raise ValueError('Choose an empty output directory for --phyloflash-only')
    out.mkdir(parents=True,exist_ok=True)
    initialize(out)
    with output_lock(out):
        manifest=dict(version=pipeline.VERSION,workflow='phyloflash_only',phase='phyloflash',
                      status='running',start=time.strftime('%FT%T%z'),config=config,
                      arguments={k:getattr(args,k) for k in OPTIONS-{'force_overwrite'} if hasattr(args,k)})
        atomic_json(out/'run.json',manifest)
        contexts={'phyloflash':dict(database=fingerprint(config['phyloflash_db']),
                                    tool=[command,fingerprint(shutil.which(command[0]))])}
        ck=Checkpoints(out,force=getattr(args,'force_overwrite',False),contexts=contexts,log=pipeline.note)
        runner=pipeline.Runner(config,out,args.memory)
        try:
            pipeline.stage_phyloflash(runner,args,config,out,ck,fatal=True)
            report=run_path(out,'phyloflash/sample.phyloFlash.html')
            manifest.update(status='completed',phase='phyloflash_only',phyloflash_report=str(report))
            ck.finish('completed')
            pipeline.note('phyloFlash-only run complete. Report: '+str(report))
        except BaseException as exc:
            manifest.update(status='failed',error=str(exc))
            ck.fail(error=str(exc))
            raise
        finally:
            manifest['end']=time.strftime('%FT%T%z')
            atomic_json(out/'run.json',manifest)
    return 0
