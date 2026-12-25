"""The public SSU-only mode runs no assembly/binning stages and resumes safely."""
from contextlib import redirect_stdout,redirect_stderr
import gzip
from io import StringIO
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from bin._internal import metahopper_curation as curation
from bin._internal import metahopper_pipeline as pipeline
from bin._internal import metahopper_v2 as historical
from bin._internal.metahopper_layout import run_path


TOOL=r'''
import json,sys
from pathlib import Path
args=sys.argv[1:]
root=Path(__file__).parent
with (root/'calls.jsonl').open('a') as handle:handle.write(json.dumps(args)+'\n')
if (root/'fail').exists():
 print('synthetic phyloFlash failure',file=sys.stderr)
 raise SystemExit(1)
Path('sample.phyloFlash.NTUfull_abundance.csv').write_text('Bacteria;Test,4\n')
Path('sample.phyloFlash.html').write_text('<!doctype html><h1>SSU report</h1><a href="sample.mapratio.csv">CSV</a>')
Path('sample.mapratio.csv').write_text('mapped,4\n')
Path('sample.all.final.fasta').write_text('>SSU\nACGT\n')
'''


class PhyloflashOnlyTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name);self.out=self.root/'survey'
        self.db=self.root/'db';self.db.mkdir()
        self.tool=self.root/'phyloflash.py';self.tool.write_text(TOOL)
        self.r1=self.root/'reads.1.fq.gz';self.r2=self.root/'reads.2.fq.gz'
        for n,path in enumerate((self.r1,self.r2),1):
            with gzip.open(path,'wt') as handle:handle.write('@r/'+str(n)+'\nACGT\n+\nIIII\n')
        self.config=self.root/'config.json'
        self.config.write_text(json.dumps(dict(phyloflash_db='db',tools={'phyloFlash.pl':[sys.executable,str(self.tool)]})))
        self.argv=['--phyloflash-only','-1',str(self.r1),'-2',str(self.r2),'-o',str(self.out),'-c',str(self.config),'-t','2']

    def execute(self,argv=None,cli=curation.cli):
        with redirect_stdout(StringIO()):return cli(self.argv if argv is None else argv)

    def calls(self):
        path=self.root/'calls.jsonl'
        return [json.loads(line) for line in path.read_text().splitlines()] if path.exists() else []

    def test_only_survey_dependencies_are_used_and_native_outputs_are_public(self):
        with patch.object(pipeline,'validate',side_effect=AssertionError('No main-workflow preflight')), \
             patch.object(pipeline.scg,'configure_tools',side_effect=AssertionError('No HMM tool preflight')), \
             patch.object(pipeline,'stage_qc',side_effect=AssertionError('No fastp')), \
             patch.object(pipeline,'stage_assembly',side_effect=AssertionError('No metagenome assembly')), \
             patch.object(curation.quality,'preflight',side_effect=AssertionError('No CheckM/QUAST')), \
             patch.object(curation,'finish',side_effect=AssertionError('No binning/report')):
            self.execute()
        self.assertEqual(len(self.calls()),1)
        command=self.calls()[0]
        for flag in ('-emirge','-poscov','-treemap','-html','-log'):self.assertIn(flag,command)
        self.assertEqual(command[command.index('-dbhome')+1],str(self.db))
        self.assertEqual(command[command.index('-read1')+1],str(self.r1))
        self.assertEqual(command[command.index('-read2')+1],str(self.r2))
        state=json.loads((self.out/'run.json').read_text())
        self.assertEqual((state['workflow'],state['status']),('phyloflash_only','completed'))
        self.assertEqual(Path(state['phyloflash_report']),self.out/'phyloflash/sample.phyloFlash.html')
        self.assertIn('SSU report',Path(state['phyloflash_report']).read_text())
        self.assertTrue((self.out/'phyloflash/sample.mapratio.csv').is_file())
        self.assertTrue((self.out/'phyloflash/sample.all.final.fasta').is_file())
        self.assertEqual(run_path(self.out,'logs'),self.out/'intermediate_files/logs')
        steps=json.loads((self.out/'intermediate_files/pipeline_status.json').read_text())['steps']
        self.assertEqual(set(steps),{'phyloflash'})
        for name in ('assembly.fasta','candidate_bins.json','bins','quality','intermediate_files/qc'):
            self.assertFalse((self.out/name).exists(),name)

    def test_repeated_command_and_output_only_continue_without_repeating_survey(self):
        self.execute();self.execute();self.execute(['-o',str(self.out),'-t','4'])
        self.assertEqual(len(self.calls()),1)
        self.assertEqual(json.loads((self.out/'run.json').read_text())['arguments']['threads'],4)
        (self.out/'phyloflash/sample.all.final.fasta').unlink()
        self.execute(['-o',str(self.out)])
        self.assertEqual(len(self.calls()),2)
        self.assertTrue((self.out/'phyloflash/sample.all.final.fasta').is_file())

    def test_failed_only_survey_exits_with_failure_and_can_retry_alone(self):
        (self.root/'fail').touch()
        with self.assertRaisesRegex(SystemExit,'phyloFlash.pl exited 1'):self.execute()
        state=json.loads((self.out/'run.json').read_text())
        self.assertEqual(state['status'],'failed')
        self.assertEqual(json.loads((self.out/'phyloflash/status.json').read_text())['status'],'failed')
        log=self.out/'intermediate_files/logs/phyloflash.log'
        self.assertIn('synthetic phyloFlash failure',log.read_text())
        self.assertTrue((self.out/'intermediate_files/work/phyloflash').is_dir())
        (self.root/'fail').unlink();self.execute(['-o',str(self.out)])
        self.assertEqual(len(self.calls()),2)
        self.assertEqual(json.loads((self.out/'run.json').read_text())['status'],'completed')

    def test_changing_reads_invalidates_the_survey_checkpoint(self):
        self.execute()
        with gzip.open(self.r1,'at') as handle:handle.write('@extra/1\nACGT\n+\nIIII\n')
        self.execute();self.assertEqual(len(self.calls()),2)

    def test_irrelevant_explicit_options_are_rejected_before_writing_outputs(self):
        for extra in (['--assembly','assembly.fasta'],['--add-unicycler'],['--host','host.fasta'],
                      ['--binning','none'],['--kraken2-db','db'],['--refresh-report','run']):
            with self.subTest(extra=extra),self.assertRaisesRegex(SystemExit,'do not apply'):
                self.execute(self.argv+extra)
            self.assertFalse(self.out.exists())
        with redirect_stderr(StringIO()),self.assertRaises(SystemExit):
            self.execute(self.argv+['--skip-phyloflash'])
        self.assertFalse(self.calls())

    def test_mode_requires_reads_and_its_own_output_directory(self):
        with self.assertRaisesRegex(SystemExit,'requires -1'):
            self.execute(['--phyloflash-only','-o',str(self.out),'-c',str(self.config)])
        self.out.mkdir();manifest=self.out/'run.json'
        manifest.write_text(json.dumps(dict(workflow='curation',status='completed')))
        before=manifest.read_bytes()
        with self.assertRaisesRegex(SystemExit,'another workflow'):self.execute()
        self.assertEqual(manifest.read_bytes(),before)

    def test_empty_read2_supports_single_end_survey_and_legacy_cli_uses_same_mode(self):
        argv=self.argv[:]
        i=argv.index('-2');del argv[i:i+2]
        self.execute(argv,cli=pipeline.cli)
        self.assertNotIn('-read2',self.calls()[0])
        self.execute(['-o',str(self.out)],cli=historical.cli)
        self.assertEqual(len(self.calls()),1)

    def test_missing_phyloflash_database_is_an_explicit_error(self):
        self.config.write_text(json.dumps(dict(tools={'phyloFlash.pl':[sys.executable,str(self.tool)]})))
        with self.assertRaisesRegex(SystemExit,'Missing config key: phyloflash_db'):self.execute()
        self.assertFalse(self.out.exists())

    def test_public_entry_point_runs_from_another_directory_and_continues(self):
        script=Path(__file__).resolve().parents[1]/'MetaHopper.py'
        environment=dict(os.environ,CONDA_DEFAULT_ENV='metahopper-lean',CONDA_PREFIX=sys.prefix)
        for arguments in (self.argv,['-o',str(self.out)]):
            result=subprocess.run([sys.executable,str(script),*arguments],cwd=self.root,
                                  env=environment,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertEqual(len(self.calls()),1)
        self.assertTrue((self.out/'phyloflash/sample.phyloFlash.html').is_file())


if __name__=='__main__':unittest.main()
