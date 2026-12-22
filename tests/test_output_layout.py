"""Public continuation, tidy assemblies, nested expansion and automatic exports."""
import contextlib
import io
import json
from pathlib import Path
import unittest
from unittest.mock import patch
from bin._internal import metahopper_layout as layout
from bin._internal import metahopper_pipeline as pipeline
from bin._internal import metahopper_v2_expand as expansion
from bin._internal import metahopper_v2_quality as quality
from bin._internal.metahopper_state import fingerprint
from bin.metahopper_graph import build_catalog
from bin.metahopper_report import RunLayout
from helper_scripts import metahopper_export as export
from tests import test_single_workflow as single_fixture
from tests import test_v2_pipeline as native_fixture

class OutputLayoutTests(unittest.TestCase):
    def workflow(self):
        f=single_fixture.SingleWorkflowTests();f.setUp();self.addCleanup(f.doCleanups);return f

    def test_raw_megahit_assembly_graph_and_final_catalogue_are_visible_and_reusable(self):
        f=self.workflow();root=f.f.out;f.tokens.remove('--assembly');f.tokens.remove(str(f.f.assembly))
        raw='>k3_1\n'+'A'*1000+'\n>k3_2\n'+'G'*1000+'\n>k3_short\nACGT\n';original=f.f.run_tool
        def tool(name,args,label,**kwargs):
            if name=='megahit':
                f.f.counts[name]+=1;directory=Path(args[args.index('-o')+1]);directory.mkdir(parents=True);(directory/'final.contigs.fa').write_text(raw)
            else:return original(name,args,label,**kwargs)
        with patch.object(pipeline.Runner,'run',side_effect=tool):f.run_workflow()
        self.assertEqual((root/'raw_assembly.fasta').read_text(),raw)
        self.assertNotIn('k3_short',dict(pipeline.fasta(root/'assembly.fasta')))
        self.assertTrue((root/'raw_assembly.gfa').is_file());self.assertTrue((root/'assembly.gfa').is_file())
        self.assertTrue((root/'contig_provenance.tsv').is_file())
        for name in ('qc','megahit','classification','work','logs'):self.assertTrue((root/'intermediate_files'/name).is_dir(),name)
        for name in ('final','initial','assembly','qc','megahit','work','logs'):self.assertFalse((root/name).exists(),name)
        self.assertEqual(RunLayout(root).default_contigs(),root/'assembly.fasta')
        self.assertEqual(RunLayout(root,'preliminary').bins_dir,root/'intermediate_files/work/preliminary_bins')
        graph=build_catalog(root);self.assertTrue(graph['graphs']);self.assertEqual(len(graph['contigs']),2)
        before=f.f.counts.copy();f.run_workflow(resume=True);self.assertEqual(f.f.counts,before)
        saved=layout.run_path(root,'megahit/final.contigs.fa').read_bytes();(root/'raw_assembly.fasta').write_text('changed published copy')
        self.assertEqual(layout.run_path(root,'megahit/final.contigs.fa').read_bytes(),saved)

    def test_interruption_and_missing_final_output_continue_without_repeating_qc_or_nr(self):
        f=self.workflow();f.f.fail_label='preliminary_diamond'
        with self.assertRaisesRegex(SystemExit,'Simulated diamond failure'):f.run_workflow()
        before=f.f.counts.copy();f.run_workflow(resume=True)
        self.assertEqual(f.f.counts['fastp'],before['fastp']);self.assertEqual(f.f.counts['diamond_nr'],before['diamond_nr']+1)
        root=f.f.out;(root/'assembly.fasta').unlink();before=f.f.counts.copy();f.run_workflow(resume=True)
        self.assertTrue((root/'assembly.fasta').is_file());self.assertEqual(f.f.counts['fastp'],before['fastp']);self.assertEqual(f.f.counts['diamond_nr'],before['diamond_nr'])

    def test_export_requires_exactly_one_selection_and_has_no_assembly_flag(self):
        for tokens in (['-i','sample','-o','out'],['-i','sample','--bins','bins.tsv','--path','path.tsv','-o','out'],['-i','sample','--bins','bins.tsv','--assembly','a.fa','-o','out']):
            with self.subTest(tokens=tokens),contextlib.redirect_stderr(io.StringIO()),self.assertRaises(SystemExit) as stopped:export.cli(tokens)
            self.assertEqual(stopped.exception.code,2)
        for flag in ('--target-coverage','--timeout-h'):
            with self.subTest(flag=flag),contextlib.redirect_stderr(io.StringIO()),self.assertRaises(SystemExit):expansion.cli(['-i','sample','--bins','bins','-o','out',flag,'1'])

    def test_nested_expansion_reuses_work_and_export_finds_new_final_assembly(self):
        f=native_fixture.V2Tests();f.setUp();self.addCleanup(f.doCleanups)
        registry=f.prepare_v2(['none']);source=f.selection_text(registry,f.output/'selected.tsv')
        before={p:fingerprint(p) for p in f.output.rglob('*') if p.is_file()};out=f.output/'curated_bins_expanded';config=json.loads(f.config.read_text())
        original=pipeline.Runner.run;timeouts=[]
        def tool(runner,name,args,label,**kwargs):
            if name=='unicycler':timeouts.append(kwargs.get('timeout'))
            result=original(runner,name,args,label,**kwargs)
            if name=='unicycler':
                directory=Path(args[args.index('-o')+1]);(directory/'assembly.gfa').write_text(''.join('S\t'+cid+'\t'+seq+'\n' for cid,seq in pipeline.fasta(directory/'assembly.fasta')))
            return result
        tokens=['-i',str(f.output),'--bins',str(source),'-o',str(out),'-c',str(f.config)]
        with patch.object(quality,'preflight',return_value=(config['tools'],f.identities)),patch.object(expansion,'stream_mapping',side_effect=f.expansion_mapping),patch.object(pipeline.Runner,'run',tool),contextlib.redirect_stdout(io.StringIO()):
            expansion.cli(tokens);expansion.cli(tokens)
            proof=out/'expansion_run.json';saved=json.loads(proof.read_text());saved['context']['timeout']=4;saved['signature']=expansion.digest(saved['context']);proof.write_text(json.dumps(saved))
            for path in (out/'intermediate_files/versions').glob('*/*/result.json'):
                value=json.loads(path.read_text());candidate=value['candidate'];value['signature']=expansion.digest(dict(context=saved['context'],bin=candidate['seed'],mode=candidate['mode']));path.write_text(json.dumps(value))
            expansion.cli(tokens)
        self.assertEqual(timeouts,[None]);self.assertEqual({p:fingerprint(p) for p in before},before)
        self.assertTrue((out/'assembly.fasta').is_file());self.assertTrue((out/'assembly.gfa').is_file())
        self.assertEqual(json.loads((out/'expansion_run.json').read_text())['context']['target_coverage'],200)
        self.assertFalse((out/'final').exists());self.assertFalse((out/'versions').exists());self.assertTrue((out/'intermediate_files/versions').is_dir())
        self.assertEqual(len(build_catalog(out)['contigs']),1)
        native_graph=next((out/'intermediate_files/versions').glob('*/*/assembly.gfa'));sequence=next(pipeline.fasta(out/'assembly.fasta'))[1]
        native_graph.write_text('S\tnative\t*\tLN:i:'+str(len(sequence))+'\n')
        metadata={'schema':'metahopper-graph-path-1','source_graph':str(native_graph.relative_to(out)),'source_sha256':export.sha(native_graph)}
        tsv=out/'path.tsv';tsv.write_text('# metahopper-graph-path\t1\n# metadata\t'+json.dumps(metadata)+'\nstep\tsegment\torientation\toverlap_from_previous\tlength_bp\tsequence_sha256\n1\tnative\t+\t\t'+str(len(sequence))+'\t'+export.fingerprint(sequence)+'\n')
        export.cli(['-i',str(out),'--path',str(tsv),'-o',str(out/'selected_path.fasta')]);self.assertEqual(next(pipeline.fasta(out/'selected_path.fasta'))[1],sequence)
        final_registry=json.loads((out/'candidate_bins.json').read_text());tsv=f.selection_text(final_registry,f.root/'expanded_selection.tsv',{cid:'Expanded bin' for cid,_ in pipeline.fasta(out/'assembly.fasta')})
        export.cli(['-i',str(out),'--bins',str(tsv),'-o',str(out/'exported')]);self.assertEqual(len(list((out/'exported').glob('*.fasta'))),1)
        for path in (f.output,f.root,source.parent/'initial',f.output/'quality',source):
            with self.subTest(path=path),self.assertRaises(SystemExit):expansion.cli(['-i',str(f.output),'--bins',str(source),'-o',str(path)])

if __name__=='__main__':unittest.main()
