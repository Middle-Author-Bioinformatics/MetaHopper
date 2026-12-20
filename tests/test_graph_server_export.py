"""Renamed report contigs -> native graph paths -> server FASTA, without GFA uploads."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from helper_scripts import metahopper_export as export
from helper_scripts.metahopper_graph import build_catalog, copy_spades_graph, load_gfa
from helper_scripts._internal.metahopper_v2_report import saved_assembly_graph

REPO = Path(__file__).resolve().parents[1]


class GraphServerExportTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.addCleanup(self.tmp.cleanup)
        self.folder = Path(self.tmp.name)
        self.run = self.folder / 'sample'; self.run.mkdir()
        (self.run / 'v2_run.json').write_text('{}')
        self.initial = self.run / 'initial'
        (self.initial / 'final/assembly').mkdir(parents=True)
        (self.initial / 'megahit').mkdir()
        self.assembly = self.initial / 'final/assembly/consolidated_contigs.fasta'
        self.assembly.write_text('>MH_Alpha_1\nACGTT\n>MH_Beta_2\nTTAAC\n')
        (self.initial / 'megahit/final.contigs.fa').write_text('>k3_1\nACGTT\n>k3_2\nGTTAA\n')
        # Older provenance can contain IDs renamed by an intermediate exporter.
        (self.initial / 'final/assembly/contig_provenance.tsv').write_text(
            'final_contig\tsource_record\tsource_type\nMH_Alpha_1\tlost_name_1\toriginal\nMH_Beta_2\tlost_name_2\toriginal\n')
        self.gfa = self.initial / 'megahit/assembly.gfa'
        self.gfa.write_text('H\tVN:Z:1.0\tTS:Z:megahit_kmer_overlaps\nS\tk3_1\tACGTT\nS\tk3_2\tGTTAA\nL\tk3_1\t+\tk3_2\t+\t3M\n')
        self.metadata = dict(schema='metahopper-graph-path-1', catalogue_sha256=export.sha(self.assembly),
                             source_graph='megahit/assembly.gfa', source_sha256=export.sha(self.gfa))
        self.path = self.folder / 'path.tsv'
        self.path.write_text('# metahopper-graph-path\t1\n# metadata\t' + json.dumps(self.metadata) +
            '\nstep\tsegment\torientation\toverlap_from_previous\tlength_bp\tsequence_sha256\n'
            '1\tk3_1\t+\t\t5\t\n2\tk3_2\t+\t3M\t5\t\n')

    def test_exact_sequences_and_reverse_complements_recover_renamed_headers(self):
        catalogue = build_catalog(self.initial, contig_ids={'MH_Alpha_1', 'MH_Beta_2'}, compact=False)
        self.assertEqual(catalogue['contigs']['MH_Alpha_1'][0]['steps'], [['k3_1', '+']])
        self.assertEqual(catalogue['contigs']['MH_Beta_2'][0]['steps'], [['k3_2', '-']])
        embedded = saved_assembly_graph(self.run, {'MH_Alpha_1', 'MH_Beta_2'})
        self.assertEqual(embedded['source_sha256'], export.sha(self.gfa))
        self.assertIn('P\tMH_Alpha_1\tk3_1+\t*', embedded['gfa'])
        self.assertIn('P\tMH_Beta_2\tk3_2-\t*', embedded['gfa'])
        self.assertNotIn('\tACGTT', embedded['gfa'])

    def test_server_finds_original_graph_and_writes_overlap_checked_path_from_any_cwd(self):
        target = self.folder / 'path.fasta'
        result = subprocess.run([sys.executable, str(REPO / 'helper_scripts/metahopper_export.py'),
                                 '-i', str(self.run), '--path', str(self.path), '-o', str(target)],
                                cwd=self.folder, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(target.read_text(), '>selected_graph_path\nACGTTAA\n')

    @unittest.skipUnless(shutil.which('node'), 'Node needed for real browser path TSV')
    def test_actual_browser_tsv_is_accepted_by_server(self):
        embedded = saved_assembly_graph(self.run, {'MH_Alpha_1', 'MH_Beta_2'})
        script = """
const fs=require('node:fs'),core=require(process.argv[1]).core;
const data=JSON.parse(fs.readFileSync(0,'utf8')),p=new core.Parser([]);
data.graph.gfa.trimEnd().split('\\n').forEach(line=>p.add(line));
const display=core.extract(p.finish(),[{id:'MH_Alpha_1',length:5},{id:'MH_Beta_2',length:5}]);
if(display.matched!==2)throw Error('Renamed report IDs did not match');
const steps=[{id:'k3_1',orientation:'+',overlap:'',length:5},{id:'k3_2',orientation:'+',overlap:'3M',length:5}];
process.stdout.write(core.pathText(steps,data.metadata));
"""
        result = subprocess.run(['node', '-e', script, str(REPO / 'helper_scripts/_internal/metahopper_v2_graph.js')],
                                input=json.dumps(dict(graph=embedded, metadata=self.metadata)), text=True,
                                capture_output=True, check=True)
        self.path.write_text(result.stdout)
        out = self.folder / 'browser_path.fasta'
        export.cli(['-i', str(self.run), '--path', str(self.path), '-o', str(out)])
        self.assertIn('ACGTTAA', out.read_text())

    def test_saved_sample_also_resolves_bin_fastas_to_plain_directory(self):
        bins = self.folder / 'bins.tsv'
        bins.write_text('# metahopper-v2-curation\t1\n# metadata\t' + json.dumps({
            'schema': 'metahopper-v2-selection-1', 'catalogue_sha256': export.sha(self.assembly)}) +
            '\ncontig\tbin\nMH_Alpha_1\tAlpha\nMH_Beta_2\tBeta\n')
        out = self.folder / 'bin_fastas'
        export.cli(['-i', str(self.run), '--bins', str(bins), '-o', str(out)])
        self.assertTrue(out.is_dir())
        self.assertEqual(len(list(out.glob('*.fasta'))), 2)
        self.assertFalse(list(out.glob('*.zip')))

    def test_changed_graph_or_wrong_catalogue_cannot_publish_partial_fasta(self):
        target = self.folder / 'wrong.fasta'
        for change in ('graph', 'catalogue'):
            with self.subTest(change=change):
                path = self.gfa if change == 'graph' else self.assembly
                before = path.read_text(); path.write_text(before + '\n')
                with self.assertRaises(SystemExit):
                    export.cli(['-i', str(self.run), '--path', str(self.path), '-o', str(target)])
                self.assertFalse(target.exists()); path.write_text(before)
        self.assertFalse(list(self.folder.glob('.wrong.fasta.*')))

    def test_ambiguous_sequence_matches_do_not_guess_a_header(self):
        self.gfa.write_text(self.gfa.read_text() + 'S\tk3_duplicate\tACGTT\n')
        catalogue = build_catalog(self.initial, contig_ids={'MH_Alpha_1'}, compact=False)
        self.assertNotIn('MH_Alpha_1', catalogue['contigs'])
        self.assertIn('MH_Alpha_1', catalogue['unmapped'])

    def test_spades_graphs_keep_numeric_ids_separate_and_export_from_saved_sources(self):
        graphs=[]
        for label,seq in [('Alpha','AATTGGCC'),('Beta','CCGGAATT')]:
            folder=self.initial/'reassembly/genus'/label;folder.mkdir(parents=True)
            (folder/'assembly.fasta').write_text('>native\n'+seq+'\n')
            gfa=folder/'assembly.gfa';gfa.write_text('S\t1\t'+seq+'\n')
            (folder/'contig_graph_aliases.tsv').write_text('contig\tgfa_record\nnative\t1\n')
            graphs.append((label,seq,gfa))
        self.assembly.write_text(''.join('>MH_'+label+'\n'+seq+'\n' for label,seq,_ in graphs))
        (self.initial/'final/assembly/contig_provenance.tsv').write_text(
            'final_contig\tsource_record\tsource_type\tsource_rank\tsource_bin\n'+
            ''.join(f'MH_{label}\tnative\treassembled\tgenus\t{label}\n' for label,_,_ in graphs))
        embedded=saved_assembly_graph(self.run,{'MH_Alpha','MH_Beta'})
        self.assertEqual(len(embedded['graphs']),2)
        for item,(label,seq,gfa) in zip(embedded['graphs'],graphs):
            self.assertEqual(item['mapped_contigs'],['MH_'+label])
            self.assertIn('P\tMH_'+label+'\t1+',item['gfa'])
            metadata=dict(schema='metahopper-graph-path-1',catalogue_sha256=export.sha(self.assembly),
                          source_graph=item['name'],source_sha256=item['source_sha256'])
            self.path.write_text('# metahopper-graph-path\t1\n# metadata\t'+json.dumps(metadata)+
                '\nstep\tsegment\torientation\toverlap_from_previous\tlength_bp\tsequence_sha256\n1\t1\t+\t\t8\t\n')
            out=self.folder/(label+'.fasta')
            export.cli(['-i',str(self.run),'--path',str(self.path),'-o',str(out)])
            self.assertEqual(out.read_text(),'>selected_graph_path\n'+seq+'\n')

    def test_spades_contig_paths_are_authoritative_when_scaffold_names_differ(self):
        source=self.folder/'spades.gfa'
        source.write_text('H\tVN:Z:1.2\nS\t1\tACGTT\nS\t2\tGTTAA\nL\t1\t+\t2\t+\t3M\nP\tNODE_1_scaffold\t2+\t*\n')
        paths=self.folder/'contigs.paths';paths.write_text('NODE_1_contig\n1+,2+\nNODE_2_short\n2+\n')
        saved=self.folder/'saved.gfa'
        aliases=copy_spades_graph(source,paths,saved,['NODE_1_contig'])
        self.assertEqual(aliases,{'NODE_1_contig':'MH_CONTIG_PATH_1'})
        _,_,walks,_=load_gfa(saved,'saved')
        self.assertEqual(walks[aliases['NODE_1_contig']],[['1','+'],['2','+']])
        self.assertEqual(sum(l.startswith('L\t') for l in saved.read_text().splitlines()),1)


if __name__ == '__main__':
    unittest.main()
