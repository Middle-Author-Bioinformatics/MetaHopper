#!/usr/bin/env python3
"""MetaHopper: taxonomy partitions, assembly-graph review and optional functional annotation.

Workflow
  1  phyloFlash SSU survey                     (context only)
  2  fastp read QC
 2b  optional host-reference read subtraction
  3  MEGAHIT (or a supplied assembly) + contig length filter
  4  Prodigal ORFs + Tiara domain prefilter (eukarya/organelle contigs are not searched)
  5  DIAMOND vs NR on the first/spaced N ORFs per contig
  6  7.4 bitscore-weighted per-rank vote; Metazoa/Viridiplantae exclusion; fallback names
  7  stringent BWA mapping: coverage/breadth + one classified-seed read pool
  8  rank partitions (phylum..species) -> bins/<rank>/*.fasta, summaries, BinaRena table
  9  one pooled Unicycler second assembly
 10  second-assembly taxonomy against matched NR, SCGs, fresh bins/BinaRena, CheckM/QUAST
 11  optional inspection and a three-tab interactive HTML report

Composition is exported to BinaRena for manual curation. Manual bin expansion is separate.
"""
from __future__ import annotations
import argparse, contextlib, csv, gzip, json, os, shutil, signal, subprocess, sys, time, zlib
from collections import Counter, defaultdict
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ.setdefault(key, '1')
HERE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(HERE))
from bin._internal.metahopper_layout import run_path
from bin._internal.core import Taxonomy, fasta, tsv, phyloflash_abundance, Pools, stream_mapping, opn  # noqa: E402
from bin._internal import taxbin as tb  # noqa: E402
from bin._internal.metahopper_state import Checkpoints, fingerprint, sequence_digest, atomic_json, write_if_changed, output_lock, report_path  # noqa: E402
from bin._internal.metahopper_reads import ReadSet, read_set, qc_paths, finish_qc, load_qc, load_legacy_kraken_reads  # noqa: E402
from bin._internal import metahopper_nr_subset as nr_subset, metahopper_scg as scg  # noqa: E402

VERSION = '1.232'
PROKARYOTIC_TIARA = {'bacteria', 'archaea', 'prokarya'}
DEFAULT_DIAMOND_ARGS = ['--evalue', '1e-5', '--max-target-seqs', '25']
# The analyses enabled by -everything, keeping individual results instead of a tar archive.
PHYLOFLASH_ARGS = ['-emirge', '-poscov', '-treemap', '-html', '-log', '-taxlevel', '8']
BINNING_METHODS = ('spraynpray', 'metabat2', 'comebin', 'taxvamb')
DEFAULT_BINNING = ('metabat2', 'spraynpray')
POOLED_SEEDS = 'pooled'


def megahit_kmers(value):
    try:
        values = [int(k.strip()) for k in value.split(',')]
    except ValueError:
        raise argparse.ArgumentTypeError('MEGAHIT k-mers must be a comma-separated list of integers') from None
    if not values or any(k < 15 or k > 255 or k % 2 == 0 for k in values):
        raise argparse.ArgumentTypeError('MEGAHIT k-mers must be odd integers from 15 to 255')
    if any(b <= a or b - a > 28 for a, b in zip(values, values[1:])):
        raise argparse.ArgumentTypeError('MEGAHIT k-mers must increase strictly, with adjacent differences at most 28')
    return values


def binning_methods(values):
    """One method list for comma-separated and space-separated CLI input."""
    if isinstance(values, str): values = [values]
    names = [name.strip().lower() for value in values for name in value.split(',')]
    names = ['metabat2' if name == 'metabat' else name for name in names]
    unknown = set(names) - {*BINNING_METHODS, 'none', 'all'}
    if unknown: raise ValueError('Unknown binning method: ' + ', '.join(sorted(unknown)) +
                                 '; choose none, all, ' + ', '.join(BINNING_METHODS))
    names = list(dict.fromkeys(names))
    if 'none' in names:
        if len(names) != 1: raise ValueError('--binning none cannot be combined with a method')
        return []
    if 'all' in names: return list(BINNING_METHODS)
    return names


class BinningAction(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        try: methods = binning_methods(values)
        except ValueError as exc: parser.error(str(exc))
        setattr(namespace, self.dest, methods)


def saved_binning(arguments):
    methods = binning_methods(arguments.get('binning', []))
    # Older releases always did taxonomic binning, including --binning none.
    if arguments.get('binning_schema', 1) < 2 and 'spraynpray' not in methods:
        methods.insert(0, 'spraynpray')
    return methods


def taxonomic_bin_ranks(args):
    return args.ranks if 'spraynpray' in saved_binning(vars(args)) else []


def external_binning_methods(args):
    return [method for method in binning_methods(args.binning) if method != 'spraynpray']


def available_binning(methods, has_reads):
    methods = binning_methods(methods)
    skipped = [method for method in methods if method != 'spraynpray'] if not has_reads else []
    if not skipped: return methods, []
    reason = 'No reads available; skipping read-dependent binners: ' + ', '.join(skipped) + '.'
    note('WARNING: ' + reason)
    return [method for method in methods if method not in skipped], [
        dict(method=method, status='skipped', reason=reason) for method in skipped]


def note(message):
    print(time.strftime('[%H:%M:%S] ') + message, flush=True)


# ---------------------------------------------------------------------------------------
# Command runner (process-group kill on timeout / Ctrl-C)
# ---------------------------------------------------------------------------------------
class Runner:
    def __init__(self, config, out, memory):
        self.config, self.logdir = config, run_path(out, 'logs')
        self.logdir.mkdir(parents=True, exist_ok=True)
        self.env = dict(os.environ)
        self.env['JAVA_TOOL_OPTIONS'] = f'-Xms256m -Xmx{max(1, memory // 4)}g'
        self.commands = self.logdir / 'commands.jsonl'

    def command(self, tool, args):
        prefix = self.config.get('tools', {}).get(tool, [tool])
        if not isinstance(prefix, list) or not prefix: raise ValueError(f'tools.{tool} must be a nonempty JSON string array')
        return prefix + list(map(str, args))

    def record(self, cmd):
        with open(self.commands, 'a') as f:
            f.write(json.dumps(dict(time=time.strftime('%FT%T%z'), command=cmd)) + '\n')

    def run(self, tool, args, label, cwd=None, timeout=None, stdout=None):
        cmd = self.command(tool, args); self.record(cmd)
        log = self.logdir / (label + '.log')
        with open(log, 'wb') as f, contextlib.ExitStack() as stack:
            out = stack.enter_context(open(stdout, 'wb')) if stdout else f
            proc = subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT if not stdout else f,
                                    cwd=cwd, env=self.env, start_new_session=True)
            try:
                code = proc.wait(timeout=timeout)
            except BaseException as e:
                with contextlib.suppress(ProcessLookupError): os.killpg(proc.pid, signal.SIGTERM)
                try: proc.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    with contextlib.suppress(ProcessLookupError): os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                if isinstance(e, subprocess.TimeoutExpired):
                    raise RuntimeError(f'{tool} exceeded {timeout / 3600:.1f} h; killed. See {log}') from None
                raise
        if code: raise RuntimeError(f'{tool} exited {code}; see {log}')
        with open(self.commands, 'a') as f:
            f.write(json.dumps(dict(time=time.strftime('%FT%T%z'), label=label,
                                   status='completed', return_code=code, command=cmd)) + '\n')


def unicycler_requested(args):
    return bool(getattr(args,'add_unicycler',False))


def checkpoint_context(args, config):
    """Settings that change each result; resources such as threads do not invalidate successes."""
    def options(*names):
        return {name: getattr(args, name, None) for name in names}
    def tool(name):
        command = config.get('tools', {}).get(name, [name])
        return [command, fingerprint(shutil.which(command[0])) if command else None]
    vote = options('bitscore_range', 'max_hits_per_orf', 'min_support', 'support_denominator')
    vote['taxdump'] = fingerprint(config.get('taxdump'))
    partitions = dict(vote, **options('exclude_kingdoms', 'ranks', 'min_bin_length', 'min_bin_contigs',
                                     'reassemble_rank', 'reassemble_categories', 'max_bin_mbp'))
    partitions['skip_reassembly'] = not unicycler_requested(args)
    partitions['ranks'] = taxonomic_bin_ranks(args)
    ordination = options('binarena_kmers', 'binarena_methods', 'binarena_min_length',
                         'binarena_max_contigs', 'binarena_force', 'binarena_seed', 'binarena_include_excluded')
    filtering = options('prefilter', 'rescue_coding_density', 'rescue_eukarya', 'prefilter_audit')
    contexts = {
        'dbinfo': {'database': fingerprint(config.get('diamond_db')), 'tool': tool('diamond')},
        'phyloflash': {'database': fingerprint(config.get('phyloflash_db')), 'tool': tool('phyloFlash.pl')},
        'qc': dict(options('qc_min_length','no_merge_reads'),tool=tool('fastp'),retention_schema=2, trusted=fingerprint(getattr(args,'trusted_contigs',None))),
        'trusted_reads':dict(reference=fingerprint(getattr(args,'trusted_contigs',None)),tool=tool('bwa'),policy='either-mate-primary-v1'),
        'host_filter': dict(options('host_keep_orphans'), reference=fingerprint(getattr(args, 'host', None)),
                            aligner=tool('bowtie2'), builder=tool('bowtie2-build'), schema=1),
        'assembly': dict(options('min_contig_len'), tool=tool('megahit') if not args.assembly else None),
        'preliminary_prodigal': {'tool': tool('prodigal')},
        'tiara': dict(options('min_contig_len'), tool=tool('tiara')),
        'preliminary_diamond': dict(filtering, **options('max_orfs_per_contig', 'orf_selection'),
                                    database=fingerprint(config.get('diamond_db')), imported_hits=fingerprint(getattr(args, 'diamond_hits', None)),
                                    arguments=config.get('diamond_args', DEFAULT_DIAMOND_ARGS), tool=tool('diamond')),
        'preliminary_votes': vote,
        'mapping': dict(partitions, tool=tool('bwa'), read_stream_schema=3, strategy='pooled-unicycler-v1' if unicycler_requested(args) else 'pooled-spades-v1'),
        'preliminary_bins': dict(partitions, **ordination),
        'preliminary_plot': dict(partitions, **ordination),
        'reassembly': dict(partitions, **options('min_contig_len'),
                            assembler='pooled-unicycler-v1', unicycler=tool('unicycler'),
                            raw_reads=[fingerprint(args.read1), fingerprint(args.read2)]),
        'final': dict(partitions, **ordination, bwa=tool('bwa'), prodigal=tool('prodigal'), strategy='pooled-unicycler-v1' if unicycler_requested(args) else 'pooled-spades-v1'),
        'checkm': {'tool': tool('checkm'), 'ranks': args.ranks, 'enabled': args.checkm},
        'quast': {'tool': tool('quast'), 'ranks': taxonomic_bin_ranks(args), 'enabled': args.checkm, 'min_contig': 0},
        'inspection': dict(options('inspect', 'reassemble_rank'),
                           references=fingerprint(getattr(args, 'references', None), recursive=True),
                           tools={name: tool(name) for name in ('bowtie2', 'bowtie2-build', 'samtools',
                                                                'prodigal', 'diamond', 'mafft', 'iqtree2', 'iqtree')}),
    }
    # Per-bin reuse must also change when host filtering changes, even if a
    # supplied assembly and aggregate coverage/pool counts happen to be equal.
    if getattr(args, 'host', None): contexts['reassembly']['host_filter'] = contexts['host_filter']
    if not args.assembly and getattr(args, 'megahit_kmers', None):
        contexts['assembly']['megahit_kmers'] = args.megahit_kmers
    database = getattr(args, 'kraken2_profile_db', None)
    if database:
        contexts['kraken2_profile'] = dict(tool=tool('kraken2'), database=str(database),
            files=[fingerprint(Path(database) / name) for name in ('hash.k2d', 'opts.k2d', 'taxo.k2d')])
    return contexts


# ---------------------------------------------------------------------------------------
# FASTA helpers
# ---------------------------------------------------------------------------------------
def audit_reuse(args, config, out):
    """Predict early-stage reuse with the pipeline's real checks, without writes."""
    out = Path(out).resolve()
    previous = json.loads((out / 'run.json').read_text())
    old_config = previous.get('config')
    old_arguments = previous.get('arguments')
    previous_contexts = None
    if old_config and old_arguments:
        try:
            previous_contexts = checkpoint_context(argparse.Namespace(**old_arguments), old_config)
        except (AttributeError, TypeError, KeyError):
            # Missing old settings are not evidence for modern defaults.
            previous_contexts = None
    ck = Checkpoints.read_only(out, force=getattr(args, 'force_overwrite', False),
                               contexts=checkpoint_context(args, config), previous_contexts=previous_contexts)
    qdir = run_path(out, 'qc')
    qc_outputs = qc_paths(out, bool(args.read2))
    reads = []
    if args.read1:
        if (qdir / 'read_manifest.json').is_file(): reads = list(load_qc(out))
        else:
            reads = [qdir / 'qc.R1.fq.gz']
            if args.read2: reads += [qdir / 'qc.R2.fq.gz', qdir / 'qc.single.fq.gz']
    assembly = run_path(out, 'assembly/preliminary_contigs.fasta' if args.assembly else 'megahit/final.contigs.fa')
    assembly_outputs = [assembly]
    if getattr(args, 'assembly_graph', None):
        suffix = '.gfa.gz' if str(args.assembly_graph).endswith('.gz') else '.gfa'
        assembly_outputs.append(run_path(out, 'assembly') / ('preliminary_graph' + suffix))
    cdir = run_path(out, 'classification')
    specs = [('qc', [args.read1, args.read2], qc_outputs, [])] if args.read1 else []
    host = getattr(args, 'host', None) if args.read1 else None
    if host:
        from bin._internal.metahopper_host import host_outputs, load_host_reads
        try: host_reads = list(load_host_reads(out))
        except (OSError, ValueError, KeyError, TypeError): host_reads = host_outputs(out)[:-1]
        specs.append(('host_filter', [*reads, host], host_outputs(out), ['qc']))
        reads = host_reads
    kraken = getattr(args, 'kraken2_db', None)
    if kraken:
        reads = list(load_legacy_kraken_reads(out))
    specs += [('assembly', ([args.assembly] if args.assembly else reads) + [getattr(args, 'assembly_graph', None)],
               assembly_outputs, [] if args.assembly else ['host_filter' if host else 'qc']),
              ('preliminary_prodigal', [assembly], [cdir / 'orfs.faa', cdir / 'orfs.gff'], ['assembly'])]
    if args.prefilter == 'tiara':
        specs.append(('tiara', [assembly], [cdir / 'tiara.tsv'], ['assembly']))
    specs.append(('preliminary_diamond', [cdir / 'orfs.faa'] + ([cdir / 'tiara.tsv'] if args.prefilter == 'tiara' else []),
                  [run_path(out, 'diamond/hits.tsv')], ['preliminary_prodigal'] + (['tiara'] if args.prefilter == 'tiara' else [])))
    rows, statuses = [], {}
    for stage, inputs, outputs, dependencies in specs:
        missing = [str(path) for path in outputs if not path.is_file()]
        changed_upstream = [name for name in dependencies if statuses[name] != 'REUSE']
        record = ck.peek(stage, inputs=inputs, required=outputs, legacy_path=out / 'run.json')
        if record and not changed_upstream:
            status, reason = 'REUSE', 'Completion proof, settings, input and output metadata match'
        else:
            status = 'RECOMPUTE' if any(path.is_file() for path in outputs) else 'NEW'
            if getattr(args, 'force_overwrite', False):
                reason = '--force-overwrite was selected'
            elif missing:
                reason = 'Missing required output: ' + ', '.join(missing)
            elif changed_upstream:
                reason = 'Upstream stage would run again: ' + ', '.join(changed_upstream)
            else:
                reason = 'No matching successful checkpoint or eligible completed legacy run; settings, files or tools may have changed'
        statuses[stage] = status
        rows.append(dict(stage=stage, status=status, reason=reason, outputs=list(map(str, outputs)),
                         retained=any(path.is_file() for path in outputs)))
    return rows


def write_fasta(path, records, wrap=70):
    """7.4 write_fasta: plain, 70-column."""
    with open(path, 'w') as fh:
        for sid, seq in records:
            fh.write(f'>{sid}\n')
            for i in range(0, len(seq), wrap): fh.write(seq[i:i + wrap] + '\n')


def length_filter(source, dest, min_len):
    """Keep contigs >= min_len; ID = first header token (MEGAHIT names kept)."""
    stats = Counter(); seen = set()
    with open(dest, 'w') as f:
        for name, seq in fasta(source):
            sid = name.split()[0]
            if sid in seen: raise ValueError(f'Duplicate contig ID in assembly: {sid}')
            seen.add(sid)
            if len(seq) < min_len:
                stats['removed'] += 1; stats['removed_bp'] += len(seq); continue
            stats['kept'] += 1; stats['kept_bp'] += len(seq)
            f.write(f'>{sid}\n{seq}\n')
    return dict(stats, min_len=min_len)


def load_sequences(path):
    return {name.split()[0]: seq.upper() for name, seq in fasta(path)}


# ---------------------------------------------------------------------------------------
# ORFs, Tiara prefilter, DIAMOND query
# ---------------------------------------------------------------------------------------
def orf_table(faa):
    coding, orfs = Counter(), Counter()
    with open(faa) as f:
        for line in f:
            if line.startswith('>'):
                p = line[1:].split(' # ')
                c = tb.contig_of(p[0])
                coding[c] += abs(int(p[2]) - int(p[1])) + 1; orfs[c] += 1
    return coding, orfs


def tiara_calls(path):
    calls = {}
    with open(path) as f:
        next(f, None)
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) >= 3: calls[p[0].split()[0]] = (p[1], p[2])
    return calls


def prefilter_decisions(seqs, tiara, coding, orfs, rescue, rescue_eukarya, audit_fraction):
    """Tiara bacteria/archaea/prokarya -> search. Tiara eukarya -> removed (unless
    --rescue-eukarya and coding density > --rescue-coding-density). Unknown/organelle ->
    searched when coding density > threshold. A deterministic audit sample of removed
    contigs is searched in the same DIAMOND run and classified normally."""
    cut = int(audit_fraction * 2 ** 32); rows = {}
    for c, seq in seqs.items():
        n = len(seq); c1, c2 = tiara.get(c, ('unknown', 'n/a'))
        dens = min(1.0, coding[c] / n) if n else 0.0
        if c1 in PROKARYOTIC_TIARA: d = 'search'
        elif c1 == 'eukarya' and not rescue_eukarya: d = 'skip_eukarya'
        elif dens > rescue: d = 'search_rescued_coding_density'
        elif c1 == 'organelle': d = 'skip_organelle'
        elif c1 == 'eukarya': d = 'skip_eukarya'
        else: d = 'skip_unknown'
        audit = d.startswith('skip') and orfs[c] > 0 and zlib.crc32(c.encode(), 17) < cut
        rows[c] = dict(contig=c, length=n, tiara=c1, tiara_stage2=c2, orfs=orfs[c],
                       coding_density=round(dens, 4), decision=d, audited=audit)
    return rows


def select_orfs(n, cap, mode):
    if cap is None or n <= cap: return None   # all
    if mode == 'first': return set(range(1, cap + 1))
    if cap == 1: return {1 + (n - 1) // 2}
    return {1 + round(i * (n - 1) / (cap - 1)) for i in range(cap)}


def write_query(faa, dest, contigs, orf_counts, cap, mode):
    total = sent = 0; chosen = {}
    with open(faa) as f, open(dest, 'w') as o:
        write = False
        for line in f:
            if line.startswith('>'):
                total += 1
                orf = line[1:].split(' # ', 1)[0]; c, idx = orf.rsplit('_', 1)
                if contigs is not None and c not in contigs: write = False
                else:
                    if c not in chosen: chosen[c] = select_orfs(orf_counts[c], cap, mode)
                    sel = chosen[c]; write = sel is None or int(idx) in sel
                sent += write
            if write: o.write(line)
    return total, sent


def orf_limit(value):
    if str(value).lower() == 'all': return 'all'
    try: n = int(value)
    except ValueError: raise argparse.ArgumentTypeError("must be a positive integer or 'all'")
    if n < 1: raise argparse.ArgumentTypeError("must be a positive integer or 'all'")
    return n


# ---------------------------------------------------------------------------------------
# Tables (7.4 formats)
# ---------------------------------------------------------------------------------------
CLASS_HEADER = (['contig', 'length_bp', 'GC_percent', 'coding_density', 'n_cds', 'mean_depth', 'covered_fraction',
                 'triage_call', 'excluded_gene_density', 'refinement_status', 'n_orfs', 'n_orfs_with_hits']
                + [x for r in tb.ORDER for x in (r, f'{r}_support')]
                + ['excluded_animal_plant', 'tiara_class', 'prefilter_decision', 'diamond_searched'])


def fmt(v, spec, na='NA'):
    return na if v is None else format(v, spec)


def write_classification(path, ids, seqs, calls, cov, breadth, coding, orfs, hits, pre, excluded_kingdom, prefilter_excluded):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(CLASS_HEADER)
        for c in ids:
            s = seqs[c]; n = len(s); p = pre.get(c, {})
            res = calls.get(c, {}).get('calls') or tb.empty_calls()
            gc = 100.0 * (s.count('G') + s.count('C')) / n if n else 0.0
            row = [c, n, f'{gc:.3f}', fmt(min(1.0, coding[c] / n) if n and c in coding else None, '.5f'),
                   orfs.get(c, 'NA'), fmt(cov.get(c), '.5f'), fmt(breadth.get(c), '.5f'),
                   p.get('decision', 'not_evaluated'), c in prefilter_excluded, 'not_evaluated',
                   orfs.get(c, 0), hits.get(c, 0)]
            for r in tb.ORDER: row += list(res[r])
            row += [c in excluded_kingdom, p.get('tiara', 'NA'), p.get('decision', 'NA'),
                    bool(p) and (p.get('decision', '').startswith('search') or p.get('audited', False))]
            w.writerow(row)


def write_binarena(path, ids, seqs, calls, labels_by_rank, bin_rank, part, cov, breadth, coding, orfs,
                   pre, excluded, columns, bin_ranks):
    names = list(columns)
    header = (['ID', 'length', 'GC', 'coverage', 'covered_fraction', 'coding_density', 'n_cds']
              + [f'taxon_{r}' for r in bin_ranks]
              + ['bin', 'taxon_support', 'triage', 'refinement_status', 'gc_outlier', 'coverage_outlier',
                 'joint_outlier', 'retained'] + names)
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(header)
        for c in ids:
            s = seqs[c]; n = len(s)
            res = calls.get(c, {}).get('calls') or tb.empty_calls()
            d = cov.get(c); b = breadth.get(c)
            row = [c, n, f'{100.0 * tb.gc_degenerate(s) / n:.2f}' if n else '0.00',
                   f'{d:.4f}' if d is not None else '', f'{b:.4f}' if b is not None else '',
                   f'{min(1.0, coding[c] / n):.4f}' if n and c in coding else 'NA', orfs.get(c, 'NA')]
            row += [labels_by_rank[r].get(c, tb.UNCLASSIFIED) for r in bin_ranks]
            row += [tb.sanitize(part[c]) if c in part and c not in excluded else 'excluded' if c in excluded else '',
                    f'{res[bin_rank][1]:.4f}', pre.get(c, {}).get('decision', 'NA'), 'not_evaluated',
                    'false', 'false', 'false', 'false' if c in excluded else 'true']
            for nm in names:
                v = columns[nm].get(c); row.append(f'{v:.6f}' if v is not None else '')
            w.writerow(row)


def write_rank_bins(base, bin_ranks, partitions, seqs, unclassified_shared):
    """bins/<rank>/<bin>.fasta + bin_membership.tsv + summary.tsv; Unclassified shared via symlink."""
    gc = {c: s.count('G') + s.count('C') for c, s in seqs.items()}
    lengths = {c: len(s) for c, s in seqs.items()}
    unclassified_sets = {r: frozenset(c for c, l in partitions[r].items() if l == tb.UNCLASSIFIED) for r in bin_ranks}
    common = None
    if len(set(unclassified_sets.values())) == 1 and next(iter(unclassified_sets.values())):
        common = next(iter(unclassified_sets.values()))
        write_fasta(unclassified_shared, ((c, seqs[c]) for c in seqs if c in common))
    summaries = {}
    for r in bin_ranks:
        d = base / r
        if d.exists(): shutil.rmtree(d)
        d.mkdir(parents=True)
        groups = defaultdict(list)
        for c, l in partitions[r].items(): groups[tb.sanitize(l)].append(c)
        rows = []
        for name in sorted(groups):
            members = groups[name]; path = d / f'{name}.fasta'
            if name == tb.UNCLASSIFIED and common is not None:
                path.symlink_to(os.path.relpath(unclassified_shared, d))
            else:
                write_fasta(path, ((c, seqs[c]) for c in members))
            st = tb.bin_stats(members, lengths, gc)
            rows.append(dict(bin=name, **st, completeness_percent='NA', contamination_percent='NA',
                             strain_heterogeneity_percent='NA', marker_lineage='NA'))
        with open(d / 'bin_membership.tsv', 'w') as fh:
            fh.write('contig\tbin\n')
            for c, l in partitions[r].items(): fh.write(f'{c}\t{tb.sanitize(l)}\n')
        tsv(d / 'summary.tsv', rows, tb.SUMMARY_FIELDS)
        summaries[r] = {row['bin']: row for row in rows}
        note(f'     {r:<8} {len(groups):>4} bins ({sum(1 for g in groups if g != tb.UNCLASSIFIED)} named), '
             f'Unclassified {sum(lengths[c] for c in groups.get(tb.UNCLASSIFIED, [])) / 1e6:,.2f} Mbp')
    return summaries


def paf_retention(paf, original_lengths, min_identity=0.95):
    """7.4 paf_retention: union of aligned original spans at >= min_identity."""
    intervals = defaultdict(list)
    with open(paf) as fh:
        for line in fh:
            f = line.rstrip().split('\t')
            if len(f) < 12 or f[0] not in original_lengths: continue
            if int(f[10]) <= 0 or int(f[9]) / int(f[10]) < min_identity: continue
            lo, hi = max(0, int(f[2])), min(original_lengths[f[0]], int(f[3]))
            if hi > lo: intervals[f[0]].append((lo, hi))
    aligned = 0
    for spans in intervals.values():
        end = 0
        for lo, hi in sorted(spans):
            aligned += max(0, hi - max(lo, end)); end = max(end, hi)
    return aligned / max(1, sum(original_lengths.values()))


def candidate_safety(before, after, retained, min_retained=0.95, max_inflation=1.25):
    ratio = after['total_length_bp'] / max(1, before['total_length_bp'])
    if retained < min_retained or ratio < min_retained: return 'rejected_sequence_loss'
    if ratio > max_inflation: return 'rejected_length_inflation'


def candidate_decision(before, after, retained, min_retained=0.95, max_inflation=1.25):
    """Compare QUAST contiguity after applying sequence-retention safeguards."""
    unsafe = candidate_safety(before, after, retained, min_retained, max_inflation)
    if unsafe: return unsafe
    if after['num_contigs'] <= before['num_contigs'] * 0.9 or after['N50'] >= max(1, before['N50']) * 1.2:
        return 'accepted'
    return 'rejected_no_gain'


# ---------------------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------------------
def validate(args, config):
    scg.marker_catalogue(args.scg_hmm)
    if getattr(args, 'kraken2_profile_db', None):
        from bin._internal.metahopper_profiles import preflight_kraken
        args.kraken2_profile_db = str(preflight_kraken(config, args.kraken2_profile_db))
    if getattr(args, 'diamond_hits', None) and not args.assembly:
        raise ValueError('--diamond-hits requires --assembly')
    for p in [getattr(args, 'diamond_hits', None), args.read1, args.read2, args.assembly, getattr(args, 'assembly_graph', None),
              getattr(args,'host',None) if args.read1 else None,getattr(args,'trusted_contigs',None)]:
        if p and not Path(p).is_file(): raise ValueError(f'Input file does not exist: {p}')
    for key in ('diamond_db', 'taxdump'):
        if not config.get(key): raise ValueError(f'Missing config key: {key}')
        if not Path(config[key]).exists(): raise ValueError(f'{key} does not exist: {config[key]}')
    for name in ('nodes.dmp', 'names.dmp'):
        if not (Path(config['taxdump']) / name).is_file(): raise ValueError(f'Missing taxdump/{name}')
    bad = [r for r in args.ranks if r not in tb.ORDER[2:]]
    if not args.ranks: raise ValueError('--ranks must contain at least one taxonomic rank')
    if bad: raise ValueError(f'--ranks must be drawn from {",".join(tb.ORDER[2:])}; got {bad}')
    tax_ranks = taxonomic_bin_ranks(args)
    if args.read1 and tax_ranks and unicycler_requested(args) and args.reassemble_rank not in tax_ranks:
        raise ValueError('--reassemble-rank must be one of --ranks')
    required = ['prodigal', 'diamond', 'hmmsearch']
    if args.read1: required += ['fastp', 'bwa']
    if args.read1 and getattr(args, 'host', None): required += ['bowtie2', 'bowtie2-build']
    # phyloFlash dependencies are checked inside its nonfatal stage.
    if args.prefilter == 'tiara': required.append('tiara')
    if not args.assembly: required.append('megahit')
    if args.read1 and args.binning and unicycler_requested(args): required.append('unicycler')
    if args.checkm and tax_ranks: required.append('checkm')
    if tax_ranks and (args.checkm or (args.read1 and unicycler_requested(args))):
        from bin._internal.metahopper_v2_quality import quast_tools
        from bin.metahopper_binning import probe
        config['tools'] = quast_tools(config)
        probe(config['tools'], 'quast', ['--help'], ['--min-contig', '--threads'])
    for name in required:
        command = config.get('tools', {}).get(name, [name])
        if not isinstance(command, list) or not command or not all(isinstance(x, str) for x in command):
            raise ValueError(f'tools.{name} must be an executable/prefix array')
        if not shutil.which(command[0]): raise ValueError(f'Missing executable for {name}: {command[0]}')
    from bin.metahopper_binning import probe
    probe(config.get('tools', {}), 'hmmsearch', ['-h'], ['--domtblout', '--cut_ga'])
    if args.checkm and (external_binning_methods(args) or getattr(args,'curation_workflow',False) and args.binning):
        from bin._internal.metahopper_v2_quality import preflight
        config['tools'], args._candidate_quality_identity = preflight(config)
    if args.read1 and args.binning and unicycler_requested(args):
        probe(config.get('tools',{}),'unicycler',['--help_all'],['--mode','--spades_options'])
    if args.read1 and tax_ranks and args.inspect != 'off' and not (HERE / 'bin/metahopper_inspect.py').is_file():
        raise ValueError('bin/metahopper_inspect.py is missing from this checkout (or use --inspect off)')
    if not (HERE / 'bin/metahopper_report.py').is_file() and not args.skip_report:
        raise ValueError('bin/metahopper_report.py is missing from this checkout (or use --skip-report)')
    if args.threads < 1 or args.memory < 4: raise ValueError('Use at least 1 thread and 4 GB memory.')
    if getattr(args, 'qc_min_length', 50) < 30: raise ValueError('--qc-min-length must be at least 30 bp')
    if tax_ranks and getattr(args, 'annotate', None) == 'bakta':
        from bin.metahopper_annotate import validate_config
        validate_config(config)
        if args.annotation_rank not in args.ranks:
            raise ValueError('--annotation-rank must be one of --ranks')
        if args.annotation_timeout_h < 0:
            raise ValueError('--annotation-timeout-h must be nonnegative')
    if tax_ranks and getattr(args, 'pathways', None) == 'pathwaygenie':
        from bin.metahopper_pathways import preflight_runtime
        from bin.metahopper_annotate import validate_config as validate_bakta
        validate_bakta(config)
        preflight_runtime(config, args.threads, args.pathway_jobs)
        if args.pathway_rank not in args.ranks:
            raise ValueError('--pathway-rank must be one of --ranks')
    if external_binning_methods(args):
        from bin.metahopper_binning import check_method
        for method in external_binning_methods(args): check_method(config.get('tools', {}), method)
    import sklearn, numpy  # noqa: F401  (fail early if missing)
    if args.read1: import pysam  # noqa: F401


# ---------------------------------------------------------------------------------------
# Stages
# ---------------------------------------------------------------------------------------
def stage_phyloflash(runner,args,config,out,ck,*,fatal=False):
    if args.skip_phyloflash or not args.read1:
        ck.skip('phyloflash','No reads supplied or --skip-phyloflash');return None
    status=run_path(out, 'phyloflash/status.json')
    try:
        if not config.get('phyloflash_db'):
            raise ValueError('phyloflash_db is missing or unavailable')
        _run_phyloflash(runner,args,config,out,ck)
        record=dict(status='completed',log=str(run_path(out, 'logs/phyloflash.log')))
    except (OSError,EOFError,ValueError,RuntimeError,subprocess.SubprocessError) as exc:
        log=run_path(out, 'logs/phyloflash.log');log.parent.mkdir(exist_ok=True)
        with log.open('a') as handle:handle.write('\nMetaHopper: '+str(exc)+'\n')
        record=dict(status='failed',error=str(exc),log=str(log),log_relative='logs/phyloflash.log')
        ck.fail('phyloflash',str(exc))
        note(('phyloFlash failed. Log: ' if fatal else 'WARNING: phyloFlash failed; continuing with QC and assembly. Log: ')+str(log))
    status.parent.mkdir(parents=True,exist_ok=True)
    atomic_json(status,record)
    if fatal and record['status']=='failed':raise RuntimeError(record['error']+'; see '+record['log'])
    return record


def _run_phyloflash(runner, args, config, out, ck):
    if args.skip_phyloflash or not args.read1:
        ck.skip('phyloflash', 'No reads supplied or --skip-phyloflash'); note('1    phyloFlash skipped'); return
    completed = run_path(out, 'phyloflash/phyloflash_all.tsv')
    report = run_path(out, 'phyloflash/sample.phyloFlash.html')
    if ck.get('phyloflash', inputs=[args.read1, args.read2], options=PHYLOFLASH_ARGS,
              required=[completed, report]): return
    note('1    phyloFlash SSU survey: SPAdes, EMIRGE, positional coverage and interactive HTML')
    directory = run_path(out, 'work/phyloflash')
    if directory.exists(): shutil.rmtree(directory)
    directory.mkdir(parents=True)
    with opn(args.read1) as f:
        f.readline(); length = len(f.readline().strip())
    cmd = ['-lib', 'sample', '-read1', args.read1, '-dbhome', config['phyloflash_db'], '-CPUs', args.threads,
           '-readlength', min(max(length, 50), 500), *PHYLOFLASH_ARGS]
    if args.read2: cmd += ['-read2', args.read2]
    runner.run('phyloFlash.pl', cmd, 'phyloflash', cwd=directory)
    source = directory / 'sample.phyloFlash.NTUfull_abundance.csv'
    if not source.exists(): raise RuntimeError('phyloFlash produced no NTU abundance CSV; see logs/phyloflash.log')
    abundance = phyloflash_abundance(source)
    html_report = directory / 'sample.phyloFlash.html'
    if not html_report.is_file() or not html_report.stat().st_size:
        raise RuntimeError('phyloFlash produced no HTML report; see logs/phyloflash.log')
    destination = run_path(out, 'phyloflash')
    if destination.exists(): shutil.rmtree(destination)
    destination.mkdir()
    # phyloFlash has already removed its temporary mapping/assembly files. Preserve
    # its surviving reports, sequences, alignments, trees and statistics together.
    for path in directory.iterdir():
        if path.is_file(): shutil.copy2(path, destination / path.name)
    shutil.copy(source, destination / 'NTUfull_abundance.csv')
    tsv(run_path(out, 'phyloflash/phyloflash_all.tsv'), abundance,
        ['lineage', 'ssu_count', 'retained', 'reason', 'rank_retained', 'fraction_all_ssu', 'fraction_retained_ssu'])
    shutil.rmtree(directory)
    ck.done('phyloflash', sorted(destination.iterdir()))


def stage_qc(runner, args, out, ck):
    qdir = run_path(out, 'qc'); qc1, qc2 = qdir / 'qc.R1.fq.gz', qdir / 'qc.R2.fq.gz'
    outputs = qc_paths(out, bool(args.read2))
    if ck.get('qc', inputs=[args.read1, args.read2], required=outputs,
              legacy_path=run_path(out, 'logs/previous_run.json')): return load_qc(out)
    note('2    Read QC (fastp): retain pairs, merged fragments and passing orphans')
    qdir.mkdir(exist_ok=True)
    cmd = ['-i', args.read1, '-o', qc1, '--thread', min(args.threads, 16), '--qualified_quality_phred', '20',
           '--unqualified_percent_limit', '40', '--length_required', str(getattr(args, 'qc_min_length', 50)), '--cut_right', '--cut_right_mean_quality', '20',
           '--json', qdir / 'fastp.json', '--html', qdir / 'fastp.html']
    if args.read2:
        for path in outputs:
            path.unlink(missing_ok=True)
        cmd += ['-I', args.read2, '-O', qc2, '--detect_adapter_for_pe',
                '--unpaired1', qdir / 'qc.orphan.R1.fq.gz', '--unpaired2', qdir / 'qc.orphan.R2.fq.gz']
        if not getattr(args, 'no_merge_reads', False):
            cmd += ['--merge', '--merged_out', qdir / 'qc.merged.fq.gz',
                    '--overlap_len_require', '30', '--overlap_diff_limit', '5', '--overlap_diff_percent_limit', '10']
    runner.run('fastp', cmd, 'fastp')
    reads = finish_qc(out, bool(args.read2))
    ck.done('qc', outputs)
    return reads


def stage_host_filter(runner, args, out, reads, ck):
    host = getattr(args, 'host', None)
    if not host:
        ck.skip('host_filter', 'Disabled; no --host FASTA')
        return reads
    from bin._internal.metahopper_host import filter_host, host_outputs, load_host_reads
    inputs = [*reads, host]
    if ck.get('host_filter', inputs=inputs, required=host_outputs(out)):
        return load_host_reads(out)
    note('2b   Host read subtraction (Bowtie2); before assembly')
    cache = getattr(args, 'host_cache_dir', None) or (Path(os.environ.get('XDG_CACHE_HOME', str(Path.home() / '.cache'))) / 'metahopper/host-index')
    retained = filter_host(runner, host, reads, out, args.threads, cache, getattr(args, 'host_keep_orphans', False))
    summary = json.loads((run_path(out, 'host_filter/summary.json')).read_text())
    counts = summary['counts']
    note(f'     host subtraction removed {counts["removed_reads"]:,} / {counts["input_reads"]:,} post-QC records ({summary["removed_fraction"]:.1%})')
    ck.done('host_filter', host_outputs(out))
    return retained


def stage_retained_reads(runner, args, out, ck):
    if not args.read1:
        ck.skip('qc', 'No reads supplied')
        ck.skip('host_filter', 'No reads supplied')
        return ReadSet()
    if not getattr(args, 'kraken2_db', None):
        from bin._internal.metahopper_trusted import recruit
        qc_args=recruit(runner,args,out,ck)
        reads=stage_qc(runner,qc_args,out,ck)
        return stage_host_filter(runner, args, out, reads, ck)
    # Old runs may reuse their saved reads, but cannot rerun the retired filter.
    reads = load_legacy_kraken_reads(out)
    reusable = ck.peek('qc', inputs=[args.read1, args.read2], required=qc_paths(out, bool(args.read2)),
                       legacy_path=run_path(out, 'logs/previous_run.json'))
    if reusable and getattr(args, 'host', None):
        from bin._internal.metahopper_host import host_outputs
        reusable = ck.peek('host_filter', inputs=[*load_qc(out), args.host], required=host_outputs(out))
    if not reusable:
        raise ValueError('Kraken2 filtering has been removed. This saved run needs read processing again; '
                         'use its original MetaHopper version or start a new output directory without Kraken2.')
    note('     reuse: saved reads from a legacy Kraken2-filtered run; Kraken2 is not run')
    return reads


def stage_megahit_graph(out, ck, force=False):
    """Save the default graph independently of the expensive assembly cache."""
    from bin.metahopper_graph import export_megahit_graph
    directory = run_path(out, 'megahit')
    outputs = [directory / 'assembly.gfa', directory / 'assembly_graph.json']
    cached = ck.get('megahit_graph', inputs=[directory / 'final.contigs.fa'],
                    options={'export_schema': 2}, required=outputs)
    if cached and not force:
        return True
    if cached:
        ck.start('megahit_graph', 'Explicit graph rebuild')
    try:
        exported = export_megahit_graph(out, force=force)
        ck.done('megahit_graph', outputs)
        note(f'     MEGAHIT graph: {exported["segments"]:,} segments; {exported["links"]:,} links '
             f'({exported["source_scope"]}); saved to {directory / "assembly.gfa"}')
        return True
    except (OSError, ValueError) as exc:
        ck.fail('megahit_graph', str(exc))
        note(f'WARNING: MEGAHIT graph export failed: {exc}. Assembly retained; work/megahit preserved for retry.')
        return False


def stage_assembly(runner, args, out, reads, ck):
    if args.assembly: path = run_path(out, 'assembly/preliminary_contigs.fasta')
    else: path = run_path(out, 'megahit/final.contigs.fa')
    inputs = ([args.assembly] if args.assembly else list(reads)) + [getattr(args, 'assembly_graph', None)]
    from bin._internal.metahopper_layout import modern,retain,publish_graphs
    outputs = [path]+([Path(out)/'raw_assembly.fasta'] if modern(out) else [])
    if getattr(args, 'assembly_graph', None):
        suffix = '.gfa.gz' if str(args.assembly_graph).endswith('.gz') else '.gfa'
        outputs.append(run_path(out, 'assembly') / ('preliminary_graph' + suffix))
    if ck.get('assembly', inputs=inputs, required=outputs, legacy_path=run_path(out, 'logs/previous_run.json')):
        # Backfill graphs for completed runs without assembling reads again.
        if not args.assembly and stage_megahit_graph(out, ck, getattr(args, 'force_overwrite', False)):
            shutil.rmtree(run_path(out, 'work/megahit'), ignore_errors=True)
        publish_graphs(out)
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    if args.assembly:
        note('3    Preliminary assembly: supplied FASTA'); source = Path(args.assembly)
    else:
        note('3    Preliminary assembly (MEGAHIT)')
        mdir = run_path(out, 'work/megahit')
        if mdir.exists(): shutil.rmtree(mdir)
        dataset = read_set(reads)
        cmd = (['-1', dataset.paired[0], '-2', dataset.paired[1]] if dataset.paired else [])
        if dataset.singles: cmd += ['-r', ','.join(map(str, dataset.singles))]
        if getattr(args, 'megahit_kmers', None): cmd += ['--k-list', ','.join(map(str, args.megahit_kmers))]
        runner.run('megahit', cmd + ['-o', mdir, '-t', args.threads, '-m', args.memory * 1024 ** 3,
                                     '--min-contig-len', args.min_contig_len], 'megahit')
        source = mdir / 'final.contigs.fa'
    if modern(out):retain(source,Path(out)/'raw_assembly.fasta')
    from bin._internal.metahopper_contigs import assembler_metrics,write_metrics
    write_metrics(run_path(out, 'assembly/source_metrics.tsv'),assembler_metrics(source))
    tmp = path.with_suffix('.tmp')
    stats = length_filter(source, tmp, args.min_contig_len)
    if not stats.get('kept'): raise RuntimeError(f'No preliminary contigs >= {args.min_contig_len} bp.')
    tmp.replace(path)
    graph = getattr(args, 'assembly_graph', None)
    if graph:
        gdir = run_path(out, 'assembly'); gdir.mkdir(exist_ok=True)
        suffix = '.gfa.gz' if str(graph).endswith('.gz') else '.gfa'
        shutil.copy2(graph, gdir / ('preliminary_graph' + suffix))
    (path.parent / 'length_filter.json').write_text(json.dumps(stats, indent=2) + '\n')
    note(f'     length filter (>= {args.min_contig_len:,} bp): kept {stats.get("kept", 0):,} contigs '
         f'({stats.get("kept_bp", 0) / 1e6:,.1f} Mbp), removed {stats.get("removed", 0):,} ({stats.get("removed_bp", 0) / 1e6:,.1f} Mbp)')
    ck.done('assembly', outputs)
    if not args.assembly and stage_megahit_graph(out, ck, getattr(args, 'force_overwrite', False)):
        shutil.rmtree(run_path(out, 'work/megahit'), ignore_errors=True)
    publish_graphs(out)
    return path


def run_diamond(runner, args, config, query, hits, temp, label, *, reduced=False):
    temp.mkdir(parents=True, exist_ok=True)
    tmp_hits = hits.with_suffix('.partial')
    extra = config.get('diamond_args', DEFAULT_DIAMOND_ARGS)
    fields = ['qseqid', 'sseqid', 'pident', 'length', 'evalue', 'bitscore']
    if not reduced: fields += ['staxids', 'full_sseq']
    database = nr_subset.reference_paths(Path(getattr(args,'out',None) or hits.parents[2]))[2] if reduced else config['diamond_db']
    runner.run('diamond', ['blastp', '--db', database, '--query', query, '--out', tmp_hits,
                           '--threads', args.threads, *extra, '--tmpdir', temp,
                           '--outfmt', '6', *fields], label)
    if reduced:
        nr_subset.restore_taxonomy(tmp_hits, hits, nr_subset.reference_paths(Path(getattr(args,'out',None) or hits.parents[2]))[1])
    else:
        nr_subset.split_primary(tmp_hits, hits, hits.parent.parent)
    tmp_hits.unlink(missing_ok=True)
    shutil.rmtree(temp, ignore_errors=True)


def classify_assembly(runner, args, config, out, assembly, seqs, tax, ck, warnings, label='preliminary'):
    """Prodigal -> Tiara prefilter -> DIAMOND -> per-rank vote. Returns everything downstream needs."""
    cdir = run_path(out, 'classification' if label == 'preliminary' else 'final/classification')
    cdir.mkdir(parents=True, exist_ok=True)
    faa = cdir / 'orfs.faa'
    if not ck.get(f'{label}_prodigal', inputs=[assembly], required=[faa, cdir / 'orfs.gff'],
                  legacy_path=run_path(out, 'logs/previous_run.json')):
        note(f'4    {label}: Prodigal ORFs')
        runner.run('prodigal', ['-i', assembly, '-a', faa, '-o', cdir / 'orfs.gff', '-f', 'gff', '-p', 'meta', '-q'],
                   f'{label}_prodigal')
        ck.done(f'{label}_prodigal', [faa, cdir / 'orfs.gff'])
    coding, orfs = orf_table(faa)
    pre, selected = {}, None
    if args.prefilter == 'tiara' and label == 'preliminary':
        tpath = cdir / 'tiara.tsv'
        if not ck.get('tiara', inputs=[assembly], required=[tpath], legacy_path=run_path(out, 'logs/previous_run.json')):
            note('4    Tiara domain prefilter')
            runner.run('tiara', ['-i', assembly, '-o', tpath, '-m', args.min_contig_len, '-t', args.threads, '--probabilities'],
                       'tiara')
            ck.done('tiara', [tpath])
        pre = prefilter_decisions(seqs, tiara_calls(tpath), coding, orfs, args.rescue_coding_density,
                                  args.rescue_eukarya, args.prefilter_audit)
        selected = {c for c, r in pre.items() if r['decision'].startswith('search') or r['audited']}
        by = defaultdict(lambda: [0, 0])
        for r in pre.values(): by[r['decision']][0] += 1; by[r['decision']][1] += r['length']
        for k, (n, bp) in sorted(by.items()): note(f'       {k}: {n:,} contigs, {bp / 1e6:,.2f} Mbp')
        note(f'       audit sample: {sum(r["audited"] for r in pre.values()):,} removed contigs searched anyway')
    hits = (run_path(out, 'diamond/hits.tsv')) if label == 'preliminary' else (run_path(out, 'final/diamond/hits.tsv'))
    hits.parent.mkdir(parents=True, exist_ok=True)
    diamond_inputs = [faa] + ([cdir / 'tiara.tsv'] if args.prefilter == 'tiara' and label == 'preliminary' else [])
    imported = getattr(args, 'diamond_hits', None) if label == 'preliminary' else None
    if imported: diamond_inputs.append(Path(imported))
    if not ck.get(f'{label}_diamond', inputs=diamond_inputs, required=[hits],
                  legacy_path=run_path(out, 'logs/previous_run.json')):
        query = cdir / 'diamond_query.faa'
        cap = None if args.max_orfs_per_contig == 'all' else int(args.max_orfs_per_contig)
        total, sent = write_query(faa, query, selected, orfs, cap, args.orf_selection)
        note(f'5    {label}: DIAMOND on {sent:,}/{total:,} proteins ({100 * sent / max(1, total):.1f}%), '
             f'ORF cap {args.max_orfs_per_contig} ({args.orf_selection})')
        if imported:
            allowed = {line[1:].split()[0] for line in query.open() if line.startswith('>')}
            tmp = hits.with_suffix('.partial')
            with open(imported) as src, tmp.open('w') as dst:
                for n, line in enumerate(src, 1):
                    fields = line.rstrip('\r\n').split('\t')
                    if len(fields) != 7 or fields[0] not in allowed:
                        raise ValueError(f'Incompatible imported DIAMOND row {n}: expected seven columns and a current query ID')
                    for value in fields[2:6]: float(value)
                    dst.write(line)
            tmp.replace(hits)
            note(f'     Reused supplied DIAMOND hits: {imported}')
        elif sent: run_diamond(runner, args, config, query, hits, run_path(out, 'work') / f'{label}_diamond_tmp', f'{label}_diamond')
        else: hits.write_text('')
        query.unlink(missing_ok=True)
        ck.done(f'{label}_diamond', [hits], proteins_total=total, proteins_sent=sent)
    if label == 'preliminary':
        faa_ref, metadata_ref, database_ref = nr_subset.reference_paths(out)
        required = [faa_ref, metadata_ref] + ([database_ref] if database_ref.is_file() else [])
        if not ck.get('matched_nr', inputs=[hits, config['diamond_db']], required=required):
            query = cdir / 'diamond_query.faa'
            cap = None if args.max_orfs_per_contig == 'all' else int(args.max_orfs_per_contig)
            write_query(faa, query, selected, orfs, cap, args.orf_selection)
            try:
                reference_outputs = nr_subset.prepare_reference(runner, args, config, out, hits, query,
                                                               config.get('diamond_args', DEFAULT_DIAMOND_ARGS), note)
                ck.done('matched_nr', reference_outputs)
            finally:
                query.unlink(missing_ok=True)
    vote_cache = cdir / 'votes.json.gz'
    if ck.get(f'{label}_votes', inputs=[hits], required=[vote_cache]):
        with gzip.open(vote_cache, 'rt') as handle:
            result = json.load(handle)
        calls, stats = result['calls'], result['stats']
    else:
        note(f'6    {label}: per-rank bitscore vote')
        calls, stats = tb.classify_hits(hits, tax, tb.ORDER, args.bitscore_range, args.max_hits_per_orf,
                                      args.min_support, args.support_denominator)
        if stats.get('hits') and not calls:
            raise RuntimeError('DIAMOND hits carried no usable taxids: the database needs taxonomy (makedb --taxonmap/--taxonnodes).')
        temporary = vote_cache.with_suffix('.tmp.gz')
        with gzip.open(temporary, 'wt') as handle:
            json.dump(dict(calls=calls, stats=stats), handle, separators=(',', ':'))
        temporary.replace(vote_cache)
        ck.done(f'{label}_votes', [vote_cache])
    if stats.get('noncontiguous_orfs'):
        warnings.append(f'{label} DIAMOND output had {stats["noncontiguous_orfs"]} non-contiguous ORF groups.')
    if stats.get('hits') and not calls:
        raise RuntimeError('DIAMOND hits carried no usable taxids: the database needs taxonomy (makedb --taxonmap/--taxonnodes).')
    (cdir / 'vote_stats.json').write_text(json.dumps(stats, indent=2) + '\n')
    return calls, pre, coding, orfs


def main(args):
    if getattr(args,'phyloflash_only',False):
        from bin._internal.metahopper_phyloflash import run
        return run(args)
    if args.assembly and getattr(args, 'megahit_kmers', None):
        note('Supplied assembly: --megahit-kmers is ignored because MEGAHIT is not run.')
    if getattr(args, 'supervised_no_expansion', False):
        args.bounded_kmer_walk = False
    args.requested_binning = getattr(args, 'requested_binning', args.binning)
    args.binning, args.skipped_binning = available_binning(args.requested_binning, bool(args.read1))
    config_path = Path(args.config).resolve(); args.config=str(config_path); config=json.loads(config_path.read_text())
    for key in ('diamond_db', 'taxdump', 'phyloflash_db', 'bakta_db', 'annotation_metadata',
                'pathwaygenie_script', 'pathwaygenie_hmm_dir', 'pathwaygenie_config', 'scg_hmm'):
        if config.get(key):
            p = Path(os.path.expandvars(config[key])).expanduser()
            config[key] = str((config_path.parent / p).resolve())
    scg.configure_tools(config)
    args.scg_hmm = str(Path(args.scg_hmm or config.get('scg_hmm') or scg.DEFAULT_HMM).expanduser().resolve())
    for key in ('read1', 'read2', 'assembly', 'assembly_graph', 'diamond_hits', 'references','host','host_cache_dir','trusted_contigs'):
        if getattr(args, key, None): setattr(args, key, str(Path(getattr(args, key)).resolve()))
    validate(args, config)
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if getattr(args,'curation_workflow',False):
        from bin._internal.metahopper_layout import initialize
        initialize(out)
    with output_lock(out):
        return run_pipeline(args, config, out)


def run_pipeline(args, config, out):
    previous = None
    try:
        previous = json.loads((out / 'run.json').read_text())
        if not isinstance(previous, dict): previous = None
    except (OSError, ValueError):
        pass
    tax_ranks = taxonomic_bin_ranks(args)
    if previous:
        old = previous.get('arguments', {})
        old_ranks = old.get('ranks', list(tb.DEFAULT_BIN_RANKS)) if 'spraynpray' in saved_binning(old) else []
        inactive = []
        if old_ranks != tax_ranks: inactive += [out / 'bins', run_path(out, 'final/bins')]
        if [m for m in saved_binning(old) if m != 'spraynpray'] != external_binning_methods(args):
            inactive.append(out / 'binning')
        for path in inactive:
            if path.exists():
                path.rename(path.with_name(path.name + '.previous-' + str(time.time_ns())))
    previous_contexts = None
    if previous and previous.get('arguments') and previous.get('config'):
        try:
            previous_contexts = checkpoint_context(argparse.Namespace(**previous['arguments']), previous['config'])
        except (AttributeError, TypeError, KeyError):
            previous_contexts = None
    runner = Runner(config, out, args.memory)
    # Preserve the previous manifest's timestamp: old completed runs can supply a
    # success proof for stages that had no individual checkpoint in older releases.
    legacy_run = run_path(out, 'logs/previous_run.json')
    if previous:
        shutil.copy2(out / 'run.json', legacy_run)
    ck = Checkpoints(out, force=getattr(args, 'force_overwrite', False),
                     contexts=checkpoint_context(args, config), previous_contexts=previous_contexts, log=note)
    ck.status['steps'].pop('ai_summary', None)
    if not external_binning_methods(args): ck.status['steps'].pop('binning', None)
    manifest = dict(version=VERSION,workflow='curation' if getattr(args,'curation_workflow',False) else 'legacy', arguments={k: v for k, v in vars(args).items()}, config=config,
                    start=time.strftime('%FT%T%z'), status='running')
    atomic_json(out / 'run.json', manifest)
    warnings = list(dict.fromkeys(row['reason'] for row in getattr(args, 'skipped_binning', [])))
    if not args.read1:
        warning = 'No reads supplied; phyloFlash, read QC, coverage mapping and read-based expansion are skipped.'
        note('WARNING: ' + warning); warnings.append(warning)
    t0 = time.time()
    try:
        if not ck.get('dbinfo'):
            runner.run('diamond', ['dbinfo', '--db', config['diamond_db']], 'database_preflight'); ck.done('dbinfo')
        survey=stage_phyloflash(runner,args,config,out,ck)
        if survey and survey.get('status')=='failed':warnings.append('phyloFlash failed: '+survey['error']+'; log: '+survey['log'])
        reads = stage_retained_reads(runner, args, out, ck)
        assembly = stage_assembly(runner, args, out, reads, ck)
        if getattr(args, 'kraken2_profile_db', None):
            from bin._internal.metahopper_profiles import run_kraken
            profile_outputs = [out / 'kraken2' / name for name in ('kraken2.report.tsv', 'kraken2.krona.html', 'profile.json')]
            if not ck.get('kraken2_profile', inputs=list(reads) or [assembly], required=profile_outputs):
                run_kraken(runner, args.kraken2_profile_db, reads, assembly, out, args.threads, log=note)
                ck.done('kraken2_profile', profile_outputs)
        seqs = load_sequences(assembly)
        ids = list(seqs); lengths = {c: len(s) for c, s in seqs.items()}
        tax = Taxonomy(config['taxdump'])
        calls, pre, coding, orfs = classify_assembly(runner, args, config, out, assembly, seqs, tax, ck, warnings)

        # Exclusions: Tiara-removed eukarya/organelles (unless DIAMOND on the audit sample
        # showed otherwise) and Metazoa/Viridiplantae by kingdom vote (7.4 rule).
        exclude_kingdoms = {k.strip() for k in args.exclude_kingdoms.split(',') if k.strip()}
        excluded_kingdom = {c for c, r in calls.items() if r['calls']['kingdom'][0] in exclude_kingdoms}
        prefilter_excluded = set()
        audit_rows = []
        for c, r in pre.items():
            if r['decision'] in ('skip_eukarya', 'skip_organelle'):
                if r['audited']:
                    dom = calls.get(c, {}).get('calls', tb.empty_calls())['domain'][0]
                    audit_rows.append(dict(r, audit_domain=dom,
                                           audit_genus=calls.get(c, {}).get('calls', tb.empty_calls())['genus'][0]))
                    if dom in ('Bacteria', 'Archaea'): continue   # DIAMOND evidence overrides Tiara
                prefilter_excluded.add(c)
            elif r['decision'] == 'skip_unknown' and r['audited']:
                dom = calls.get(c, {}).get('calls', tb.empty_calls())['domain'][0]
                audit_rows.append(dict(r, audit_domain=dom,
                                       audit_genus=calls.get(c, {}).get('calls', tb.empty_calls())['genus'][0]))
        excluded = excluded_kingdom | prefilter_excluded
        if pre:
            tsv(run_path(out, 'classification/prefilter.tsv'), list(pre.values()),
                ['contig', 'length', 'tiara', 'tiara_stage2', 'orfs', 'coding_density', 'decision', 'audited'])
            if audit_rows:
                tsv(run_path(out, 'classification/prefilter_audit.tsv'), audit_rows,
                    ['contig', 'length', 'tiara', 'coding_density', 'decision', 'audit_domain', 'audit_genus'])
            removed = [r for r in pre.values() if r['decision'] in ('skip_eukarya', 'skip_organelle')]
            aud = [r for r in audit_rows if r['decision'] in ('skip_eukarya', 'skip_organelle')]
            prok = [r for r in aud if r['audit_domain'] in ('Bacteria', 'Archaea')]
            if aud:
                frac = sum(r['length'] for r in prok) / max(1, sum(r['length'] for r in aud))
                est = frac * sum(r['length'] for r in removed)
                msg = (f'Tiara audit: {len(prok)}/{len(aud)} sampled removed contigs were prokaryotic by DIAMOND '
                       f'(~{est / 1e6:.2f} Mbp of removed sequence estimated prokaryotic; top genera: '
                       f'{", ".join(g for g, _ in Counter(r["audit_genus"] for r in prok).most_common(4))}).')
                note('     ' + msg)
                if prok: warnings.append(msg + (' Coding-density rescue is enabled; consider --prefilter none for broader search.' if args.rescue_eukarya else ' Enable --rescue-eukarya or consider --prefilter none.'))
        if excluded:
            write_fasta(run_path(out, 'classification/excluded_animal_plant_contamination.fasta'),
                        ((c, seqs[c]) for c in ids if c in excluded_kingdom))
            write_fasta(run_path(out, 'classification/excluded_tiara_eukarya_organelle.fasta'),
                        ((c, seqs[c]) for c in ids if c in prefilter_excluded))

        binnable = {c: (calls[c]['calls'] if c in calls else tb.empty_calls()) for c in ids if c not in excluded}
        ck.start('preliminary_scg', 'Bacterial single-copy-gene profiles on retained contigs')
        scg.profile(runner, args.scg_hmm, assembly, run_path(out, 'classification/orfs.faa'), run_path(out,'scg'), args.threads,
                    contigs=set(binnable), force=getattr(args, 'force_overwrite', False), log=note)
        ck.done('preliminary_scg', [run_path(out,'scg') / name for name in ('contig_scgs.json', 'contig_scgs.tsv', 'hits.domtblout')])
        partitions = {r: tb.partition(binnable, r, lengths, args.min_bin_length, args.min_bin_contigs) for r in tax_ranks}
        labels = {r: {c: tb.fallback_label(v, r) for c, v in binnable.items()} for r in args.ranks}
        hits_n = {c: calls[c]['orfs_with_hits'] for c in calls}
        R = args.reassemble_rank
        part = partitions.get(R, next(iter(partitions.values()), {}))
        if not part and args.binning and reads and unicycler_requested(args):
            part = tb.partition(binnable, R, lengths, args.min_bin_length, args.min_bin_contigs)

        # Domain-only bins have taxonomy too; exclude only fully unresolved bins.
        groups = defaultdict(list)
        for c, l in part.items(): groups[tb.sanitize(l)].append(c)
        eligible = {}
        if reads and args.binning and unicycler_requested(args):
            cats = {x.strip() for x in args.reassemble_categories.split(',')}
            for name, members in groups.items():
                if name == tb.UNCLASSIFIED: continue
                bp = sum(lengths[c] for c in members); dom = tb.majority_domain(members, binnable, lengths)
                eligible[name] = dict(members=members, bp=bp, domain=dom,
                                      skip=(f'domain {dom} not in --reassemble-categories' if 'all' not in cats and dom not in cats else
                                            f'{bp / 1e6:.1f} Mbp exceeds --max-bin-mbp {args.max_bin_mbp:g}'
                                            if args.max_bin_mbp and bp > args.max_bin_mbp * 1e6 else None))
        seed_bins = {name: e for name, e in eligible.items() if not e['skip']}
        seed_members = [cid for e in seed_bins.values() for cid in e['members']]
        eligible = {POOLED_SEEDS: dict(members=seed_members, bp=sum(lengths[c] for c in seed_members),
                                      seed_bins=list(seed_bins), skip=None)} if seed_members else {}
        # One pool: mates may map to different classified taxa. A sole mapped mate
        # is retained as a single read; its unmapped/unselected mate is never added.
        contig_bins = {cid: POOLED_SEEDS for cid in seed_members}

        # 7: one stringent mapping pass for coverage, breadth and competitive pools.
        covfile = run_path(out, 'work/coverage.tsv'); poolfile = run_path(out, 'work/pool_counts.json')
        pool = Pools(run_path(out, 'work/read_pools')) if contig_bins else None
        mapping_inputs = [assembly, *reads, run_path(out, 'diamond/hits.tsv')]
        if args.prefilter == 'tiara': mapping_inputs.append(run_path(out, 'classification/tiara.tsv'))
        cpt = ck.get('mapping', inputs=mapping_inputs, required=[covfile, poolfile]) if reads else None
        if cpt and pool:
            # Completed candidates have deliberately discarded their read pools.
            # Only regenerate mapping when an unfinished candidate needs a missing pool.
            pc = json.loads(poolfile.read_text())
            missing = [name for name, e in eligible.items() if not e['skip']
                       and not cached_reassembly(ck, out, R, name, e, seqs, assembly)
                       and pc.get('counts', {}).get(name, 0) > 0
                       and any(count and not (pool.directory / f'{name}.{suffix}.fq.gz').is_file()
                               for suffix, count in pc.get('suffix_counts', {}).get(name, dict(R1=1, R2=1) if args.read2 else dict(SE=1)).items())]
            if missing:
                ck.start('mapping', 'Regenerating missing read pools for unfinished bins')
                cpt = None
        if not reads:
            cov, breadth, routing = {}, {}, {}
            covfile.parent.mkdir(parents=True, exist_ok=True)
            write_if_changed(covfile, 'contig\tmean_depth\tcovered_fraction\n')
            write_if_changed(poolfile, json.dumps(dict(counts={}, bases={}, suffix_counts={}, routing={})))
            ck.skip('mapping', 'No reads supplied; coverage is unavailable')
        elif cpt:
            cov, breadth = {}, {}
            with open(covfile) as f:
                next(f)
                for line in f:
                    c, d, b = line.rstrip('\n').split('\t'); cov[c] = float(d); breadth[c] = float(b)
            pc = json.loads(poolfile.read_text()) if poolfile.exists() else {}
            if pool:
                pool.counts.update(pc.get('counts', {})); pool.bases.update(pc.get('bases', {}))
                for name, values in pc.get('suffix_counts', {}).items(): pool.suffix_counts[name].update(values)
            routing = pc.get('routing', {})
        else:
            note('7    Stringent BWA mapping of QC reads: coverage')
            if pool:
                for path in pool.directory.glob('*.fq.gz'):path.unlink()
            cov,routing,breadth=stream_mapping(runner,assembly,reads,args.threads,'mapping',strict=True,breadth=True)
            if pool:
                seed_reads=load_qc(out) if getattr(args,'host',None) else reads
                note(f'     Recruiting one Unicycler pool with standard BWA sensitivity (MAPQ >=10; {len(seed_members):,} seed contigs)')
                _,routing=stream_mapping(runner,assembly,seed_reads,args.threads,'qc_seed_mapping',strict=False,
                                         contig_bins=contig_bins,pools=pool,mapped_orphans=True)
            write_if_changed(covfile, 'contig\tmean_depth\tcovered_fraction\n' + ''.join(
                f'{c}\t{cov.get(c, 0.0)}\t{breadth.get(c, 0.0)}\n' for c in ids))
            write_if_changed(poolfile, json.dumps(dict(counts=dict(pool.counts) if pool else {},
                                                       bases=dict(pool.bases) if pool else {},
                                                       suffix_counts={n:dict(v) for n,v in pool.suffix_counts.items()} if pool else {}, routing=routing), sort_keys=True))
            ck.done('mapping', [covfile, poolfile])
        write_classification(run_path(out, 'classification/contig_classification.tsv'), ids, seqs, calls, cov, breadth,
                             coding, orfs, hits_n, pre, excluded_kingdom, prefilter_excluded)

        bdir = run_path(out, 'binarena'); bdir.mkdir(exist_ok=True)
        pbindir=run_path(out, 'work/preliminary_bins') if getattr(args,'curation_workflow',False) else out/'bins'
        preliminary_outputs=bin_outputs(out,tax_ranks,bins=pbindir) + [bdir / 'binarena_input.tsv']
        plot_stage = 'preliminary_bins' if tax_ranks else 'preliminary_plot'
        if not tax_ranks: ck.skip('preliminary_bins', 'SprayNPray taxonomic binning was not selected')
        if not ck.get(plot_stage, inputs=mapping_inputs + [covfile],
                      required=preliminary_outputs, legacy_path=legacy_run):
            if tax_ranks:
                note('8    SprayNPray taxonomic partitions (fallback names; small bins cascade upward)')
                write_rank_bins(pbindir,tax_ranks,partitions, {c: seqs[c] for c in binnable},
                                run_path(out, 'classification/unclassified_contigs.fasta'))
            orient = {c: seqs[c] for c in ids if (args.binarena_include_excluded or c not in excluded)}
            columns = tb.ordinate(orient, args.binarena_kmers, args.binarena_methods, args.binarena_min_length,
                                  args.binarena_max_contigs, args.binarena_force, args.binarena_seed, outdir=bdir, log=note)
            write_binarena(bdir / 'binarena_input.tsv', ids, seqs, calls, labels, R,
                           part, cov, breadth, coding, orfs, pre, excluded, columns, args.ranks)
            ck.done(plot_stage, preliminary_outputs)

        # 9: one pooled second assembly, followed by new taxonomy and binning.
        accepted = {}
        if reads and args.binning and unicycler_requested(args):
            accepted = stage_reassembly(runner, args, out, R, eligible, groups, seqs, pool, cov, warnings, ck, assembly)
        else:
            reason = ('--add-unicycler was not enabled' if not unicycler_requested(args) else 'No reads or binning methods selected')
            note('9    Additional Unicycler assembly skipped: ' + reason)
            ck.skip('reassembly', reason)

        # 10: consolidated final assembly.
        summaries = stage_final(runner, args, config, out, R, groups, seqs, binnable, calls, accepted, cov, breadth,
                                coding, orfs, pre, excluded, reads, warnings, ck, legacy_run, tax=tax)
        ck.start('final_scg', 'Bacterial single-copy-gene profiles on final contigs')
        scg.profile(runner, args.scg_hmm, run_path(out, 'final/assembly/consolidated_contigs.fasta'),
                    run_path(out, 'final/classification/orfs.faa'), run_path(out, 'final/scg'), args.threads,
                    force=getattr(args, 'force_overwrite', False), log=note)
        ck.done('final_scg', [run_path(out, 'final/scg') / name for name in ('contig_scgs.json', 'contig_scgs.tsv', 'hits.domtblout')])
        if args.checkm and tax_ranks and not getattr(args,'curation_workflow',False):
            run_checkm(runner, args, out, run_path(out, 'final/bins'), tax_ranks, summaries, warnings, ck, legacy_run)
            run_quast(runner, args, out, run_path(out, 'final/bins'), tax_ranks, summaries, warnings, ck)
        else:
            ck.skip('checkm', 'No taxonomic bins selected or --checkm was not requested')
            ck.skip('quast', 'No taxonomic bins selected or quality assessment was not requested')
        if tax_ranks and getattr(args, 'annotate', None) == 'bakta':
            from bin.metahopper_annotate import annotate_run
            ck.start('annotation', 'Per-bin Bakta caches are checked individually')
            note(f'     Bakta annotation at {args.annotation_rank} rank')
            annotation = annotate_run(out, config, args.annotation_rank, 'final', args.threads,
                                      args.annotation_mode, args.annotation_timeout_h,
                                      force=getattr(args, 'force_overwrite', False),
                                      translation_table=args.annotation_translation_table, runner=runner, log=note)
            warnings.extend(annotation['warnings'])
            if any(row['status'] == 'failed' for row in annotation['bins']):
                ck.fail('annotation', 'One or more bins failed; successful bins remain cached')
            else:
                ck.done('annotation', [annotation['summary']])
        else:
            ck.skip('annotation', 'No taxonomic bins selected or --annotate bakta was not requested')
        if tax_ranks and getattr(args, 'pathways', None) == 'pathwaygenie':
            from bin.metahopper_pathways import run_pathways
            ck.start('pathways', 'PathwayGenie validates per-bin Bakta/HMMER caches')
            pathways = run_pathways(out, config, args.pathway_rank, 'final', args.threads,
                                    args.pathway_jobs, force=getattr(args, 'force_overwrite', False), log=note)
            warnings.extend(pathways['warnings'])
            if pathways['status'] == 'partial':
                ck.fail('pathways', 'Some bins failed; available evidence remains reportable')
            else:
                ck.done('pathways', [pathways['manifest']])
        else:
            ck.skip('pathways', 'No taxonomic bins selected or --pathways pathwaygenie was not requested')
        if reads and tax_ranks and args.inspect != 'off': stage_inspect(args, out, R, reads, ck)
        else: ck.skip('inspection', 'No taxonomic bins selected or --inspect off')
        if not args.skip_report:
            ck.start('report')
            if write_report(out, args): ck.done('report', [report_path(out)])
            else: ck.fail('report', 'Report generation failed; see terminal output')
        else: ck.skip('report', 'Disabled by --skip-report')
        manifest.update(status='completed')
    except BaseException as e:
        manifest.update(status='failed', error=str(e) or type(e).__name__)
        ck.fail(error=str(e) or type(e).__name__)
        raise
    finally:
        manifest.update(end=time.strftime('%FT%T%z'), hours=round((time.time() - t0) / 3600, 3), warnings=warnings)
        atomic_json(out / 'run.json', manifest)
        failed = any(step.get('status') == 'failed' for step in ck.status['steps'].values())
        ck.finish('failed' if manifest['status'] == 'failed' else 'completed_with_warnings' if warnings or failed else 'completed')
        if warnings: (run_path(out, 'logs/warnings.txt')).write_text('\n'.join(warnings) + '\n')
    for w in warnings:note('WARNING: '+w)
    if getattr(args,'curation_workflow',False):
        from bin._internal.metahopper_curation import finish
        return finish(out,args,config,manifest,ck)
    if external_binning_methods(args):
        stage_binning(args, config, out, ck, manifest, t0)
        if not args.skip_report:
            ck.start('report')
            if write_report(out, args): ck.done('report', [report_path(out)])
            else: ck.fail('report', 'Report generation failed after candidate binning')
    if not args.skip_report and not getattr(args, 'skip_portable', False) and report_path(out).is_file():
        try:
            from bin.metahopper_package import create_package
            create_package(out, log=note)
        except (OSError, ValueError, TypeError, KeyError) as exc:
            message = 'Portable package not created: ' + str(exc) + '; HTML and scientific outputs retained. See portable_package.json.'
            warnings.append(message); manifest['warnings'] = warnings
            atomic_json(out / 'run.json', manifest); ck.finish('completed_with_warnings')
            note('WARNING: ' + message)
    note(f'Done in {(time.time() - t0) / 3600:.2f} h: {out}')


def read_summaries(base,ranks,bins=None):
    result = {}
    for rank in ranks:
        with open((bins or base/'bins')/rank/'summary.tsv') as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {'bin', 'num_contigs', 'total_length_bp'}.issubset(reader.fieldnames or []):
                raise ValueError('Incomplete bin summary at ' + rank)
            result[rank] = {row['bin']: row for row in reader}
    return result


def bin_outputs(base,ranks,bins=None):
    outputs = []
    for rank in ranks:
        directory=(bins or base/'bins')/rank
        outputs += [directory / 'summary.tsv', directory / 'bin_membership.tsv']
        if (directory / 'summary.tsv').is_file():
            with open(directory / 'summary.tsv') as handle:
                outputs += [directory / (row['bin'] + '.fasta') for row in csv.DictReader(handle, delimiter='\t') if row.get('bin')]
    return outputs


def reassembly_cache_args(out, rank, name, entry, seqs, assembly):
    directory = run_path(out, 'reassembly') / rank / name
    required = [directory / 'result.json']
    legacy = None
    try:
        row = json.loads(required[0].read_text())
        required = reassembly_result_files(directory, row)
        if row.get('strategy') == 'pooled-unicycler-v1': legacy = directory / 'result.json'
    except (OSError, ValueError, TypeError, AttributeError):
        pass
    return dict(inputs=[assembly, run_path(out, 'work/coverage.tsv'), run_path(out, 'work/pool_counts.json')],
                options=dict(strategy='pooled-unicycler-v1', sequence_sha256=sequence_digest((c, seqs[c]) for c in entry['members'])),
                required=required, legacy_path=legacy)


def reassembly_result_files(directory, row):
    files = [directory / 'result.json']
    if row.get('outcome') == 'used_second_assembly':
        files += [directory / 'assembly.fasta', directory / 'seed_contigs.fasta', directory / 'contig_graph_aliases.tsv']
        files += [directory / name for name in ('assembly.gfa','contig_metrics.tsv','unicycler.log','spades.log','warnings.log') if (directory / name).is_file()]
    return files


def cached_reassembly(ck, out, rank, name, entry, seqs, assembly):
    return ck.peek(f'reassembly__{rank}__{name}', **reassembly_cache_args(out, rank, name, entry, seqs, assembly))


def pool_suffix_counts(pool, name, paired):
    if not pool: return {}
    return dict(pool.suffix_counts.get(name) or (dict(R1=pool.counts[name] // 2, R2=pool.counts[name] // 2)
                                                if paired else dict(SE=pool.counts[name])))


def stage_reassembly(runner, args, out, R, eligible, groups, seqs, pool, cov, warnings, ck, assembly):
    """Assemble the recruited pool once. A successful second assembly is used in full."""
    if not eligible:
        note('9    Second assembly skipped: no classified seed contigs')
        ck.skip('reassembly', 'No classified seed contigs'); return {}
    if set(eligible) != {POOLED_SEEDS}:
        raise ValueError('The automatic second assembly requires one pooled set of reads')
    entry = eligible[POOLED_SEEDS]
    root = run_path(out, 'reassembly') / R; root.mkdir(parents=True, exist_ok=True)
    directory = root / POOLED_SEEDS; directory.mkdir(exist_ok=True)
    stage = f'reassembly__{R}__{POOLED_SEEDS}'
    cache = reassembly_cache_args(out, R, POOLED_SEEDS, entry, seqs, assembly)
    if ck.get(stage, **cache):
        row = json.loads((directory / 'result.json').read_text())
        return {POOLED_SEEDS: directory / 'assembly.fasta'} if row['outcome'] == 'used_second_assembly' else {}
    counts = pool_suffix_counts(pool, POOLED_SEEDS, bool(args.read2))
    templates = counts.get('R1', 0) + counts.get('SE', 0)
    if not templates:
        note('9    Second assembly skipped: no QC reads passed seed mapping')
        atomic_json(directory / 'result.json', dict(outcome='skipped', reason='No QC reads passed seed mapping'))
        ck.done(stage, [directory / 'result.json']); return {}
    paired=bool(counts.get('R1'))
    if paired and counts.get('R1')!=counts.get('R2'):raise ValueError('Pooled second-assembly mates are not synchronized')
    inputs=(['-1',pool.directory/f'{POOLED_SEEDS}.R1.fq.gz','-2',pool.directory/f'{POOLED_SEEDS}.R2.fq.gz'] if paired else [])
    if counts.get('SE'):inputs+=['-s',pool.directory/f'{POOLED_SEEDS}.SE.fq.gz']
    note(f'9    One pooled Unicycler second assembly: {templates:,} mapped templates; no iterative recruitment')
    temporary=run_path(out, 'work/unicycler_pooled')
    row=dict(strategy='pooled-unicycler-v1',outcome='running',seed_mapping='BWA-MEM defaults; MAPQ>=10',
             seed_bins=entry.get('seed_bins',[]),seed_contigs=len(entry['members']),seed_templates=templates,
             read_counts=counts,expansion_rounds=0,downsampled=False,assembly_mode='normal')
    atomic_json(directory/'result.json',row);started=time.time()
    try:
        for name in ('assembly.fasta','assembly.gfa','contig_graph_aliases.tsv','contig_metrics.tsv','unicycler.log','spades.log','warnings.log'):
            (directory/name).unlink(missing_ok=True)
        write_fasta(directory/'seed_contigs.fasta',((cid,seqs[cid]) for cid in entry['members']))
        if temporary.exists():shutil.rmtree(temporary)
        runner.run('unicycler',inputs+['-o',temporary,'-t',args.threads,'--mode','normal','--keep','0',
                   '--spades_options',f'-m {args.memory}'],'pooled_unicycler',timeout=args.reassembly_timeout_h*3600 or None)
        original=[(h.split()[0],seq.upper()) for h,seq in fasta(temporary/'assembly.fasta') if len(seq)>=args.min_contig_len]
        if not original:raise ValueError(f'Pooled Unicycler produced no contigs >= {args.min_contig_len} bp')
        records=[(f'pooled_unicycler_{n:07d}',sequence) for n,(_,sequence) in enumerate(original,1)]
        write_fasta(directory/'assembly.fasta',records)
        names=[name for name,_ in original];aliases=dict(zip(names,names))
        if (temporary/'assembly.gfa').is_file():shutil.copyfile(temporary/'assembly.gfa',directory/'assembly.gfa')
        from bin._internal.metahopper_contigs import assembler_metrics,write_metrics
        native_metrics=assembler_metrics(temporary/'assembly.fasta',unicycler=True)
        write_metrics(directory/'contig_metrics.tsv',{r[0]:native_metrics[n] for r,n in zip(records,names)})
        tsv(directory / 'contig_graph_aliases.tsv',
            [dict(contig=record[0], gfa_record=aliases[name]) for record, name in zip(records, names)], ['contig', 'gfa_record'])
        for name in ('unicycler.log','spades.log','warnings.log'):
            if (temporary / name).is_file(): shutil.copy2(temporary / name, directory / name)
        row.update(outcome='used_second_assembly', contigs=len(records), total_length_bp=sum(len(seq) for _, seq in records),
                   elapsed_seconds=round(time.time() - started, 1))
        atomic_json(directory / 'result.json', row)
        ck.done(stage, reassembly_result_files(directory, row))
        note(f'     Second assembly: {len(records):,} contigs, {row["total_length_bp"] / 1e6:.2f} Mbp; all will be classified and binned anew')
        shutil.rmtree(temporary)
        for path in pool.directory.glob(f'{POOLED_SEEDS}.*.fq.gz'): path.unlink()
        return {POOLED_SEEDS: directory / 'assembly.fasta'}
    except BaseException as exc:
        row.update(outcome='failed', reason=str(exc), elapsed_seconds=round(time.time() - started, 1), diagnostics=str(temporary))
        atomic_json(directory / 'result.json', row); ck.fail(stage, str(exc))
        # Preserve the native Unicycler log/configuration and read pool for diagnosis.
        raise


def stage_final(runner, args, config, out, R, groups, seqs, binnable, calls, accepted, cov, breadth,
                coding, orfs, pre, excluded, reads, warnings, ck, legacy_run=None, tax=None):
    fdir=run_path(out, 'final')
    fbindir=out/'bins/spraynpray' if getattr(args,'curation_workflow',False) else fdir/'bins'
    pbindir=run_path(out, 'work/preliminary_bins') if getattr(args,'curation_workflow',False) else out/'bins'
    tax_ranks = taxonomic_bin_ranks(args)
    outputs = [run_path(out,'final/'+name) for name in ('assembly/consolidated_contigs.fasta', 'assembly/contig_provenance.tsv',
                                       'classification/contig_classification.tsv','classification/orfs.faa','binarena/binarena_input.tsv','assembly/contig_metrics.tsv')]
    mutable=[fbindir/rank/'summary.tsv' for rank in tax_ranks]
    inputs = [run_path(out, 'diamond/hits.tsv'), run_path(out, 'work/coverage.tsv'), *reads,
              run_path(out, 'assembly/preliminary_contigs.fasta' if args.assembly else 'megahit/final.contigs.fa')]
    inputs += [accepted[name] for name in sorted(accepted)]
    if accepted: inputs += list(nr_subset.reference_paths(out))
    if ck.get('final', inputs=inputs, options={'accepted': sorted(accepted)},
              required=outputs + bin_outputs(fdir,tax_ranks,bins=fbindir), legacy_path=legacy_run, mutable_files=mutable):
        try:
            return read_summaries(fdir,tax_ranks,bins=fbindir)
        except (OSError, ValueError, KeyError):
            ck.start('final', 'Regenerating incomplete bin summaries')
    note('10   Second Unicycler assembly: fresh classification and final bins' if POOLED_SEEDS in accepted else
         '10   Retained initial assembly and final bins' if tax_ranks else
         '10   Retained contig assembly (no automatic bins)')
    # Assessment of an old final bin set must not be shown for regenerated bins.
    (fdir / 'checkm.tsv').unlink(missing_ok=True)
    (ck.dir / 'checkm.json').unlink(missing_ok=True)
    (fdir / 'quast.tsv').unlink(missing_ok=True)
    (ck.dir / 'quast.json').unlink(missing_ok=True)
    fdir = run_path(out, 'final'); adir = run_path(out,'final/assembly'); adir.mkdir(parents=True, exist_ok=True)
    records, prov, final_calls = [], [], {}
    if not tax_ranks and not accepted:
        # No automatic bins: preserve retained contigs and their original identifiers.
        source = run_path(out, 'assembly/preliminary_contigs.fasta' if args.assembly else 'megahit/final.contigs.fa')
        records = [(cid, seqs[cid]) for cid in binnable]
        prov = [[cid, '', '', 'original', str(source), cid] for cid in binnable]
        final_calls = dict(binnable)
    final_groups = {POOLED_SEEDS: []} if POOLED_SEEDS in accepted else groups if tax_ranks else {}
    for name in sorted(final_groups):
        safe = tb.sanitize(name)
        if name in accepted:
            src = list((n_.split()[0], s.upper()) for n_, s in fasta(accepted[name])); typ = 'reassembled'
            src_path = accepted[name]
        else:
            src = [(c, seqs[c]) for c in final_groups[name]]; typ = 'original'; src_path=pbindir/R/f'{safe}.fasta'
        for k, (sid, s) in enumerate(src, 1):
            fid = f'MH_{typ}_{safe}_{k:07d}'
            records.append((fid, s)); prov.append([fid, R, name, typ, str(src_path), sid])
            if typ == 'original': final_calls[fid] = binnable[sid]
            else: final_calls[fid] = tb.empty_calls()
    write_fasta(run_path(out,'final/assembly/consolidated_contigs.fasta'), records)
    with open(adir / 'contig_provenance.tsv', 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['final_contig', 'source_rank', 'source_bin', 'source_type', 'source_fasta', 'source_record'])
        w.writerows(prov)
    from bin._internal.metahopper_contigs import load_metrics,write_metrics
    original_metrics=load_metrics(run_path(out, 'assembly/source_metrics.tsv'))
    replacement_metrics=load_metrics(run_path(out, 'reassembly')/R/POOLED_SEEDS/'contig_metrics.tsv') if accepted else {}
    write_metrics(adir/'contig_metrics.tsv',{p[0]:(original_metrics if p[3]=='original' else replacement_metrics).get(p[5],dict(circular=None,assembler_depth=None)) for p in prov})
    fseqs = dict(records); fids = list(fseqs); flen = {c: len(s) for c, s in fseqs.items()}
    src_of = {p[0]: p[5] for p in prov if p[3] == 'original'}
    # Coverage: reuse preliminary values unless reassembled sequence exists (then remap).
    if accepted:
        note('     remapping QC reads to the second assembly for fresh coverage estimates')
        fcov, _, fbreadth = stream_mapping(runner, run_path(out,'final/assembly/consolidated_contigs.fasta'), reads, args.threads,
                                           'final_mapping', strict=True, breadth=True)
        reas = [(c, fseqs[c]) for c in fids if c not in src_of]
        rdir = fdir / 'classification'; rdir.mkdir(parents=True, exist_ok=True)
        write_fasta(rdir / 're.fasta', reas)
        runner.run('prodigal', ['-i', rdir / 're.fasta', '-a', rdir / 're.faa', '-o', rdir / 're.gff', '-f', 'gff',
                                '-p', 'meta', '-q'], 'final_prodigal')
        rcod, rorf = orf_table(rdir / 're.faa')
        final_hits = fdir / 'diamond/hits.tsv'; final_hits.parent.mkdir(exist_ok=True)
        _, metadata, database = nr_subset.reference_paths(out)
        if database.is_file() and (rdir / 're.faa').stat().st_size:
            note('     Classifying Unicycler proteins against matched NR only; unmatched proteins cast no taxonomy vote')
            run_diamond(runner, args, config, rdir / 're.faa', final_hits, run_path(out, 'work/final_diamond_tmp'), 'final_diamond', reduced=True)
        else:
            final_hits.write_text('')
        rec_calls, rec_stats = tb.classify_hits(final_hits, tax if tax is not None else Taxonomy(config['taxdump']), tb.ORDER, args.bitscore_range,
                                               args.max_hits_per_orf, args.min_support, args.support_denominator)
        for cid, _ in reas: final_calls[cid] = rec_calls.get(cid, {}).get('calls', tb.empty_calls())
        atomic_json(fdir / 'classification/vote_stats.json', rec_stats)
    else:
        fcov = {c: cov.get(src_of[c]) for c in fids}; fbreadth = {c: breadth.get(src_of[c]) for c in fids}
        rcod, rorf = Counter(), Counter()
        rec_calls = {}
    # Keep one protein catalogue with the final contig names for SCG profiling.
    cdir = fdir / 'classification'; cdir.mkdir(exist_ok=True)
    renamed = {source: final for final, source in src_of.items()}
    with (cdir / 'orfs.faa').open('w') as handle:
        for header, protein in fasta(run_path(out, 'classification/orfs.faa')):
            oid = header.split()[0]; source = tb.contig_of(oid)
            if source not in renamed: continue
            header = renamed[source] + oid[len(source):] + header[len(oid):]
            handle.write('>' + header + '\n' + protein + '\n')
        if accepted:
            for header, protein in fasta(cdir / 're.faa'): handle.write('>' + header + '\n' + protein + '\n')
    fcoding = Counter({c: (coding[src_of[c]] if c in src_of else rcod[c]) for c in fids})
    forfs = {c: (orfs.get(src_of[c], 0) if c in src_of else rorf.get(c, 0)) for c in fids}
    fpre = {c: pre[src_of[c]] for c in fids if c in src_of and src_of[c] in pre}
    fcalls = {c: dict(calls=v, orfs_with_hits=(calls.get(src_of[c], {}).get('orfs_with_hits', 0) if c in src_of else rec_calls.get(c, {}).get('orfs_with_hits', 0)))
              for c, v in final_calls.items()}
    write_classification(fdir / 'classification' / 'contig_classification.tsv', fids, fseqs, fcalls, fcov, fbreadth,
                         fcoding, forfs, {c: v['orfs_with_hits'] for c, v in fcalls.items()}, fpre, set(), set())
    fparts = {r: tb.partition(final_calls, r, flen, args.min_bin_length, args.min_bin_contigs) for r in tax_ranks}
    flabels = {r: {c: tb.fallback_label(v, r) for c, v in final_calls.items()} for r in args.ranks}
    summaries = (write_rank_bins(fbindir,tax_ranks, fparts, fseqs, fdir / 'classification' / 'unclassified_contigs.fasta')
                 if tax_ranks else {})
    fb = fdir / 'binarena'; fb.mkdir(exist_ok=True)
    columns = tb.ordinate(fseqs, args.binarena_kmers, args.binarena_methods, args.binarena_min_length,
                          args.binarena_max_contigs, args.binarena_force, args.binarena_seed, outdir=fb, log=note)
    write_binarena(fb / 'binarena_input.tsv', fids, fseqs, fcalls, flabels, R,
                   fparts.get(R, next(iter(fparts.values()), {})), fcov, fbreadth, fcoding, forfs, fpre, set(), columns, args.ranks)
    produced = outputs + bin_outputs(fdir,tax_ranks,bins=fbindir)
    ck.done('final', [path for path in produced if path not in mutable], mutable_files=mutable)
    return summaries


def checkm_has_bins(table, ranks, summaries):
    """An old success marker must still cover the bins currently requested."""
    expected = {f'{rank}__{name}' for rank in ranks for name in summaries[rank] if name != tb.UNCLASSIFIED}
    try:
        with table.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {'Bin Id', 'Completeness', 'Contamination'}.issubset(reader.fieldnames or []): return False
            return expected <= {row['Bin Id'] for row in reader}
    except (OSError, ValueError, KeyError): return False


def run_checkm(runner, args, out, bins_dir, ranks, summaries, warnings, ck, legacy_run=None,
               preserve_other_ranks=False):
    """One CheckM run over every distinct named final bin (Unclassified excluded)."""
    table = run_path(out, 'final/checkm.tsv')
    scored = [bins_dir / rank / 'summary.tsv' for rank in ranks]
    inputs = [run_path(out, 'final/assembly/consolidated_contigs.fasta')] + [
        path for path in bin_outputs(run_path(out, 'final'), ranks) if path.suffix == '.fasta']
    cached = ck.get('checkm', inputs=inputs, required=[table] + scored, legacy_path=legacy_run, mutable_files=scored)
    if cached and not checkm_has_bins(table, ranks, summaries):
        ck.start('checkm', 'Cached results do not cover the requested bins'); cached = None
    if cached:
        if any(item['path'] in set(map(str, scored)) for item in cached.get('output_stats', [])):
            ck.done('checkm', [table], mutable_files=scored)
        return
    note('     CheckM (lineage_wf, reduced tree) on named final bins')
    inp = run_path(out, 'work/checkm_input'); dest = run_path(out, 'work/checkm_work')
    for d in (inp, dest):
        if d.exists(): shutil.rmtree(d)
    inp.mkdir(parents=True)
    keymap = {}
    for r in ranks:
        for name in summaries[r]:
            if name == tb.UNCLASSIFIED: continue
            key = f'{r}__{name}'; keymap[key] = (r, name)
            (inp / f'{key}.fasta').symlink_to(bins_dir / r / f'{name}.fasta')
    if not keymap:
        ck.skip('checkm', 'No named final bins to assess'); shutil.rmtree(inp); return
    partial = table.with_suffix('.partial.tsv'); partial.unlink(missing_ok=True)
    try:
        runner.run('checkm', ['lineage_wf', '-x', 'fasta', '-t', args.threads, '--pplacer_threads', min(args.threads, 4),
                              '--reduced_tree', '--tab_table', '-f', partial, inp, dest], 'checkm')
        if not partial.is_file(): raise RuntimeError('CheckM exited without a results table')
        with partial.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {'Bin Id', 'Completeness', 'Contamination'}.issubset(reader.fieldnames or []):
                raise RuntimeError('CheckM results lack the required quality columns')
            results = list(reader)
        if {row.get('Bin Id') for row in results} != set(keymap):
            raise RuntimeError('CheckM did not report every submitted bin')
        if preserve_other_ranks and table.is_file():
            with table.open() as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                fields = reader.fieldnames
                selected_names = {name for rank, name in keymap.values()}
                retained = [row for row in reader if row.get('Bin Id') and (
                    row['Bin Id'].split('__', 1)[0] not in ranks if '__' in row['Bin Id']
                    else row['Bin Id'] not in selected_names)]
            if retained:
                # A genus-only update must not discard saved results for other ranks.
                fields = list(dict.fromkeys((fields or []) + list(results[0])))
                with partial.open('w', newline='') as handle:
                    writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
                    writer.writeheader()
                    writer.writerows(retained + results)
        partial.replace(table)
    except RuntimeError as e:
        warnings.append(f'CheckM failed: {e}'); ck.fail('checkm', str(e)); return
    finally:
        shutil.rmtree(inp, ignore_errors=True)
    with open(table) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            r, name = keymap.get(row.get('Bin Id'), (None, None))
            if not r: continue
            summaries[r][name].update(completeness_percent=row.get('Completeness', 'NA'),
                                      contamination_percent=row.get('Contamination', 'NA'),
                                      strain_heterogeneity_percent=row.get('Strain heterogeneity', 'NA'),
                                      marker_lineage=row.get('Marker lineage', 'NA'))
    for r in ranks:
        summary = bins_dir / r / 'summary.tsv'
        temporary = summary.with_suffix('.tmp.tsv')
        tsv(temporary, list(summaries[r].values()), tb.SUMMARY_FIELDS)
        temporary.replace(summary)
    shutil.rmtree(dest, ignore_errors=True)
    ck.done('checkm', [table], mutable_files=scored)


def run_quast(runner, args, out, bins_dir, ranks, summaries, warnings, ck):
    """QUAST on every named final bin; shared summary files remain mutable."""
    from bin._internal.metahopper_v2_quality import quast_metrics
    table = run_path(out, 'final/quast.tsv')
    scored = [bins_dir / rank / 'summary.tsv' for rank in ranks]
    bins = [(rank, name, bins_dir / rank / f'{name}.fasta')
            for rank in ranks for name in summaries[rank] if name != tb.UNCLASSIFIED]
    inputs = [path for rank, name, path in bins]
    reports = [run_path(out, 'final/quast') / f'{rank}__{name}' / 'report.tsv' for rank, name, path in bins]
    if not bins:
        ck.skip('quast', 'No named final bins to assess'); return
    if ck.get('quast', inputs=inputs, required=[table, *reports, *scored], mutable_files=scored): return
    table.unlink(missing_ok=True)
    shutil.rmtree(run_path(out, 'final/quast'), ignore_errors=True)
    rows = []
    try:
        for rank, name, path in bins:
            values = quast_metrics(runner, path, run_path(out, 'final/quast') / f'{rank}__{name}',
                                   args.threads, f'quast_final_{rank}__{name}')
            rows.append(dict(rank=rank, bin=name, **values))
            summaries[rank][name].update({key: value for key, value in values.items() if key in tb.SUMMARY_FIELDS})
        tsv(table, rows, ['rank', 'bin', 'input_sha256', 'num_contigs', 'total_length_bp', 'N50', 'L50',
                          'largest_contig_bp', 'GC_percent', 'quast_report'])
        for rank in ranks:
            tsv(bins_dir / rank / 'summary.tsv', list(summaries[rank].values()), tb.SUMMARY_FIELDS)
        ck.done('quast', [table, *reports], mutable_files=scored)
    except (RuntimeError, ValueError, OSError) as exc:
        warnings.append(f'QUAST failed: {exc}'); ck.fail('quast', str(exc))


def stage_inspect(args, out, R, reads, ck):
    """7.4 inspection (metahopper_inspect.py, unchanged): coverage profiles, terminal-junction
    support and optional reference trees for the endosymbiont panel + bins >=10% complete."""
    import importlib.util
    fasm = run_path(out, 'final/assembly/consolidated_contigs.fasta')
    required = [out / 'inspection/inspection.json']
    if ck.get('inspection', inputs=[fasm, run_path(out, 'final/classification/contig_classification.tsv'),
                                     run_path(out, 'final/checkm.tsv'), *reads], required=required,
              legacy_path=out / 'inspection/inspection.json'): return
    note(f'11   Inspection ({args.inspect}) with metahopper_inspect.py')
    try:
        spec = importlib.util.spec_from_file_location('metahopper_inspect', HERE / 'bin/metahopper_inspect.py')
        module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
        dataset = read_set(reads)
        result = module.inspect_run(out, mode=args.inspect, references=args.references, threads=args.threads,
                                    rank=R, assembly=fasm, r1=dataset.paired[0] if dataset.paired else None,
                                    r2=dataset.paired[1] if dataset.paired else None, single_reads=dataset.singles,
                                    assembly_sequences={n: s for n, s in fasta(fasm)},
                                    force=getattr(args, 'force_overwrite', False))
        for issue in result.get('errors', []): note(f'WARNING: inspection: {issue}')
        if result.get('errors') or any(row.get('status') == 'failed' for row in result.get('trees', [])):
            ck.fail('inspection', 'Inspection has incomplete analyses; see inspection/inspection.json')
        else:
            ck.done('inspection', [path for path in (out / 'inspection').rglob('*') if path.is_file()])
    except (RuntimeError, ValueError, OSError) as e:
        note(f'WARNING: inspection could not complete: {e}')
        (out / 'inspection').mkdir(exist_ok=True)
        (out / 'inspection' / 'inspection.json').write_text(json.dumps({'errors': [str(e)]}))
        ck.fail('inspection', str(e))


def write_report(out, args):
    """Always refresh report presentation, including on a fully cached run."""
    import importlib.util
    script = HERE / 'bin/metahopper_report.py'
    try:
        spec = importlib.util.spec_from_file_location('metahopper_report', script)
        module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
        layout = module.RunLayout(out, 'auto')
        opts = argparse.Namespace(input=out, output=report_path(out), bin_set='auto', title=None,
                                  min_length=args.binarena_min_length, max_points=args.report_max_points,
                                  include_uncoordinated=False, no_fasta_stats=False, apply_split=None,
                                  split_outdir=None, contigs=None, pathways_rank=getattr(args, 'pathway_rank', 'genus'))
        from bin._internal.metahopper_v2_report import save_html
        save_html(report_path(out), module.build_report(layout, opts))
        note(f'12   HTML report: {report_path(out)}')
        return True
    except Exception as e:  # a report failure must not fail a finished run
        note(f'WARNING: report not written ({type(e).__name__}: {e}); run metahopper_report.py -i {out}')
        return False


def stage_binning(args, config, out, ck, manifest, started):
    """Alternative candidate bins are an explicit stage of the normal run command."""
    from bin.metahopper_binning import run_pipeline_methods
    ck.status['status'] = 'running'
    ck.status.pop('finished_at', None)
    manifest['binning'] = dict(status='running', methods=args.binning)
    atomic_json(out / 'run.json', manifest)
    ck.start('binning', 'Candidate bin versions: ' + ', '.join(args.binning))
    try:
        record = run_pipeline_methods(out, config, external_binning_methods(args), args.threads, args.binning_device,
                                      force=getattr(args, 'force_overwrite', False))
        if getattr(args, 'checkm', False):
            from bin._internal.metahopper_v2_quality import assess_external_candidates
            note('Assessing candidate bins with CheckM and QUAST')
            assess_external_candidates(out, external_binning_methods(args), config, args.threads, args.memory,
                                       getattr(args, '_candidate_quality_identity', None))
        ck.done('binning', [record])
        manifest['binning']['status'] = 'completed'
    except BaseException as exc:
        manifest['binning']['status'] = 'failed'
        manifest.update(status='failed', error='Binning: ' + str(exc))
        ck.fail('binning', str(exc)); ck.finish('failed')
        raise
    finally:
        manifest.update(end=time.strftime('%FT%T%z'), hours=round((time.time() - started) / 3600, 3))
        atomic_json(out / 'run.json', manifest)
    failed = any(step.get('status') == 'failed' for step in ck.status['steps'].values())
    ck.finish('completed_with_warnings' if manifest.get('warnings') or failed else 'completed')


def argument_parser(*, supervised=False, version=VERSION):
    """One public option definition for both workflows; no hidden pass-through flags."""
    mode = 'supervised' if supervised else 'unsupervised'
    purpose = ('Generate candidate bins and stop for manual review.' if supervised else
               'Run binning and downstream analysis; optionally add a pooled Unicycler second assembly with --add-unicycler.')
    p = argparse.ArgumentParser(
        description=f'MetaHopper {mode}: {purpose}', add_help=False, allow_abbrev=False,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('-h', '--help', '--help_all', '--help-all', action='help',
                   help='Show all supported options and exit')
    p.add_argument('--version', action='version', version=f'MetaHopper {mode} {version}')
    p.add_argument('-1', '--read1', help='Forward reads; saved inputs are reused when continuing an existing output folder')
    p.add_argument('-2', '--read2', help='Reverse reads; saved inputs are reused when continuing an existing output folder')
    p.add_argument('-o', '--out'); p.add_argument('-c', '--config')
    p.set_defaults(resume=None)  # Internal state inferred from -o, not a public flag.
    p.add_argument('-t', '--threads', type=int, default=16, help='Worker threads; resume keeps the saved value unless supplied')
    p.add_argument('--memory', type=int, default=64, help='Memory in GB; resume keeps the saved value unless supplied')
    p.add_argument('--diamond-hits', help='Reuse seven-column MetaHopper DIAMOND hits for the exact supplied assembly and matching Prodigal settings')
    p.add_argument('--assembly', help='Use this FASTA instead of MEGAHIT; reads are optional. Without reads, skip coverage, expansion, metabat2, comebin and taxvamb')
    p.add_argument('--trusted-contigs',metavar='FASTA',help='Recruit raw reads against these trusted contigs before fastp and assembly; keep both mates when either maps; phyloFlash uses the full library')
    p.add_argument('--megahit-kmers', type=megahit_kmers, metavar='K,K,...',
                   help='Initial MEGAHIT k-mer sizes: odd integers 15..255, increasing with steps <=28; omitted uses MEGAHIT defaults')
    p.add_argument('--kraken2-db', dest='kraken2_profile_db', metavar='ABSOLUTE_DB_PATH',
                   help='Enable Kraken2 profiling with an existing preformatted database at this full path; also write an interactive taxonomic HTML report')
    p.add_argument('--scg-hmm', metavar='FILE', help='Single-copy-gene HMM file; defaults to config scg_hmm or the bundled 104 bacterial marker HMMs')
    p.add_argument('--host', metavar='FASTA', help='Subtract reads aligned to this host reference after QC and before MEGAHIT (.gz supported)')
    p.set_defaults(host_cache_dir=None, host_keep_orphans=False, binning_schema=2,
                   rescue_coding_density=.40, prefilter_audit=.02, binning_device='cpu')
    g = p.add_argument_group('read QC and retention (shared)')
    g.add_argument('--qc-min-length', type=int, default=50, help='Minimum passing read/merged-fragment length; quality thresholds are unchanged')
    g.add_argument('--no-merge-reads', action='store_true', help='Keep all passing pairs unmerged; passing orphans are still retained')
    g = p.add_argument_group('contigs and prefilter (shared)')
    g.add_argument('--min-contig-len', type=int, default=1000, help='Minimum contig length in bp')
    g.add_argument('--prefilter', choices=['tiara', 'none'], default='tiara', help='Contig domain prefilter')
    g.add_argument('--rescue-eukarya', action='store_true', default=True,
                   help='Rescue sampled contigs removed by Tiara/coding-density filtering when taxonomy supports Bacteria or Archaea')
    g = p.add_argument_group('DIAMOND and taxonomy vote (shared)')
    g.add_argument('--max-orfs-per-contig', type=orf_limit, default=10, help="Initial NR-search ORFs per contig, or 'all'; controls the matched-NR reference breadth")
    g.add_argument('--orf-selection', choices=['spaced', 'first'], default='spaced', help='Select spaced ORFs or the first N when applying the ORF cap')
    g.add_argument('--bitscore-range', type=float, default=.9, help='Retained hit bitscore fraction')
    g.add_argument('--max-hits-per-orf', type=int, default=5, help='Maximum hits per ORF used in voting')
    g.add_argument('--min-support', type=float, default=.5, help='Minimum taxonomic vote support')
    g.add_argument('--support-denominator', choices=['all', 'named'], default='all', help='Taxonomic vote denominator')
    g.add_argument('--exclude-kingdoms', default='Metazoa,Viridiplantae', help='Comma-separated kingdoms to exclude')
    g = p.add_argument_group('binning (shared)')
    g.add_argument('--min-bin-length', type=int, default=50000, help='Small taxonomic bins cascade to the next called higher rank')
    g.add_argument('--min-bin-contigs', type=int, default=1, help='Minimum taxonomic bin contig count')
    g.add_argument('--binning', nargs='+', action=BinningAction, metavar='METHOD[,METHOD...]',
                   default=list(DEFAULT_BINNING),
                   help='none skips all binning; all runs spraynpray, metabat2, comebin and taxvamb. '
                        'spraynpray makes genus-level taxonomic partitions; metabat is an alias for metabat2. '
                        'Accepts comma-separated or space-separated methods. Without reads, metabat2/comebin/taxvamb are skipped with a warning. '
                        'Both workflows default to metabat2 and spraynpray; comebin and taxvamb are opt-in. '
                        'The initial SprayNPray seed pass is internal; this list selects the final bin sets')
    g.add_argument('--checkm', action='store_true', default=True,
                   help='CheckM and QUAST quality assessment; enabled by default for final bins in both workflows')
    g = p.add_argument_group('BinaRena and SSU profiling (shared)')
    g.add_argument('--binarena-kmers', type=lambda s: [int(x) for x in s.split(',')], default=[4, 5, 6], help='Composition k-mer sizes')
    g.add_argument('--binarena-methods', type=lambda s: [x.strip() for x in s.split(',')], default=['pca'], help='Ordination methods')
    g.add_argument('--binarena-min-length', type=int, default=1000, help='Minimum contig length for ordination')
    g.add_argument('--binarena-max-contigs', type=int, default=20000, help='Ordination contig limit')
    g.add_argument('--binarena-force', action='store_true', help='Allow ordination above the contig limit')
    g.add_argument('--binarena-seed', type=int, default=42, help='Ordination random seed')
    g.add_argument('--binarena-include-excluded', action='store_true', help='Also ordinate excluded contigs; all remain listed in the feature table')
    survey=g.add_mutually_exclusive_group()
    survey.add_argument('--skip-phyloflash', action='store_true', help='Skip the phyloFlash SSU survey (SPAdes, EMIRGE, positional coverage and interactive HTML)')
    survey.add_argument('--phyloflash-only', action='store_true', help='Run only the phyloFlash SSU survey on raw reads, then stop; requires -1, -o and -c, with optional -2, -t and --memory')
    g = p.add_argument_group('pooled Unicycler second assembly (shared)')
    spades = g.add_mutually_exclusive_group()
    spades.add_argument('--add-unicycler', action='store_true',
                        help='Add one pooled Unicycler assembly of QC reads mapped to classified SprayNPray contigs, then bin that assembly; off by default')
    spades.add_argument('--skip-reassembly', dest='add_unicycler', action='store_false', default=False,
                        help='Bin the initial assembly; the default when --add-unicycler is omitted')
    g.add_argument('--reassemble-rank', default='genus', help='SprayNPray rank used to collect classified seed contigs into one read pool')
    g.add_argument('--reassemble-categories', default='all', help='Comma-separated seed domains, or all classified bins; fully Unclassified bins are excluded')
    g.add_argument('--max-bin-mbp', type=float, default=0, help='Exclude individual seed bins above this size in Mbp; 0 means no size limit')
    g.add_argument('--reassembly-timeout-h', type=float, default=0, help='Timeout for the pooled Unicycler assembly in hours; 0 disables it')
    if supervised:
        g = p.add_argument_group('supervised workflow only')
        g.add_argument('--refresh-report', metavar='RUN_DIR', help='Refresh a completed supervised report without running analyses')
        g.add_argument('--seed', type=int, default=42, help='Candidate binner random seed')
        p.epilog = ('Supervised mode bins the initial assembly for manual review. With --add-unicycler, pool QC reads mapped to classified SprayNPray contigs, run Unicycler once, then bin the second assembly. '
                    'Repeat the command with the same -o directory to continue automatically. '
                    'Use helper_scripts/metahopper_expand.py after exporting curated bins.')
    else:
        g = p.add_argument_group('unsupervised workflow only: reassembly')
        g.add_argument('--ranks', type=lambda s: [x.strip() for x in s.split(',') if x.strip()], default=['genus'], help='Override the SprayNPray taxonomic bin ranks (comma-separated; default genus)')
        g.add_argument('--force-overwrite', action='store_true', help='Rerun enabled stages, ignoring successful checkpoints and per-bin caches')
        g = p.add_argument_group('unsupervised workflow only: inspection and report')
        g.add_argument('--inspect', choices=['endosymbionts', 'all', 'off'], default='endosymbionts', help='Coverage/junction inspection; trees require references')
        g.add_argument('--references', type=Path, help='Reference-genome folder for inspection trees')
        g.add_argument('--report-max-points', type=int, default=25000, help='Legacy analysis-report point limit')
        g.add_argument('--skip-report', action='store_true', help='Skip the analysis report')
        g.add_argument('--skip-portable', action='store_true', help='Skip the automatic portable ZIP')
        g = p.add_argument_group('unsupervised workflow only: annotation and pathways')
        g.add_argument('--annotate', choices=['bakta'], help='Annotate final bacterial bins with Bakta')
        g.add_argument('--annotation-rank', default='genus', help='Annotate one taxonomic rank')
        g.add_argument('--annotation-mode', choices=['meta', 'single'], default='meta', help='Bakta CDS prediction mode')
        g.add_argument('--annotation-translation-table', choices=[4, 11, 25], type=int, default=11, help='Default translation table')
        g.add_argument('--annotation-timeout-h', type=float, default=6, help='Per-bin annotation timeout in hours; 0 disables it')
        g.add_argument('--pathways', choices=['pathwaygenie'], help='Run HMM pathway annotation')
        g.add_argument('--pathway-rank', default='genus', help='Taxonomic rank for pathway analysis')
        g.add_argument('--pathway-jobs', type=int, default=3, help='Concurrent pathway jobs sharing the thread budget')
    return p


def supplied_options(parser, tokens):
    """Track explicit overrides so resume preserves settings that were not supplied."""
    result = set()
    for token in tokens:
        action = parser._option_string_actions.get(token.split('=', 1)[0])
        if action is None and token.startswith('-') and not token.startswith('--') and len(token) > 2:
            action = parser._option_string_actions.get(token[:2])
        if action:
            result.add(action.dest)
    return result


def ignore_resume_reads(args, supplied):
    """Accept redundant read flags on resume without changing saved inputs."""
    if args.resume and supplied & {'read1', 'read2'}:
        note('Resume: ignoring supplied read flags; reusing saved reads.')
        args.read1 = args.read2 = None
        return supplied - {'read1', 'read2'}
    return supplied


def validate_options(args):
    if getattr(args,'trusted_contigs',None) and not args.read1:raise ValueError('--trusted-contigs requires reads')
    if args.read2 and not args.read1:
        raise ValueError('-2 requires -1; supply --assembly alone for an assembly-only run')
    args.binning = binning_methods(args.binning)
    if getattr(args, 'bounded_kmer_walk', None):
        raise ValueError('Automatic second assembly does not perform iterative recruitment; use the manual expansion helper')


def parse_args(argv=None):
    p = argument_parser()
    tokens = list(sys.argv[1:] if argv is None else argv)
    args = p.parse_args(tokens)
    try:
        from bin._internal.metahopper_phyloflash import prepare
        survey=prepare(args,supplied_options(p,tokens),p)
        if survey is not None:return survey
        if args.out and (Path(args.out).expanduser()/'run.json').is_file():
            args.resume=str(Path(args.out).expanduser().resolve())
        if args.resume:
            if args.out and Path(args.out).expanduser().resolve() != Path(args.resume).expanduser().resolve():
                raise ValueError('Unsupervised --resume continues the same directory; use the supervised command with -o NEW_DIR to reuse an analysis')
            saved = json.loads((Path(args.resume) / 'run.json').read_text())['arguments']
            saved['add_unicycler'] = unicycler_requested(argparse.Namespace(**saved))
            saved.pop('skip_reassembly', None)
            saved['binning'] = saved_binning(saved)
            saved['binning_schema'] = 2
            prev = dict(vars(p.parse_args([])), **saved)
            for retired in ('ai_summary', 'ai_summary_config', 'ai_summary_rank'):
                prev.pop(retired, None)
            prev.pop('portable_max_mb', None)  # Discard the retired archive limit from older runs.
            # Force applies only to this invocation, and explicit CLI choices can
            # add optional stages or adjust resources on a resumed run.
            prev['force_overwrite'] = False
            # Keep the shared rescue default enabled on continuation.
            prev['rescue_eukarya'] = True
            prev['checkm'] = True
            explicit = ignore_resume_reads(args, supplied_options(p, tokens))
            prev.update({key: getattr(args, key) for key in explicit})
            if 'binning' in explicit: prev['requested_binning'] = args.binning
            prev.update(resume=str(Path(args.resume).resolve()), out=str(Path(args.resume).resolve()))
            args = argparse.Namespace(**prev)
        elif not ((args.read1 or args.assembly) and args.out and args.config):
            p.error('-o and -c plus either -1 or --assembly are required for a new run; existing output folders continue automatically')
        try:
            validate_options(args)
        except ValueError as error:
            p.error(str(error))
        return args
    except (ValueError, RuntimeError, OSError, ImportError) as e:
        p.exit(1, 'ERROR: ' + str(e) + '\n')


def cli(argv=None):
    try:
        return main(parse_args(argv))
    except (ValueError, RuntimeError, OSError, ImportError) as e:
        raise SystemExit('ERROR: ' + str(e)) from None


if __name__ == '__main__':
    cli()


