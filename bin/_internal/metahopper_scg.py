"""Reference-marker copies per contig and portable, selection-level SCG estimates."""
from __future__ import annotations

from collections import Counter
import hashlib
import gzip
import json
from pathlib import Path

from bin._internal.metahopper_layout import run_path
from bin._internal.core import fasta, opn
from bin._internal.metahopper_run_info import file_sha256
from bin._internal.metahopper_state import atomic_json, digest, fingerprint, write_if_changed
from bin._internal.taxbin import contig_of

DEFAULT_HMM = Path(__file__).resolve().parents[2] / 'SCG.hmm.gz'


def configure_tools(config):
    """Reuse already-configured tool environments; explicit tool entries win."""
    tools = config.setdefault('tools', {})
    for tool, parent, executable in [('spades.py', 'unicycler', 'spades.py'), ('hmmsearch', 'checkm', 'hmmsearch')]:
        if tool not in tools and parent in tools:
            program = Path(tools[parent][-1])
            sibling = str(program.with_name(executable)) if program.is_absolute() else executable
            tools[tool] = tools[parent][:-1] + [sibling]


def marker_catalogue(path):
    markers, model = {}, {}
    with opn(path) as handle:
        for line in handle:
            fields = line.split()
            if not fields: continue
            if fields[0] in ('NAME', 'ACC', 'GA'):
                model[fields[0]] = fields[1:]
            elif fields[0] == '//':
                name = model.get('NAME', [''])[0]
                if not name or name in markers:
                    raise ValueError('Missing or duplicate SCG HMM name: ' + name)
                markers[name] = dict(accession=model.get('ACC', [name])[0], gathering_cutoff='GA' in model)
                model = {}
    if model or not markers:
        raise ValueError('Incomplete or empty SCG HMM file: ' + str(path))
    return markers


def parse_hits(path, markers, proteins):
    # One protein matching several domains of the same marker is one copy.
    copies, seen = {}, set()
    with Path(path).open() as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith('#') or not line.strip(): continue
            fields = line.split()
            if len(fields) < 22:
                raise ValueError(f'Malformed SCG HMMER row {number}')
            protein, marker = fields[0], fields[3]
            if protein not in proteins or marker not in markers:
                raise ValueError('SCG hits do not match the current proteins/HMMs')
            key = protein, marker
            if key in seen: continue
            seen.add(key)
            copies.setdefault(contig_of(protein), Counter())[marker] += 1
    return {cid: dict(counts) for cid, counts in copies.items()}


def copy_table(folder, copies):
    text = 'contig\tunique_scgs\tscg_copies\tmarker_copies_json\n'
    text += ''.join(f'{cid}\t{len(values)}\t{sum(values.values())}\t' + json.dumps(values, separators=(',', ':')) + '\n'
                    for cid, values in copies.items())
    write_if_changed(Path(folder) / 'contig_scgs.tsv', text)


def profile(runner, hmm, assembly, proteins, folder, threads, *, contigs=None, force=False, log=print):
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    hmm = Path(hmm)
    if str(hmm).endswith('.gz'):
        # Ship the reference compressed; each run gets a normal SCG.hmm for HMMER.
        with gzip.open(hmm, 'rb') as handle: data = handle.read()
        unpacked = folder / 'SCG.hmm'
        if not unpacked.is_file() or file_sha256(unpacked) != hashlib.sha256(data).hexdigest():
            temporary_hmm = folder / 'SCG.hmm.partial'
            temporary_hmm.write_bytes(data); temporary_hmm.replace(unpacked)
        hmm = unpacked
    markers = marker_catalogue(hmm)
    sequences = {name.split()[0]: hashlib.sha256(sequence.upper().encode('ascii')).hexdigest() for name, sequence in fasta(assembly)
                 if contigs is None or name.split()[0] in contigs}
    context = dict(schema=1, hmm_sha256=file_sha256(hmm), proteins=fingerprint(proteins),
                   sequences=sequences, tool=runner.command('hmmsearch', []))
    signature = digest(context); result = folder / 'contig_scgs.json'; hits = folder / 'hits.domtblout'
    if not force:
        try:
            previous = json.loads(result.read_text())
            if previous.get('signature') == signature and previous.get('hits_sha256') == file_sha256(hits):
                copy_table(folder, previous['contigs'])
                log('Reuse SCG profile: ' + str(folder)); return previous
        except (OSError, ValueError, KeyError, TypeError):
            pass
    query = folder / 'proteins.faa'; protein_ids = set()
    with query.open('w') as handle:
        for header, sequence in fasta(proteins):
            name = header.split()[0]
            if contig_of(name) not in sequences: continue
            if name in protein_ids: raise ValueError('Duplicate protein ID in SCG query: ' + name)
            protein_ids.add(name); handle.write('>' + name + '\n' + sequence + '\n')
    temporary = hits.with_suffix('.partial')
    try:
        if protein_ids:
            log(f'SCG profile: {len(markers)} reference markers, {len(protein_ids):,} proteins')
            thresholds = ['--cut_ga'] if all(v['gathering_cutoff'] for v in markers.values()) else ['-E', '1e-10', '--domE', '1e-10']
            runner.run('hmmsearch', ['--cpu', threads, '--noali', *thresholds, '--domtblout', temporary, hmm, query], 'scg_' + folder.parent.name)
        else:
            temporary.write_text('# No predicted proteins\n')
        copies = parse_hits(temporary, markers, protein_ids)
        for cid in sequences: copies.setdefault(cid, {})
        copy_table(folder, copies)
        temporary.replace(hits)
        record = dict(schema=1, signature=signature, database=str(hmm.resolve()), database_sha256=context['hmm_sha256'],
                      markers=markers, total_markers=len(markers), sequences=sequences, contigs=copies,
                      hits_sha256=file_sha256(hits), method='HMM gathering cutoffs' if '--cut_ga' in (thresholds if protein_ids else []) else 'E-value <=1e-10')
        atomic_json(result, record)
    finally:
        temporary.unlink(missing_ok=True)
    return record


def report_markers(root, points):
    """Never transfer counts to different DNA, or claim zero markers for an old run."""
    root = Path(root)
    roots = [root / 'initial', root]
    state = root / 'v2_run.json'
    if state.is_file():
        saved = json.loads(state.read_text())
        if saved.get('source_run'): roots.append(Path(saved['source_run']))
    profiles = []
    for source in roots:
        for relative in ('final/scg/contig_scgs.json', 'scg/contig_scgs.json'):
            path = run_path(source,relative)
            if path.is_file(): profiles.append(json.loads(path.read_text()))
    if not profiles: return None
    reference = profiles[0]
    sequences = {p['id']: p for p in points}
    for record in profiles:
        if record.get('database_sha256') != reference.get('database_sha256'): continue
        for cid, copies in record.get('contigs', {}).items():
            if cid in sequences and record.get('sequences', {}).get(cid) == sequences[cid].get('sequence_sha256'):
                if not isinstance(copies, dict) or any(marker not in reference['markers'] or type(n) is not int or n < 1 for marker, n in copies.items()):
                    raise ValueError('Invalid saved SCG copies for contig: ' + cid)
                sequences[cid]['scg'] = copies
                sequences[cid]['scg_unique'] = len(copies)
                sequences[cid]['scg_copies'] = sum(copies.values())
    return dict(total_markers=reference['total_markers'], markers=reference['markers'],
                database_sha256=reference['database_sha256'], method=reference['method'])
