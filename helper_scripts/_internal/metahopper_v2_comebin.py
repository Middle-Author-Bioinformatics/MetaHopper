"""Recognize COMEbin's specific insufficient-marker-seed outcome in V2 only."""
from collections import Counter, defaultdict
import json
from pathlib import Path

from helper_scripts import metahopper_binning as b

NO_SEEDS = 'Marker hits mapped to input contigs, but no usable marker seed set could be generated.'
ALIASES = {'TIGR00388': 'TIGR00389', 'TIGR00471': 'TIGR00472',
           'TIGR00408': 'TIGR00409', 'TIGR02386': 'TIGR02387'}


def marker_evidence(reference, hmmout):
    """Reproduce the 2quarter selector's 1001 bp/40% coverage/upper-median rule.

    A count of one is a limitation of this initializer, not a genome-count claim.
    Invalid or unmatched evidence cannot justify skipping a failed backend.
    """
    lengths = {cid: len(seq) for cid, seq in b.fasta(reference)}
    markers = defaultdict(set)
    raw = mapped = accepted = 0
    with Path(hmmout).open() as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'): continue
            fields = line.split()
            if len(fields) < 22: raise ValueError('Malformed COMEbin marker domain table')
            raw += 1
            cid = fields[0]
            while cid not in lengths and '_' in cid: cid = cid.rsplit('_', 1)[0]
            if cid not in lengths: continue
            mapped += 1
            model_length, start, end = int(fields[5]), int(fields[15]), int(fields[16])
            if not 1 <= start <= end <= model_length: raise ValueError('Invalid COMEbin marker coordinates')
            if lengths[cid] >= 1001 and (end - start) / model_length >= .4:
                accepted += 1
                markers[ALIASES.get(fields[3], fields[3])].add(cid)
    counts = sorted(map(len, markers.values()))
    return dict(raw_hits=raw, mapped_hits=mapped, accepted_hits=accepted,
                marker_families=len(counts), contigs_per_marker=dict(sorted(Counter(counts).items())),
                seed_selector_median=counts[len(counts) // 2] if counts else 0)


def read_skip(work):
    path = Path(work) / 'comebin/v2_skip.json'
    if not path.is_file(): return None
    record = json.loads(path.read_text())
    required = {'comebin/result.json', 'comebin/run.log', 'contigs.fasta.bacar_marker.hmmout',
                'contigs.fasta.bacar_marker.2quarter_lencutoff_1001.seed.err'}
    if (record.get('schema') != 'metahopper-v2-comebin-skip-1' or record.get('method') != 'comebin' or
            record.get('status') != 'skipped' or record.get('reason_code') != 'insufficient_marker_seeds' or
            set(record.get('files', {})) != required):
        raise ValueError('Invalid COMEbin skip record')
    if not all(b.sha(b.within(Path(work) / name, work)) == value for name, value in record['files'].items()):
        raise ValueError('COMEbin skip evidence changed; inspect the retained failed attempt')
    return record


def recover_no_seeds(work, tools, threads, device, seed, minimum_bin):
    """Keep a verified failed attempt and record a separate, explicit skip receipt.

    Called after V2 verifies prepared inputs and BAMs. Also handles old failed
    attempts on resume, without retraining or deleting their embeddings/logs.
    Every other backend failure continues through the ordinary error path.
    """
    work = Path(work)
    result_path = work / 'comebin/result.json'
    if not result_path.is_file(): return None
    result = json.loads(result_path.read_text())
    if result.get('status') != 'failed' or result.get('method') != 'comebin': return None
    mapping = json.loads((work / 'mapping.json').read_text())
    expected = dict(input_files=b.load_inputs(work)['files'], bam_files=mapping['bam_files'],
                    tools=b.check_method(tools, 'comebin'), device=device, seed=seed, min_bin_size=minimum_bin,
                    commands=b.method_commands(work, 'comebin', tools, threads, device, seed, minimum_bin))
    previous = read_skip(work)
    if previous:
        if previous['context'] != expected: raise ValueError('COMEbin skip inputs/settings changed; use a new V2 output directory')
        return previous
    if result.get('context') != expected: return None
    paths = [result_path, work / 'comebin/run.log', work / 'contigs.fasta.bacar_marker.hmmout',
             work / 'contigs.fasta.bacar_marker.2quarter_lencutoff_1001.seed.err']
    if not all(path.is_file() for path in paths): return None
    if NO_SEEDS not in paths[-1].read_text(): return None
    log = paths[1].read_text(errors='replace')
    if 'RuntimeError: Marker seed generation failed with status 3;' not in log: return None
    seed_path = work / 'contigs.fasta.bacar_marker.2quarter_lencutoff_1001.seed'
    if seed_path.exists() and seed_path.stat().st_size: return None
    bins = work / 'comebin/raw/comebin_res/comebin_res_bins'
    if bins.exists() and any(bins.iterdir()): return None
    try: evidence = marker_evidence(work / 'contigs.fasta', paths[2])
    except (ValueError, OSError): return None
    if (not evidence['marker_families'] or evidence['mapped_hits'] != evidence['raw_hits'] or
            evidence['seed_selector_median'] > 1): return None
    reason = ('COMEbin skipped: insufficient marker seeds (seed-selector median '
              f"{evidence['seed_selector_median']}; requires at least 2).")
    record = dict(schema='metahopper-v2-comebin-skip-1', method='comebin', status='skipped',
                  reason_code='insufficient_marker_seeds', reason=reason, context=expected,
                  marker_evidence=evidence, files={path.relative_to(work).as_posix(): b.sha(path) for path in paths})
    b.atomic_json(work / 'comebin/v2_skip.json', record)
    return record
