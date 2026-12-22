"""Keep the matched NR proteins and reuse their original taxonomy after reassembly."""
from __future__ import annotations

import json
import re
from pathlib import Path

from bin._internal.metahopper_layout import run_path
from bin._internal.metahopper_run_info import file_sha256
from bin._internal.metahopper_state import atomic_json


def reference_paths(out):
    folder = run_path(Path(out), 'diamond')
    return folder / 'matched_nr.faa', folder / 'matched_nr.json', folder / 'matched_nr.dmnd'


def split_primary(raw, hits, out, *, wanted=None):
    """Keep public hits.tsv at seven columns and save full matched proteins separately."""
    sequences, taxa = {}, {}
    temporary = Path(hits).with_name(Path(hits).name + '.writing')
    try:
        with Path(raw).open() as source, temporary.open('w') as result:
            for number, line in enumerate(source, 1):
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) != 8:
                    raise ValueError(f'Invalid DIAMOND subject export at row {number}: expected full_sseq as column 8')
                query, subject, *_, taxids, sequence = fields
                if wanted is not None and subject not in wanted: continue
                sequence = sequence.upper()
                if not sequence or not re.fullmatch('[A-Z*]+', sequence):
                    raise ValueError('DIAMOND returned an invalid full protein sequence: ' + subject)
                if subject in sequences and sequences[subject] != sequence:
                    raise ValueError('One NR subject ID identifies different sequences: ' + subject)
                sequences[subject] = sequence
                taxa.setdefault(subject, set()).update(t for t in taxids.split(';') if t.isdigit())
                result.write('\t'.join(fields[:7]) + '\n')
        if wanted is not None and wanted - sequences.keys():
            raise ValueError('Cannot recover matched NR proteins from the configured database: ' + sorted(wanted - sequences.keys())[0])
        if wanted is not None:
            taxa = {subject: set() for subject in wanted}
            with Path(hits).open() as source:
                for line in source:
                    fields = line.rstrip('\r\n').split('\t')
                    if fields: taxa[fields[1]].update(t for t in fields[6].split(';') if t.isdigit())
        if wanted is None: temporary.replace(hits)
        faa, metadata, _ = reference_paths(out)
        faa_tmp = faa.with_suffix('.writing')
        with faa_tmp.open('w') as handle:
            for subject, sequence in sequences.items():
                handle.write('>' + subject + '\n' + sequence + '\n')
        faa_tmp.replace(faa)
        atomic_json(metadata, dict(schema=1, hits_sha256=file_sha256(hits), fasta_sha256=file_sha256(faa),
                                  subjects={key: ';'.join(sorted(value, key=int)) or '0' for key, value in taxa.items()}))
    finally:
        temporary.unlink(missing_ok=True)


def prepare_reference(runner, args, config, out, hits, query, extra, log):
    """Older seven-column hits need one subject-export search; never add new subjects."""
    faa, metadata, database = reference_paths(out)
    reference = None
    try:
        saved = json.loads(metadata.read_text())
        if saved['hits_sha256'] == file_sha256(hits) and saved['fasta_sha256'] == file_sha256(faa):
            reference = saved
    except (OSError, ValueError, KeyError, TypeError):
        pass
    if reference is None:
        wanted = {line.split('\t')[1] for line in Path(hits).read_text().splitlines() if line.strip()}
        if wanted:
            log('     Exporting full NR subject proteins for saved DIAMOND hits (same original queries; original subject set only)')
            raw = run_path(Path(out), 'diamond/subject_export.partial.tsv')
            try:
                runner.run('diamond', ['blastp', '--db', config['diamond_db'], '--query', query, '--out', raw,
                                      '--threads', args.threads, *extra, '--outfmt', '6',
                                      'qseqid', 'sseqid', 'pident', 'length', 'evalue', 'bitscore', 'staxids', 'full_sseq'],
                           'matched_nr_export')
                split_primary(raw, hits, out, wanted=wanted)
            finally:
                raw.unlink(missing_ok=True)
        else:
            faa.write_text('')
            atomic_json(metadata, dict(schema=1, hits_sha256=file_sha256(hits), fasta_sha256=file_sha256(faa), subjects={}))
        reference = json.loads(metadata.read_text())
    if reference['subjects']:
        if database.is_file() and reference.get('database_sha256') == file_sha256(database):
            log('     Reuse matched NR database: ' + str(database))
            return [faa, metadata, database]
        temporary = database.with_name('matched_nr.building.dmnd')
        try:
            runner.run('diamond', ['makedb', '--in', faa, '--db', temporary, '--threads', args.threads], 'matched_nr_makedb')
            if not temporary.is_file() or not temporary.stat().st_size:
                raise RuntimeError('DIAMOND did not create the matched-NR database')
            temporary.replace(database)
            reference['database_sha256'] = file_sha256(database)
            atomic_json(metadata, reference)
        finally:
            temporary.unlink(missing_ok=True)
        log(f'     Matched NR reference: {len(reference["subjects"]):,} proteins; {faa}')
    else:
        database.unlink(missing_ok=True)
        log('     No NR subjects matched; the reduced reference is empty')
    return [faa, metadata] + ([database] if reference['subjects'] else [])


def restore_taxonomy(raw, hits, metadata):
    """Preserve every original taxid, including multi-taxon NR protein records."""
    subjects = json.loads(Path(metadata).read_text())['subjects']
    temporary = Path(hits).with_suffix('.writing')
    try:
        with Path(raw).open() as source, temporary.open('w') as result:
            for number, line in enumerate(source, 1):
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) != 6 or fields[1] not in subjects:
                    raise ValueError(f'Invalid reduced-NR subject at row {number}')
                result.write('\t'.join(fields + [subjects[fields[1]]]) + '\n')
        temporary.replace(hits)
    finally:
        temporary.unlink(missing_ok=True)
