"""Saved survey reports and optional Kraken2 profiling; never filter pipeline inputs."""
from __future__ import annotations

import base64
import html
import json
import mimetypes
import re
import shutil
import tempfile
from pathlib import Path

from bin._internal.metahopper_layout import run_path
from bin._internal.metahopper_state import atomic_json, digest, fingerprint
from bin._internal.metahopper_reads import read_set
from bin._internal.metahopper_run_info import file_sha256


def kraken_database(value):
    path = Path(value).expanduser()
    if not path.is_absolute():
        raise ValueError('--kraken2-db requires the full absolute path to a preformatted database')
    path = path.resolve()
    for name in ('hash.k2d', 'opts.k2d', 'taxo.k2d'):
        target = path / name
        if not target.is_file() or not target.stat().st_size:
            raise ValueError('Incomplete Kraken2 database: missing or empty ' + str(target))
    return path


def preflight_kraken(config, database):
    path = kraken_database(database)
    command = config.get('tools', {}).get('kraken2', ['kraken2'])
    if not isinstance(command, list) or not command or not all(isinstance(s, str) for s in command):
        raise ValueError('tools.kraken2 must be a nonempty executable/prefix array')
    if not shutil.which(command[0]):
        raise ValueError('Missing executable for kraken2: ' + command[0])
    return path


def kraken_rows(path):
    """Read the standard six-column Kraken report, retaining its taxonomic tree."""
    rows, stack, seen = [], [], set()
    for number, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line.strip():
            continue
        fields = line.split('\t', 5)
        if len(fields) != 6:
            raise ValueError(f'Invalid Kraken2 report at {path}:{number}')
        _, clade, direct, rank, taxid, indented = fields
        clade, direct = int(clade), int(direct)
        depth = len(indented) - len(indented.lstrip(' '))
        if depth % 2 or not taxid.isdigit() or taxid in seen or direct < 0 or clade < direct:
            raise ValueError(f'Invalid Kraken2 counts/taxonomy at {path}:{number}')
        seen.add(taxid)
        while stack and stack[-1][0] >= depth:
            stack.pop()
        parent = stack[-1][1] if stack else None
        rows.append(dict(taxid=taxid, name=indented.strip(), rank=rank,
                         clade=clade, direct=direct, parent=parent))
        stack.append((depth, taxid))
    if not rows:
        raise ValueError('Kraken2 produced an empty report: ' + str(path))
    return rows


def merge_kraken_reports(paths):
    merged = {}
    for path in paths:
        for row in kraken_rows(path):
            taxid = row['taxid']
            if taxid not in merged:
                merged[taxid] = dict(row)
            else:
                previous = merged[taxid]
                if any(previous[key] != row[key] for key in ('name', 'rank', 'parent')):
                    raise ValueError('Kraken2 reports disagree on the lineage for taxid ' + taxid)
                previous['clade'] += row['clade']; previous['direct'] += row['direct']
    children = {}
    for row in merged.values():
        children.setdefault(row['parent'], []).append(row)
    total = sum(row['clade'] for row in children.get(None, []))
    lines = []
    def visit(row, depth):
        descendants = sorted(children.get(row['taxid'], []), key=lambda r: (-r['clade'], r['taxid']))
        if sum(child['clade'] for child in descendants) + row['direct'] > row['clade']:
            raise ValueError('Kraken2 child counts exceed their parent: ' + row['taxid'])
        lines.append(f'{100 * row["clade"] / total if total else 0:.6f}\t{row["clade"]}\t'
                     f'{row["direct"]}\t{row["rank"]}\t{row["taxid"]}\t' + '  ' * depth + row['name'])
        return dict(id=row['taxid'], name=row['name'], rank=row['rank'], count=row['clade'],
                    direct=row['direct'], children=[visit(child, depth + 1) for child in descendants])
    tree = dict(id='all', name='All sequences', rank='', count=total, direct=0,
                children=[visit(row, 0) for row in sorted(children.get(None, []), key=lambda r: (r['taxid'] != '0', -r['clade'], r['taxid']))])
    return '\n'.join(lines) + '\n', tree


def krona_report(tree, *, database, units):
    data = json.dumps(tree, separators=(',', ':'), allow_nan=False).replace('<', '\\u003c')
    script = Path(__file__).with_name('metahopper_krona.js').read_text()
    return ('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
            '<title>Kraken2 taxonomic profile</title><style>body{font:15px system-ui;margin:20px;color:#16222b;background:#fff}'
            'button,select{font:inherit;margin:3px;padding:5px 9px;border:1px solid #ccd6da;border-radius:6px;background:#fff;cursor:pointer}'
            '.layout{display:grid;grid-template-columns:minmax(300px,800px) minmax(200px,1fr);gap:20px}svg{width:100%;height:auto}'
            '#children{max-height:70vh;overflow:auto}#children button{display:block;width:95%;text-align:left}#details{white-space:pre-wrap}'
            'path{stroke:#fff;stroke-width:.7;cursor:pointer}path:hover{stroke:#111;stroke-width:2}.muted{color:#63757f}'
            '@media(max-width:850px){.layout{grid-template-columns:1fr}}</style>'
            '<h1>Kraken2 taxonomic profile</h1><p class="muted">Interactive taxonomic hierarchy. Counts are ' + html.escape(units) +
            (('; each read pair counts as one fragment' if units == 'read fragments' else '') +
             '. Click a sector to zoom; use the breadcrumbs to return.</p>') +
            '<p class="muted">Database: ' + html.escape(str(database)) + '</p><nav id="breadcrumbs"></nav>'
            '<label>Visible levels <select id="levels"><option>3</option><option selected>5</option><option>8</option></select></label>'
            '<div class="layout"><svg id="chart" viewBox="-420 -420 840 840" role="img" aria-label="Kraken2 taxonomic sunburst"></svg>'
            '<aside><h2 id="current"></h2><p id="details"></p><div id="children"></div></aside></div>'
            '<script id="taxonomy" type="application/json">' + data + '</script><script>' + script + '</script></html>')


def run_kraken(runner, database, reads, assembly, out, threads, log=print):
    """Profile disjoint retained read streams, or supplied contigs when reads are absent."""
    out = Path(out); database = preflight_kraken(runner.config, database)
    reads = read_set(reads)
    groups = ([('paired', reads.paired)] if reads.paired else [])
    if reads.singles: groups.append(('single', reads.singles))
    if not groups: groups = [('contigs', (Path(assembly),))]
    units = 'read fragments' if reads else 'initial assembly contigs'
    context = dict(schema=1, database=str(database), db_files=[fingerprint(database / name) for name in ('hash.k2d', 'opts.k2d', 'taxo.k2d')],
                   tool=runner.command('kraken2', []), inputs=[fingerprint(path) for _, files in groups for path in files], units=units)
    signature = digest(context)
    folder = out / 'kraken2'; folder.mkdir(parents=True, exist_ok=True)
    proof = folder / 'profile.json'
    expected_files = {'kraken2.report.tsv', 'kraken2.krona.html'} | {name + '.report.tsv' for name, _ in groups}
    try:
        previous = json.loads(proof.read_text())
        if (previous.get('signature') == signature and previous.get('status') == 'completed'
                and set(previous.get('files', {})) == expected_files and all(
                (folder / name).is_file() and file_sha256(folder / name) == value for name, value in previous['files'].items())):
            log('Reuse Kraken2 profile: ' + str(folder)); return previous
    except (OSError, ValueError, KeyError, TypeError):
        pass
    log('Kraken2 taxonomic profile (' + units + ')')
    work = run_path(out, 'work'); work.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='kraken2-', dir=work) as temporary:
        temporary = Path(temporary); reports = []
        for name, files in groups:
            report = temporary / (name + '.report.tsv')
            arguments = ['--db', database, '--threads', threads, '--report', report, '--output', '/dev/null']
            if name == 'paired': arguments.append('--paired')
            runner.run('kraken2', arguments + list(files), 'kraken2_' + name)
            reports.append(report)
        report_text, tree = merge_kraken_reports(reports)
        (temporary / 'kraken2.report.tsv').write_text(report_text)
        (temporary / 'kraken2.krona.html').write_text(krona_report(tree, database=database, units=units))
        files = {}
        for path in sorted(temporary.iterdir()):
            target = folder / path.name
            path.replace(target); files[target.name] = file_sha256(target)
        record = dict(status='completed', signature=signature, context=context, files=files,
                      total=tree['count'], units=units)
        atomic_json(proof, record)
    log('Kraken2 report: ' + str(folder / 'kraken2.report.tsv'))
    log('Kraken2 interactive HTML: ' + str(folder / 'kraken2.krona.html'))
    return record


def portable_html(path):
    """Inline small local report links/assets so embedded reports stay portable."""
    path = Path(path); text = path.read_text()
    def inline(match):
        attribute, quote, value = match.groups()
        if not value or re.match(r'[A-Za-z][A-Za-z0-9+.-]*:|[/#]', value):
            return match.group(0)
        target = (path.parent / html.unescape(value)).resolve()
        if not target.is_relative_to(path.parent.resolve()) or not target.is_file():
            return match.group(0)
        if target.suffix.lower() not in ('.csv', '.tsv', '.svg', '.png', '.jpg', '.css'):
            return match.group(0)
        mime = mimetypes.guess_type(target.name)[0] or 'application/octet-stream'
        data = base64.b64encode(target.read_bytes()).decode('ascii')
        return attribute + '=' + quote + 'data:' + mime + ';base64,' + data + quote
    return re.sub(r'\b(src|href|data)=[\s]*([\"\'])([^\"\']*)\2', inline, text)


def survey_reports(root):
    root = Path(root)
    roots = [root / 'initial', root]
    state = root / 'v2_run.json'
    if state.is_file():
        record = json.loads(state.read_text())
        if record.get('source_run'): roots.append(Path(record['source_run']))
    result = {}
    for key, relative in [('phyloflash', 'phyloflash/sample.phyloFlash.html'), ('kraken2', 'kraken2/kraken2.krona.html')]:
        for source in roots:
            status=run_path(source, 'phyloflash/status.json')
            if key=='phyloflash' and status.is_file():
                record=json.loads(status.read_text())
                if record.get('status')=='failed':
                    logfile=run_path(source, 'logs/phyloflash.log')
                    record['download']=logfile.relative_to(root).as_posix() if logfile.is_relative_to(root) else None
                    result['phyloflash_failure']=record
                    break
            path = run_path(source,relative)
            if path.is_file() and path.stat().st_size:
                result[key] = portable_html(path); break
    return result
