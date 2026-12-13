"""Standalone, two-tab curation report for explicit V2 candidate versions."""
from __future__ import annotations
import json
from pathlib import Path
from helper_script import metahopper_binning as b


def report_data(root, registry, metrics, features=None):
    root = Path(root)
    catalogue = Path(registry['catalogue'])
    if b.sha(catalogue) != registry['catalogue_sha256']: raise ValueError('Report catalogue changed')
    rows = features if features is not None else b.read_table(root / 'initial/final/binarena/binarena_input.tsv', ['ID'])
    feature_map = {r['ID']: r for r in rows}
    points = []
    for cid, sequence in b.fasta(catalogue):
        row = dict(feature_map.get(cid, {}), id=cid, length=len(sequence))
        for key in list(row):
            if key not in ('id', 'ID', 'sha256') and not key.startswith('taxon_'):
                try: row[key] = float(row[key])
                except (ValueError, TypeError): row.pop(key, None)
        points.append(row)
    bins = []
    for row in registry['bins']:
        item = {k: v for k, v in row.items() if k != 'fasta'}
        item['quality'] = metrics.get(row['id'], {})
        if item['quality'] and item['quality']['input_sha256'] != row['input_sha256']: raise ValueError('Stale quality score: ' + row['id'])
        bins.append(item)
    return dict(schema='metahopper-v2-report-1', catalogue_sha256=registry['catalogue_sha256'],
                candidate_signature=registry['signature'], points=points, bins=bins, sets=registry.get('sets', sorted({r['set'] for r in bins})),
                backend_status=registry.get('backend_status', []))


HTML = '''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>MetaHopper V2 · Bin curation</title><style>
:root{font:15px system-ui;color:#dce6ec;background:#111c25;color-scheme:dark}body{margin:0;padding:24px}h1{margin:0;font-size:26px}p{color:#aebfc9}button,select,input{font:inherit;border:1px solid #435965;background:#1b2c36;color:inherit;padding:8px 12px;border-radius:5px}button{cursor:pointer}button.active{background:#337b80}button:disabled{opacity:.5;cursor:default}nav,.controls{display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin:15px 0}label{display:flex;gap:6px;align-items:center}section{border:1px solid #344955;border-radius:8px;padding:18px}table{border-collapse:collapse;width:100%;font-size:13px}th,td{text-align:left;padding:9px;border-bottom:1px solid #344955}a{color:#86d2d4}.tablewrap{overflow:auto;max-height:65vh}canvas{width:100%;height:540px;background:#172832;border:1px solid #435965;touch-action:none}#tooltip{position:fixed;background:#09151e;border:1px solid #86d2d4;white-space:pre-wrap;padding:10px;pointer-events:none;font-size:12px;max-width:450px;z-index:9}.status{color:#9edcd5;white-space:pre-wrap}.hint{font-size:13px}#legend{max-height:90px;overflow:auto;font-size:12px;display:flex;gap:16px;flex-wrap:wrap}.swatch{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px}[hidden]{display:none!important}.export{background:#28686d}
</style><h1>MetaHopper V2</h1><p>Compare candidate bins, curate one bin set, then export it for expansion and annotation.</p>
<nav><button id="binsTab" class="active">Bins</button><button id="plotTab">BinaRena</button></nav>
<p id="backendStatus" class="status hint" role="status" hidden></p>
<div class="controls"><label>Candidate set <select id="set"></select></label><label>Find a bin <input id="search" placeholder="Bin name"></label><button id="start">Start curation from this set</button></div>
<section id="binsPanel"><p id="summary"></p><div class="tablewrap"><table><thead><tr><th>Bin</th><th>Contigs</th><th>Length</th><th>N50</th><th>GC %</th><th>CheckM completeness %</th><th>Contamination %</th><th>Quality scope</th></tr></thead><tbody id="rows"></tbody></table></div></section>
<section id="plotPanel" hidden><div class="controls"><label>X <select id="x"></select></label><label>Y <select id="y"></select></label><label><input id="logX" type="checkbox">log X</label><label><input id="logY" type="checkbox">log Y</label><label>Color <select id="color"></select></label><label>Size <select id="size"></select></label><label>Scale <select id="power"><option value="0">Uniform</option><option value="0.5">Square root</option><option value="1" selected>Linear</option><option value="2">Square</option><option value="3">Cube</option></select></label></div>
<div class="controls"><button id="zoomIn">Zoom +</button><button id="zoomOut">Zoom −</button><button id="fit">Fit</button><label><input id="wheel" type="checkbox">Scroll to zoom</label><label>Drag <select id="drag"><option value="lasso">Lasso selection</option><option value="pan">Pan</option></select></label><button id="clear">Clear selection</button><span id="selected"></span></div>
<canvas id="canvas" aria-label="Contig scatter plot"></canvas><p class="hint">Hover for contig information. Click to toggle a point; drag to lasso. Click a bin name in Bins to select all its contigs. Shift adds to a selection. Missing axis values are omitted. Bin quality axes refer to the current candidate color set; edited curated bins require fresh assessment.</p><div id="legend"></div>
<div class="controls"><label>Curated bin <input id="label" placeholder="Bin label"></label><button id="assign">Move selection to bin</button><button id="unassign">Remove from curated bins</button><button id="undo">Undo</button></div></section>
<section style="margin-top:16px"><h3>Curated bin set</h3><p id="curatedSummary">Choose a candidate set to start curation.</p><div class="controls"><label>Load assignments <input id="load" type="file" accept=".tsv,.txt,.json"></label><button id="export" class="export">Export bin assignments (.tsv)</button></div><p class="hint">Share this HTML file by itself. Export the complete curated bin assignments as a small text file, then give that file and the original V2 run directory to the backend expansion helper. Sequences stay on the backend; unassigned contigs are excluded.</p><div id="status" class="status" role="status"></div></section><div id="tooltip" hidden></div>
<script id="data" type="application/json">__DATA__</script><script>__SCRIPT__</script></html>'''


def write_report(root, registry, metrics, features=None, phase='candidate'):
    root = Path(root); data = report_data(root, registry, metrics, features); data['phase'] = phase
    script = Path(__file__).with_name('metahopper_v2.js').read_text()
    payload = json.dumps(data, separators=(',', ':'), allow_nan=False).replace('<', '\\u003c')
    text = HTML
    if phase == 'expanded':
        text = text.replace('Compare candidate bins, curate one bin set, then export it for expansion and annotation.',
                            'Chosen expanded bins. Review exact-sequence quality scores; final FASTAs are in the backend final-results ZIP.')
        text = text.replace('then give that file and the original V2 run directory to the backend expansion helper.',
                            'and retain it with this expanded run. The original-catalogue expansion helper does not accept expanded-contig assignments.')
    text = text.replace('__SCRIPT__', script).replace('__DATA__', payload)
    (root / 'metahopper_report.html').write_text(text)
    print('Standalone V2 report: ' + str(root / 'metahopper_report.html'), flush=True)
