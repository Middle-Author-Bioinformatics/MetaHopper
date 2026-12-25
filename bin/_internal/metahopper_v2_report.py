"""Standalone curation report for saved contigs and candidate bins."""
from __future__ import annotations
import json
import hashlib
import html
from datetime import datetime, timezone
from pathlib import Path
import tempfile
from bin import metahopper_binning as b
from bin._internal.metahopper_layout import run_path
from bin._internal.metahopper_report_theme import THEME_CSS, THEME_SCRIPT
from bin._internal.metahopper_profiles import survey_reports
from bin._internal.metahopper_scg import report_markers
from bin._internal.metahopper_state import report_path
from bin._internal.metahopper_saved_paths import CandidatePaths


def saved_assembly_graph(root, contig_ids, stage='final'):
    """Embed graph topology, preserving source IDs and all connecting segments."""
    from bin.metahopper_graph import build_catalog
    from bin._internal.metahopper_v2_import import read_source
    root = Path(root)
    initial = root / 'initial' if (root / 'initial').is_dir() else root
    if not initial.is_dir():
        return None
    source = read_source(root) if (root / 'v2_run.json').is_file() else initial
    extra = [path for folder in ('megahit', 'assembly') for pattern in ('*.gfa', '*.gfa.gz')
             for path in run_path(source,folder).glob(pattern)] if source != initial else []
    catalogue = build_catalog(initial, stage=stage, contig_ids=contig_ids, graph_paths=extra, compact=False)
    relevant = {mapping['graph'] for mappings in catalogue['contigs'].values() for mapping in mappings}
    graphs = [g for g in catalogue['graphs'] if g['id'] in relevant]
    if not graphs and len(catalogue['graphs']) == 1: graphs = catalogue['graphs']
    exported = []
    for graph in graphs:
        lines = ['H\tVN:Z:1.0\tTS:Z:' + graph.get('construction', 'assembly_graph') +
                 '\tSC:Z:' + graph.get('source_scope', 'saved_graph')]
        for node in graph['nodes']:
            line = f'S\t{node["id"]}\t*'
            if node['length']:
                line += f'\tLN:i:{node["length"]}'
            if node.get('depth') is not None:
                line += f'\tDP:f:{node["depth"]}'
            lines.append(line)
        lines.extend(f'L\t{edge["source"]}\t{edge["source_orient"]}\t{edge["target"]}\t'
                     f'{edge["target_orient"]}\t{edge["overlap"]}'
                     for edge in graph['links'] if edge.get('kind', 'L') == 'L')
        mapped = []
        for cid, mappings in catalogue['contigs'].items():
            mapping = mappings[0]
            if mapping['graph'] == graph['id']:
                mapped.append(cid)
            if mapping['graph'] == graph['id'] and mapping['steps'] != [[cid, '+']]:
                steps = ','.join(segment + orientation for segment, orientation in mapping['steps'])
                lines.append(f'P\t{cid}\t{steps}\t*')
        exported.append(dict(name=graph['source'], source_sha256=graph['source_sha256'],
                             gfa='\n'.join(lines) + '\n', mapped_contigs=mapped))
    if not exported: return None
    return exported[0] if len(exported) == 1 else dict(graphs=exported)


def report_data(root, registry, metrics, features=None):
    root = Path(root)
    catalogue = CandidatePaths(root,registry).catalogue
    if b.sha(catalogue) != registry['catalogue_sha256']: raise ValueError('Report catalogue changed')
    from bin._internal.metahopper_layout import analysis_root
    rows=features if features is not None else b.read_table(run_path(analysis_root(root), 'final/binarena/binarena_input.tsv'),['ID'])
    from bin._internal.metahopper_contigs import load_metrics
    contig_metrics=load_metrics(run_path(analysis_root(root), 'final/assembly/contig_metrics.tsv'))
    feature_map = {r['ID']: r for r in rows}
    points = []
    for cid, sequence in b.fasta(catalogue):
        row = dict(feature_map.get(cid, {}), id=cid, length=len(sequence), sequence_sha256=hashlib.sha256(sequence.upper().encode('ascii')).hexdigest())
        for key in list(row):
            if key not in ('id', 'ID', 'sha256', 'sequence_sha256') and not key.startswith('taxon_'):
                try: row[key] = float(row[key])
                except (ValueError, TypeError): row.pop(key, None)
        row.update(contig_metrics.get(cid,{}))
        points.append(row)
    bins = []
    for row in registry['bins']:
        item = {k: v for k, v in row.items() if k != 'fasta'}
        item['quality'] = metrics.get(row['id'], {})
        if item['quality'] and item['quality']['input_sha256'] != row['input_sha256']: raise ValueError('Stale quality score: ' + row['id'])
        bins.append(item)
    return dict(schema='metahopper-v2-report-1', catalogue_sha256=registry['catalogue_sha256'],
                candidate_signature=registry['signature'], points=points, bins=bins, sets=registry.get('sets', sorted({r['set'] for r in bins})),
                backend_status=registry.get('backend_status', []),
                reports=survey_reports(root), scg=report_markers(root, points),
                assembly_graph=saved_assembly_graph(root, {p['id'] for p in points}))


HTML = '''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>MetaHopper · PhyloFlash, Bin Summary and BinaRena</title><style>
:root{--bg:#f5f7f8;--card:#fff;--ink:#16222b;--mut:#63757f;--line:#dae3e7;--acc:#136b78;--accs:#e2f0f2;--surface:#f4f7f8;--hover:#f0f6f7;--grid:#e3eaed;--on-acc:#fff;--selection:#e2f0f2}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);line-height:1.45;font-family:Inter,ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif}.wrap{max-width:1500px;margin:0 auto;padding:22px}h1{margin:0;font-size:1.6rem;font-weight:660}h2{margin:0 0 12px;font-size:1rem;font-weight:660}.sub,.hint{color:var(--mut);font-size:.84rem}.sub{margin:6px 0 0}.card{background:var(--card);border:1px solid var(--line);border-radius:11px;padding:16px;margin-bottom:16px}.tabs{display:flex;gap:6px;margin:18px 0 14px;flex-wrap:wrap}.tab{padding:8px 15px;border:1px solid var(--line);border-radius:8px;background:var(--card);font-size:.92rem;font-weight:560;color:var(--mut)}.tab.active,button.p,button[aria-pressed="true"]{background:var(--acc);border-color:var(--acc);color:var(--on-acc)}
label{display:block;font-size:.78rem;color:var(--mut);font-weight:560}select,input,button{font:inherit;padding:7px 9px;border:1px solid var(--line);border-radius:7px;background:var(--card);color:var(--ink)}label select,label input{display:block;width:100%;margin-top:4px}button{cursor:pointer;font-weight:580}button:disabled{opacity:.45;cursor:default}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:11px;margin-bottom:13px}.controls{display:flex;gap:9px;align-items:center;flex-wrap:wrap;margin:10px 0}.controls label{display:flex;align-items:center;gap:6px}.controls label input{width:auto;margin:0}.plotwrap{display:grid;grid-template-columns:minmax(0,1fr) 280px;gap:15px}.stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:12px;margin-bottom:16px}.stat{border:1px solid var(--line);border-radius:9px;padding:12px}.stat span{display:block;color:var(--mut);font-size:.78rem}.stat strong{font-size:1.25rem}.tablewrap{overflow:auto;max-height:62vh;border:1px solid var(--line);border-radius:8px}table{border-collapse:collapse;width:100%;font-size:.86rem}th,td{padding:7px 9px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}th{background:var(--accs);position:sticky;top:0}th:first-child,td:first-child{text-align:left}th button{border:0;padding:0;background:transparent;font-weight:620}tbody tr:hover{background:var(--hover)}.bin-link{border:0;padding:0;background:transparent;color:var(--acc);text-decoration:underline;text-underline-offset:3px}.quality-note{white-space:normal;text-align:left;min-width:150px}.details-button{padding:3px 8px;font-size:.8rem}
canvas{overflow-anchor:none;display:block;width:100%;height:540px;border:1px solid var(--line);border-radius:8px;background:var(--card);touch-action:none;cursor:crosshair}#tooltip{position:fixed;background:var(--card);color:var(--ink);border:1px solid var(--line);border-radius:8px;box-shadow:0 5px 24px #0003;white-space:pre-wrap;padding:10px;pointer-events:none;font-size:12px;max-width:450px;z-index:9}#legend{max-height:150px;overflow:auto;font-size:.78rem;display:flex;gap:8px 15px;flex-wrap:wrap;margin-top:9px;color:var(--mut)}.swatch{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px}.status{color:var(--acc);white-space:pre-wrap}.selection-count{font-weight:650;color:var(--acc)}.sidebar{border-left:1px solid var(--line);padding-left:15px}.sidebar button{margin:5px 0}.sidebar input{width:100%}.sidebar .hint{margin-top:5px}.side-actions{display:flex;gap:5px;flex-wrap:wrap}[hidden]{display:none!important}button:focus-visible,input:focus-visible,select:focus-visible{outline:2px solid var(--acc);outline-offset:2px}@media(max-width:1050px){.plotwrap{grid-template-columns:1fr}.sidebar{border-left:0;border-top:1px solid var(--line);padding:15px 0 0}.wrap{padding:12px}}
.saved-bins{list-style:none;padding:0;margin:8px 0;max-height:200px;overflow:auto}.saved-bins li{padding:8px 0;border-bottom:1px solid var(--line)}.saved-bins button{display:block;margin:0;text-align:left;overflow-wrap:anywhere}.saved-bins small{color:var(--mut)}.complete-set{margin-top:18px;font-size:.84rem}.complete-set summary{cursor:pointer;color:var(--mut)}#fullscreen{margin-left:auto}.plot-column{min-width:0}
#settingsToggle{display:none}#plotPanel.maximized #settingsToggle{display:block;margin-left:auto}#plotPanel.maximized #fullscreen{margin-left:0}#plotPanel.maximized #plotSettings{display:none}#plotPanel.maximized.show-settings #plotSettings{display:block}
#plotPanel.maximized{position:fixed;inset:0;z-index:100;margin:0;padding:12px;width:100%;height:100vh;height:100dvh;max-width:none;overflow:auto;border-radius:0;display:flex;flex-direction:column;background:var(--card)}#plotPanel.maximized .grid{margin-bottom:8px;gap:8px}#plotPanel.maximized>.hint{margin:3px 0 8px}#plotPanel.maximized .controls{margin:6px 0;gap:6px}#plotPanel.maximized .plotwrap{flex:1;min-height:280px;grid-template-columns:minmax(0,1fr) 280px;overflow:hidden}#plotPanel.maximized .plot-column{display:flex;flex-direction:column;min-height:0}#plotPanel.maximized canvas{flex:1 1 0;height:0;min-height:200px}#plotPanel.maximized #legend{max-height:50px;flex-shrink:0}#plotPanel.maximized .plot-column>.hint{margin:4px 0}#plotPanel.maximized .sidebar{min-height:0;overflow:auto;border-left:1px solid var(--line);border-top:0;padding:0 4px 0 15px}#plotPanel:fullscreen{width:100vw;height:100vh;height:100dvh}@media(max-width:760px){#plotPanel.maximized .plotwrap{display:block;overflow:auto}#plotPanel.maximized .plot-column{min-height:420px}#plotPanel.maximized .sidebar{border-left:0;border-top:1px solid var(--line);padding:15px 0}}
#legend .bin-legend-item{display:inline-flex;align-items:center;gap:6px;font-size:inherit;color:inherit;font-weight:inherit}#legend input[type=color]{width:24px;height:24px;padding:2px;margin:0;cursor:pointer}.graph-layout{display:grid;grid-template-columns:minmax(0,1fr) 280px;gap:12px}#graphStage{min-width:0}#graphRoutes{max-height:500px;overflow:auto;border:1px solid var(--line);border-radius:8px;padding:10px}#graphRouteList{display:grid;grid-template-columns:1fr;gap:8px;margin-bottom:12px}@media(max-width:850px){.graph-layout{grid-template-columns:1fr}#graphRoutes{max-height:320px}}.graph-route{display:flex;flex-direction:column;align-items:flex-start;gap:3px;text-align:left;white-space:normal;overflow-wrap:anywhere}.graph-route span{font-size:.75rem;color:var(--mut)}.graph-route[aria-pressed=true]{border-color:#258bd2;background:var(--accs)}
#graphDialog{width:min(1200px,96vw);max-height:94vh;overflow:auto;background:var(--card);color:var(--ink);border:1px solid var(--line);border-radius:11px;padding:16px}#graphDialog .controls label{white-space:nowrap}#graphDialog::backdrop{background:#0008}#closeGraph{margin-left:auto}#graphStage svg{display:block;width:100%;height:500px;max-height:55vh;min-height:240px;background:var(--card);border:1px solid var(--line);border-radius:8px;touch-action:none;cursor:grab}#graphTip{position:fixed;z-index:120;pointer-events:none;white-space:pre-wrap;background:var(--card);border:1px solid var(--line);padding:8px;border-radius:7px;max-width:420px;font-size:12px}
__THEME_CSS__
.survey-frame{width:100%;height:78vh;border:0;background:#fff;border-radius:8px}
</style><script>__THEME_SCRIPT__</script></head><body><div class="wrap">
<header><h1>MetaHopper</h1><p class="sub">Compare bins, inspect contigs and export your curated bin assignments.</p></header>
<nav class="tabs"><button id="phyloflashTab" class="tab">PhyloFlash</button><button id="binsTab" class="tab active">Bin Summary</button><button id="plotTab" class="tab">BinaRena</button><button id="kraken2Tab" class="tab" hidden>Kraken2</button></nav>
<p id="backendStatus" class="status hint" role="status" hidden></p>
<section id="phyloflashPanel" class="card" hidden><p id="phyloflashMissing" class="hint">No saved PhyloFlash HTML report is available. The survey may have been skipped, or this older run did not retain its HTML.</p><iframe id="phyloflashFrame" class="survey-frame" title="PhyloFlash report" sandbox="allow-scripts allow-downloads" hidden></iframe></section>
<section id="kraken2Panel" class="card" hidden><iframe id="kraken2Frame" class="survey-frame" title="Kraken2 interactive taxonomic report" sandbox="allow-scripts allow-downloads"></iframe></section>
<section id="binControls" class="card"><div class="grid"><label>Bin set<select id="set"></select></label><label>Find a bin<input id="search" type="search" placeholder="Bin name"></label></div><div class="controls"><button id="start" class="p">Use this bin set</button><button id="resetFilters">Reset filters</button><span class="hint">Click a bin name to select its contigs in BinaRena.</span></div></section>
<section id="binsPanel" class="card"><div id="binStats" class="stats"></div><p id="summary" class="hint"></p><div class="tablewrap"><table><thead><tr><th><button id="sort_label">Bin</button></th><th><button id="sort_contigs">Contigs</button></th><th><button id="sort_length">Length (bp)</button></th><th><button id="sort_N50">N50</button></th><th><button id="sort_GC_percent">GC %</button></th><th><button id="sort_mean_coverage">Mean coverage (×)</button></th><th><button id="sort_circular_contigs">Circular contigs</button></th><th><button id="sort_completeness_percent">CheckM completeness %</button></th><th><button id="sort_contamination_percent">CheckM contamination %</button></th><th><button id="sort_scg_completeness_percent">SCG completeness %</button></th><th><button id="sort_scg_redundancy_percent">SCG redundancy %</button></th><th>QC</th><th></th></tr></thead><tbody id="rows"></tbody></table></div>
<div id="binDetails" hidden style="margin-top:18px"><div class="controls"><h2 id="binDetailTitle"></h2><button id="closeBinDetails">Close details</button></div><p id="binDetailSummary" class="hint"></p><label>Find a contig<input id="binContigSearch" type="search" placeholder="Contig ID"></label><p id="binContigCount" class="hint"></p><div class="tablewrap"><table><thead><tr><th>Contig</th><th>Length (bp)</th><th>GC %</th><th>Coverage (×)</th><th>Coding density</th><th>Circular</th></tr></thead><tbody id="binContigs"></tbody></table></div><button id="showBinPlot" style="margin-top:10px">Show this bin in BinaRena</button></div>
<details id="expansionComparison" hidden style="margin-top:18px"><summary>Before / after expansion</summary><p class="hint">QUAST and CheckM measurements of the original and expanded bins. The report displays the new assemblies regardless of whether these scores improve.</p><div class="tablewrap"><table><thead><tr><th>Bin</th><th>Version</th><th>Length (bp)</th><th>Contigs</th><th>N50</th><th>CheckM completeness %</th><th>CheckM contamination %</th></tr></thead><tbody id="comparisonRows"></tbody></table></div></details></section>
<section id="plotPanel" class="card" hidden><div class="controls"><button id="backToBins">← Bin Summary</button><h2 id="plotTitle">Contig explorer</h2><button id="settingsToggle" aria-expanded="false" aria-controls="plotSettings">Plot settings</button><button id="fullscreen" aria-pressed="false" title="Maximize BinaRena with zoom, lasso and bin controls">⛶ Maximize</button></div>
<div id="plotSettings">
<div class="grid"><label>X axis<select id="x"></select></label><label>X scale<select id="xs"></select></label><label>Y axis<select id="y"></select></label><label>Y scale<select id="ys"></select></label></div>
<p class="hint">Root and log scales spread out low values; square and cube emphasize high values. Axis numbers stay in original units.</p>
<div class="grid"><label>Colour by<select id="color"></select></label><label>Restrict to bin<select id="binFilter"></select></label><label>Minimum contig length<input id="minLength" type="number" value="0" min="0" step="500"></label></div>
<div class="grid"><label>Search names<input id="q" type="search" placeholder="Contig ID or bin name"></label><label>Exclude names<input id="exclude" type="search" placeholder="e.g. unclassified; comma-separated = OR"></label><label>Size by<select id="size"></select></label><label>Size scale<select id="power"><option value="0" selected>Uniform size</option><optgroup label="Compress large values"><option value="0.3333333333333333">Cube root (∛x)</option><option value="0.5">Square root (√x)</option></optgroup><option value="1">Linear (x)</option><optgroup label="Expand large values"><option value="2">Square (x²)</option><option value="3">Cube (x³)</option></optgroup></select></label></div>
</div>
<div class="plotwrap"><div class="plot-column"><div class="controls"><button id="zoomMode" aria-pressed="false" title="Scroll to zoom; drag to pan"><svg width="16" height="16" viewBox="0 0 24 24" aria-hidden="true"><circle cx="10" cy="10" r="6" fill="none" stroke="currentColor" stroke-width="2"/><path d="m15 15 6 6" stroke="currentColor" stroke-width="2"/></svg> Zoom</button><button id="fit">Fit plot</button><button id="fitSelected">Fit selection</button><button id="zoomIn" aria-label="Zoom in">＋ Zoom in</button><button id="zoomOut" aria-label="Zoom out">− Zoom out</button><button id="clear">Clear selection</button><button id="showGraph">Assembly graph</button><label><input id="hideSaved" type="checkbox" checked> Hide saved contigs</label></div><p id="modeHint" class="hint">Selection mode: drag to lasso; Shift adds to the selection.</p><canvas id="canvas" aria-label="Contig scatter plot"></canvas><div id="legend"></div><div class="controls"><span class="hint">Click a colour swatch to change it. Colours stay fixed while filtering.</span><button id="resetColors">Reset colours</button></div><p id="shown" class="hint"></p><p class="hint">Name filters match contig IDs and displayed bin names, including Unassigned. Tiny dots disappear with square/cube sizes; Uniform size shows all contigs.</p></div>
<aside class="sidebar"><h2>Save a bin</h2><p id="selected" class="selection-count"></p><div style="margin:0 0 14px"><div class="hint">Selected genome size</div><strong id="selectionSize" aria-live="polite" style="font-size:1.15rem;color:var(--ink)">0 bp</strong></div><div style="margin-bottom:14px"><div class="hint">Bacterial SCG estimates</div><strong id="selectionScg" aria-live="polite">Unavailable</strong><p id="scgHint" class="hint">Reference-marker estimates for the selected contigs.</p></div><label>Bin name<input id="label" list="savedNames" autocomplete="off" placeholder="Name this bin…"></label><datalist id="savedNames"></datalist><div class="side-actions"><button id="assign" class="p">Save selection as bin</button><button id="unassign" title="Select contigs from a saved bin to put them back in the working plot">Unsave selection</button><button id="undo" title="Undo the most recent saved selection or bin change">Undo last bin change</button></div><p id="status" class="status" role="status"></p><p class="hint">Saved contigs leave the working plot. Click a saved bin below to review it, or uncheck Hide saved contigs.</p><h2 style="margin-top:20px">Saved bins</h2><p id="savedSummary" class="hint"></p><ul id="savedBins" class="saved-bins"></ul><button id="exportSaved" class="p">Export saved bins (.tsv)</button><p class="hint">Exports only the bins you saved. Generate FASTAs on the server with metahopper_export.py -i RUN --bins bins.tsv -o bin_fastas.</p><p class="hint">Export the TSV to keep your bins beyond this open report.</p><h2 style="margin-top:20px">Local assembly</h2><button id="loadAssembly">Load assembly FASTA</button><input id="assemblyFile" type="file" accept=".fasta,.fa,.fna,.fasta.gz,.fa.gz,.fna.gz" hidden><p id="assemblyStatus" class="hint" role="status">Load the matching assembly to download bin FASTAs. Otherwise use the TSV with the backend helper.</p><button id="exportFasta" disabled>Download saved bins (.zip)</button><details class="complete-set"><summary>Complete bin set</summary><p id="curatedSummary" class="hint"></p><button id="export">Export complete bin set (.tsv)</button><button id="exportCompleteFasta" disabled>Download complete bins (.zip)</button><p class="hint">Includes untouched bins from the starting candidate set.</p></details></aside></div><div id="tooltip" hidden></div>
<dialog id="graphDialog" aria-labelledby="graphTitle"><div class="controls"><h2 id="graphTitle">Assembly graph for selected contigs</h2><button id="closeGraph">Close</button></div>
<p class="hint">The saved graph is included. Select an ordered path, export its TSV, then generate FASTA on the server with metahopper_export.py -i RUN --path path.tsv -o path.fasta.</p>
<div class="controls"><label id="graphSourceLabel" hidden>Source graph<select id="graphSource"></select></label><label>Node limit<select id="graphLimit"><option value="500">500</option><option value="1000">1,000</option><option value="2000">2,000</option></select></label><label>Display<select id="graphComponent" disabled><option value="all">All components</option></select></label><button id="graphFit">Fit graph</button><button id="graphDownload">Download SVG</button></div>
<p id="graphStatus" class="status" role="status">Select contigs to explore their saved assembly graph.</p><div class="controls"><button id="graphPathUndo" disabled>Undo last segment</button><button id="graphPathClear" disabled>Clear path</button><button id="graphPathReverse" disabled>Reverse path</button><button id="graphPathTsv" disabled>Export path (.tsv)</button></div><p id="graphPathStatus" class="status" role="status">Click a segment to start, then follow directly linked segments, including gray connectors.</p><div id="graphPathNext" class="controls" role="group" aria-label="Valid next graph segments" hidden></div><div class="graph-layout"><div id="graphStage"></div><details id="graphRoutes" open><summary>Possible routes</summary><p class="hint">Includes gray connecting segments. Previews visit each segment once. Select a route to highlight it and replace your current path.</p><div class="controls"><label>Start<select id="graphRouteStart"></select></label><label>End<select id="graphRouteEnd"></select></label></div><p id="graphRouteSummary" class="hint" role="status"></p><div id="graphRouteList" role="group" aria-label="Possible graph routes"></div></details></div><div id="graphTip" role="tooltip" hidden></div>
<p class="hint">Orange: selected contig segments. Gray: connecting segments. Blue outline: your chosen path. Green outline: a valid next segment; the buttons also select short connectors. Missing coverage means no segment-level depth is available; colors do not encode coverage. Scroll to zoom; drag to pan. Width reflects segment length; short segments have a larger invisible click target. Lines show graph connections; a connection alone does not establish that contigs belong in the same bin.</p>
<details><summary>Mapping details</summary><p class="hint">Connectivity ignores orientation and uses only GFA L links. Gaps and containment records do not create links. Path names and sequence-free segments cannot be sequence-verified.</p><p id="graphMapping" class="hint" style="white-space:pre-wrap"></p></details></dialog></section>
<p class="hint">Share this HTML file by itself. Pass exported bin or graph-path TSVs to metahopper_export.py -i RUN on the server to recover FASTAs.</p></div>
<script id="data" type="application/json">__DATA__</script><script>__SEQUENCE_SCRIPT__</script><script>__GRAPH_SCRIPT__</script><script>__SCRIPT__</script></body></html>'''

def render_report(data, run_name=None):
    """One viewer for candidate bins, legacy runs and expanded assemblies."""
    phase = data.get('phase', 'candidate')
    script = Path(__file__).with_name('metahopper_v2.js').read_text()
    payload = json.dumps(data, separators=(',', ':'), allow_nan=False).replace('<', '\\u003c')
    text = HTML.replace('__THEME_CSS__', THEME_CSS).replace('__THEME_SCRIPT__', THEME_SCRIPT)
    if run_name is not None:
        built = datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
        detail = html.escape(f"{run_name} · {data.get('stage', phase)} bins · built {built}")
        text = text.replace('<header><h1>MetaHopper</h1>', '<header><h1>MetaHopper</h1><p class="sub">' + detail + '</p>')
    if phase == 'saved':
        text = text.replace('Generate FASTAs on the server with metahopper_export.py -i RUN --bins bins.tsv -o bin_fastas.',
                            'Generate FASTAs on the server with metahopper_export.py -i RUN --bins bins.tsv -o bin_fastas. Targeted expansion requires a candidate run.')
    if phase == 'expanded':
        text = text.replace('Compare bins, inspect contigs and export your curated bin assignments.',
                            'Expanded bins with fresh coverage, composition and marker estimates. FASTAs and this report are saved in the expansion output directory.')
        text = text.replace('Generate FASTAs on the server with metahopper_export.py -i RUN --bins bins.tsv -o bin_fastas.',
                            'Keep this TSV with the expanded run. Expanded-contig assignments cannot be sent back to the original-catalogue expansion helper.')
    text = text.replace('__SEQUENCE_SCRIPT__', Path(__file__).with_name('metahopper_v2_sequences.js').read_text())
    text = text.replace('__GRAPH_SCRIPT__', Path(__file__).with_name('metahopper_v2_graph.js').read_text()).replace('__SCRIPT__', script).replace('__DATA__', payload)
    return text


def save_html(output, text):
    """Publish a complete HTML, preserving the previous report on write failure."""
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix='.' + output.name + '-') as directory:
        temporary = Path(directory) / 'report.html'
        temporary.write_text(text, encoding='utf-8')
        if output.is_file():
            temporary.chmod(output.stat().st_mode & 0o777)
        temporary.replace(output)
    # Keep an older report as a backup, outside the main output listing.
    if output.resolve() == report_path(output.parent):
        legacy = output.parent / 'metahopper_report.html'
        if legacy != output and legacy.is_file():
            import time
            backup = run_path(output.parent,'logs')
            backup.mkdir(exist_ok=True)
            legacy.rename(backup / ('metahopper_report.' + str(time.time_ns()) + '.html.bak'))
    return output


def write_report(root, registry, metrics, features=None, phase='candidate', output=None):
    root = Path(root); data = report_data(root, registry, metrics, features); data['phase'] = phase
    output = save_html(output or report_path(root), render_report(data, root.name))
    print('Standalone curation report: ' + str(output), flush=True)
    return output


def refresh_report(root, output=None):
    """Change presentation only; preserve catalogue identity and exported TSVs."""
    from bin._internal.metahopper_state import output_lock, digest
    root = Path(root).expanduser().resolve()
    with output_lock(root):
        from bin._internal.metahopper_layout import state as load_state
        state=load_state(root)
        if state.get('schema')!='metahopper-v2-1' and state.get('workflow')!='curation' or state.get('status')!='completed':
            raise ValueError('Report refresh requires a completed candidate run')
        registry = json.loads((root / 'candidate_bins.json').read_text())
        if digest({k:v for k,v in registry.items() if k != 'signature'}) != registry['signature']:
            raise ValueError('Candidate catalogue metadata changed')
        if registry['signature'] != state.get('candidate_signature'):
            raise ValueError('Candidate catalogue does not match the completed run')
        paths=CandidatePaths(root,registry)
        if b.sha(paths.classification) != registry['classification_sha256']:
            raise ValueError('Candidate taxonomy changed')
        for row in registry['bins']:
            if b.sha(paths.resolve(row['fasta'])) != row['input_sha256']:
                raise ValueError('Candidate FASTA changed: ' + row['id'])
        if state.get('candidate_quality') is False:
            return write_report(root, registry, {}, output=output)
        quality = root / 'quality'
        proof = json.loads((quality / 'quality_manifest.json').read_text())
        if proof.get('status') != 'completed' or b.sha(quality / 'quality.json') != proof['files'].get('quality.json'):
            raise ValueError('Saved quality results changed or are incomplete')
        return write_report(root, registry, json.loads((quality / 'quality.json').read_text()), output=output)
