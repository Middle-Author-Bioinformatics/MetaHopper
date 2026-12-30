"""Portable Bakta/HMM reports and compatible cross-sample summaries."""
from __future__ import annotations
import csv
import hashlib
import html
import json
from pathlib import Path
from bin._internal.metahopper_pathway_view import sha256, searched_model_catalog, build_gene_presence
from bin._internal.metahopper_pathway_core import build_core_display

SCHEMA = 'metahopper-pathway-profile-1'
SUMMARY_FIELDS = ['sample', 'symbiont', 'bin_id', 'pathway', 'panel_percent', 'panel_status', 'route_status',
                  'detected_scored_components', 'total_scored_components', 'pseudogene_components',
                  'partial_components', 'operon_support', 'error']
GENE_FIELDS = ['sample', 'symbiont', 'bin_id', 'pathway', 'component', 'label', 'state']
PRESENCE_STATES = dict(detected='present', pseudogene='present', partial='present',
                       not_detected='absent', candidate_only='absent')
PRESENCE_METHODS = dict(
    gene_presence='Each section shows the principal biosynthesis components of its selected pathway. Present means a contributing HMM match meets its model cutoff and coverage requirement; absent means no qualifying match. Fusion profiles contribute evidence to the corresponding components.',
    absence='Alternative-fusion labels, supporting domains and downstream or salvage targets are excluded from the main matrix. All configured HMM searches and original evidence are retained. Failed or incomplete analyses cannot supply absence calls.')


def with_gene_presence(data):
    """Upgrade saved profiles only when their searched panel can be verified."""
    if all(k in data for k in ('gene_definitions', 'gene_presence', 'model_catalog')):
        return data
    result = dict(data, warnings=list(data.get('warnings', [])))
    try:
        config_path = Path(__file__).resolve().parents[2] / 'pathwaygenie' / 'pathwaygenie_config.json'
        panel = data.get('panel_identity', {})
        if sha256(config_path) != panel.get('config'):
            raise ValueError('The saved HMM configuration differs from this installation; regenerate the sample report')
        config = json.loads(config_path.read_text())
        manifest = dict(libraries=panel.get('libraries', []))
        catalog = searched_model_catalog(config, manifest)
        minimum = (panel.get('parameters') or {}).get('min_hmm_coverage') or 0.6
        definitions, calls = build_gene_presence(config, data['bins'], data['hits'], catalog, minimum)
        result.update(model_catalog=catalog, gene_definitions=definitions, gene_presence=calls)
    except (OSError, ValueError, KeyError) as error:
        result.update(model_catalog=[], gene_definitions=[], gene_presence=[])
        result['warnings'].append('Gene presence inventory unavailable: ' + str(error))
    return result


def with_core_display(data, config=None):
    """Add the compact pathway presentation without modifying source calls."""
    data = with_gene_presence(data)
    if all(key in data for key in ('core_gene_definitions', 'core_gene_presence')):
        return data
    if config is None:
        path = Path(__file__).resolve().parents[2] / 'pathwaygenie' / 'pathwaygenie_config.json'
        if path.is_file() and sha256(path) == data.get('panel_identity', {}).get('config'):
            config = json.loads(path.read_text())
    definitions, calls = build_core_display(data, config)
    return dict(data, core_gene_definitions=definitions, core_gene_presence=calls)


def gene_presence_rows(data):
    """Binary display rows; retain the original evidence and intact scoring."""
    data = with_core_display(data)
    bins = [r for r in data['bins'] if r.get('source_state') == 'current' and r.get('status') == 'ok']
    definitions = data['core_gene_definitions']
    evidence = {(r['sample'], r['bin_id'], r['pathway'], r['component']): r for r in data['core_gene_presence']}
    # An untested/missing result is never converted to absence. Omit a whole
    # comparison column when any displayed bin lacks a valid result for it.
    definitions = [d for d in definitions if all(
        evidence.get((b['sample'], b['bin_id'], d['pathway'], d['component']), {}).get('state') in PRESENCE_STATES
        for b in bins)]
    rows = []
    for b in bins:
        for d in definitions:
            row = evidence[(b['sample'], b['bin_id'], d['pathway'], d['component'])]
            rows.append({**{k: row.get(k, d.get(k, '')) for k in GENE_FIELDS},
                         'state': PRESENCE_STATES[row['state']]})
    return rows


def atomic_text(path, value):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name('.'+path.name+'.tmp'); temp.write_text(value); temp.replace(path)


def labels_from(directory):
    """Use explicit saved labels; do not infer taxonomy from generated bin IDs."""
    labels = {}
    for name in ('input_labels.json','chosen_bins.json','selection/selection.json','selection.json'):
        path = Path(directory)/name
        if not path.is_file(): continue
        data = json.loads(path.read_text())
        if name == 'input_labels.json':
            labels.update(data); continue
        for row in data if isinstance(data,list) else data.get('bins',[]):
            key = row.get('bin') or row.get('id') or Path(row.get('file','')).stem
            if key and row.get('label'): labels[key] = row['label']
    return labels


def identity(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def sample_report(data, native_output, root, report_directory=None):
    native_output, root = Path(native_output), Path(root)
    destination = Path(report_directory) if report_directory else native_output
    destination.mkdir(parents=True,exist_ok=True)
    manifest = json.loads((native_output/'run_manifest.json').read_text())
    panel_identity = dict(config=manifest.get('config_sha256'),metadata=manifest.get('metadata_sha256'),
                          libraries=[{k:r.get(k) for k in ('group','sha256','cutoff_mode')} for r in manifest.get('libraries',[])],
                          parameters=data.get('parameters'))
    labels = labels_from(root)
    bins = [dict(r,sample=root.name,symbiont=labels.get(r['bin_id'],r['bin_id'])) for r in data['bins']]
    label_map = {r['bin_id']:r['symbiont'] for r in bins}
    common = lambda r:dict(r,sample=root.name,symbiont=label_map[r['bin_id']])
    evidence = {(r['bin_id'],r['component']):r for r in data['components']}
    components = []
    for row in bins:
        for definition in data['definitions']:
            call = evidence.get((row['bin_id'],definition['component']))
            valid = row.get('source_state') == 'current' and row['status'] != 'failed'
            if not valid or call is None:
                call = dict(state='unknown',value=None,copies=None,proteins='',pseudogene_proteins='',partial_proteins='',candidate_proteins='')
            components.append(dict(definition,**{k:v for k,v in call.items() if k!='bin_id'},bin_id=row['bin_id'],sample=root.name,symbiont=row['symbiont']))
    profile = dict(schema=SCHEMA,samples=[root.name],panel_signature=identity(panel_identity),panel_identity=panel_identity,
                   pathways=data['pathways'],definitions=data['definitions'],bins=bins,
                   summary=[common(r) for r in data['summary']],components=components,hits=[common(r) for r in data['hits']],
                   warnings=list(data.get('warnings',[])),methods=dict(
                       annotation='Bakta GenBank CDS coordinates; Bakta FAA proteins; HMMER model cutoffs',
                       coordinates='1-based inclusive; compound locations retained as separate parts',
                       completion='Percent of scored components with a qualifying match on a CDS without a Bakta pseudogene/partial flag',
                       pseudogenes='Bakta-confirmed flags on HMM-matched CDSs. Partial CDSs are separate; unflagged is not proof of function.',
                       **PRESENCE_METHODS,
                       proximity='GenBank CDS coordinates and intervening CDS count; no numeric locus-tag assumptions or cross-contig links',
                       **data.get('parameters',{})))
    profile.update(model_catalog=data.get('model_catalog', []),
                   gene_definitions=data.get('gene_definitions', []),
                   gene_presence=[common(r) for r in data.get('gene_presence', [])])
    profile = with_core_display(profile, json.loads((native_output/'config_used.json').read_text()))
    for row in bins:
        if row.get('pseudogene_assessment','').startswith('not_assessed'):
            profile['warnings'].append(row['symbiont']+': pseudogene detection unavailable ('+row['pseudogene_assessment']+'). Use the full Bakta database without --skip-pseudo for gene-loss analysis.')
    profile_path = destination/'pathway_profile.json'
    atomic_text(profile_path,json.dumps(profile,indent=2)+'\n')
    names = ('run_manifest.json','config_used.json','bin_qc.csv','pathway_summary.long.csv','component_definitions.csv',
             'component_evidence.long.csv','all_model_hits.csv')
    sources = {(native_output/n).relative_to(destination).as_posix():sha256(native_output/n) for n in names}
    sources[profile_path.name] = sha256(profile_path)
    atomic_text(destination/'pathway_profile_manifest.json',json.dumps(dict(schema=SCHEMA,files=sources),indent=2)+'\n')
    write_csv(destination/'pathway_summary.csv',profile['summary'],SUMMARY_FIELDS)
    write_csv(destination/'gene_states.csv',gene_presence_rows(profile),GENE_FIELDS)
    write_csv(destination/'gene_hits.csv',profile['hits'],['sample','symbiont']+list(dict.fromkeys(k for r in profile['hits'] for k in r if k not in ('sample','symbiont'))))
    return write_html(profile,destination/(destination.name+'.html'))


def write_csv(path, rows, fields):
    path = Path(path);temp=path.with_name('.'+path.name+'.tmp')
    with temp.open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields,extrasaction='ignore');writer.writeheader()
        for row in rows:
            writer.writerow({k:("'"+v if isinstance(v,str) and v.startswith(('=','+','-','@')) else v) for k,v in row.items()})
    temp.replace(path)


def load_profile(directory):
    directory = Path(directory).resolve()
    manifest = json.loads((directory/'pathway_profile_manifest.json').read_text())
    if manifest.get('schema')!=SCHEMA or 'pathway_profile.json' not in manifest.get('files',{}):
        raise ValueError('Unsupported or incomplete pathway profile: '+str(directory))
    for relative,digest in manifest['files'].items():
        path=directory/relative
        if not path.resolve().is_relative_to(directory) or not path.is_file() or sha256(path)!=digest:
            raise ValueError('Pathway evidence changed or is missing: '+str(path))
    data=json.loads((directory/'pathway_profile.json').read_text())
    if data.get('schema')!=SCHEMA:raise ValueError('Unsupported pathway profile schema')
    return data


def collect_profiles(directories):
    profiles=[with_core_display(load_profile(p)) for p in directories]
    if not profiles:raise ValueError('No completed pathway output folders found')
    if len({p['panel_signature'] for p in profiles})!=1:
        raise ValueError('Pathway panels, thresholds or neighborhood settings differ; rerun samples with matching settings before combining')
    names=[n for p in profiles for n in p['samples']]
    if len(names)!=len(set(names)):raise ValueError('Duplicate sample names; give each sample a distinct output directory name')
    if any(p['gene_definitions'] != profiles[0]['gene_definitions'] or p['model_catalog'] != profiles[0]['model_catalog'] for p in profiles[1:]):
        raise ValueError('Searched gene/HMM inventories differ; regenerate matching sample reports before combining')
    if any(p['core_gene_definitions'] != profiles[0]['core_gene_definitions'] for p in profiles[1:]):
        raise ValueError('Core biosynthesis definitions differ; regenerate matching sample reports before combining')
    combined={k:profiles[0][k] for k in ('schema','panel_signature','panel_identity','pathways','definitions','methods','gene_definitions','model_catalog','core_gene_definitions')}
    combined['samples']=names
    for k in ('bins','summary','components','hits','warnings','gene_presence','core_gene_presence'):combined[k]=[r for p in profiles for r in p[k]]
    return combined


def write_workbook(data, path):
    """Standard XLSX output usable on ordinary MetaHopper installations."""
    data = with_core_display(data)
    from openpyxl import Workbook
    from openpyxl.styles import Alignment,Font,PatternFill
    from openpyxl.utils import get_column_letter
    from openpyxl.formatting.rule import ColorScaleRule
    workbook=Workbook();workbook.remove(workbook.active)
    def sheet(name,rows,fields):
        ws=workbook.create_sheet(name);ws.append(fields)
        for row in rows:
            ws.append([row.get(k) for k in fields])
            for cell in ws[ws.max_row]:
                if isinstance(cell.value,str):cell.data_type='s'  # Literal labels, never formulas.
        ws.freeze_panes='D2';ws.auto_filter.ref=ws.dimensions;ws.row_dimensions[1].height=30
        for cell in ws[1]:
            cell.fill=PatternFill('solid',fgColor='234E49');cell.font=Font(color='FFFFFF',bold=True);cell.alignment=Alignment(wrap_text=True)
        for i,k in enumerate(fields,1):ws.column_dimensions[get_column_letter(i)].width=min(45,max(16,len(k)+2))
        return ws
    sheet('Pathway completeness',data['summary'],SUMMARY_FIELDS)
    sheet('Gene states',gene_presence_rows(data),GENE_FIELDS)
    pids=[p['id'] for p in data['pathways']]
    lookup={(r['sample'],r['bin_id'],r['pathway']):r.get('panel_percent') for r in data['summary']}
    matrix=[dict(sample=r['sample'],symbiont=r['symbiont'],bin_id=r['bin_id'],
                 **{p:lookup.get((r['sample'],r['bin_id'],p)) for p in pids}) for r in data['bins']]
    ws=sheet('Completeness matrix',matrix,['sample','symbiont','bin_id']+pids)
    if ws.max_row>1:
        ws.conditional_formatting.add(f'D2:{get_column_letter(ws.max_column)}{ws.max_row}',ColorScaleRule(
            start_type='num',start_value=0,start_color='F5F7F6',end_type='num',end_value=100,end_color='21685B'))
    sheet('Samples and bins',data['bins'],['sample','symbiont','bin_id','status','source_state','annotation_source','pseudogene_assessment','bases','orfs','error'])
    sheet('Methods',[dict(item=k,value=v if isinstance(v,str) else json.dumps(v)) for k,v in {**data['methods'],**PRESENCE_METHODS}.items()],['item','value'])
    temp=Path(path).with_name('.'+Path(path).name+'.tmp');workbook.save(temp);temp.replace(path)


def cohort_report(directories, output):
    output=Path(output).resolve()
    if any(output==Path(p).resolve() or output in Path(p).resolve().parents for p in directories):
        raise ValueError('Summary output must be separate from input sample folders')
    data=collect_profiles(directories);output.mkdir(parents=True,exist_ok=True)
    write_csv(output/'pathway_summary.csv',data['summary'],SUMMARY_FIELDS)
    write_csv(output/'gene_states.csv',gene_presence_rows(data),GENE_FIELDS)
    atomic_text(output/'summary.json',json.dumps(data,indent=2)+'\n')
    write_workbook(data,output/'pathway_master.xlsx')
    return write_html(data,output/(output.name+'.html'),cohort=True)


def write_html(data, path, cohort=False):
    data = with_core_display(data)
    data = dict(data, methods={**data.get('methods', {}), **PRESENCE_METHODS})
    css=Path(__file__).with_name('metahopper_pathway_heatmap.css').read_text()
    script=Path(__file__).with_name('metahopper_pathway_heatmap.js').read_text()
    payload=json.dumps(data,separators=(',',':')).replace('<','\\u003c').replace('>','\\u003e').replace('&','\\u0026')
    title='Pathways across samples' if cohort else 'Pathways · '+data['samples'][0]
    content='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'''+html.escape(title)+'''</title><style>'''+css+'''</style></head><body>
<header><div class="brand">MAB / METAHOPPER</div><div class="heading"><h1>'''+html.escape(title)+'''</h1><p>Bakta annotations · HMM pathway evidence</p></div><div id="counts"></div></header>
<main><section class="controls" aria-label="Heatmap filters">
<label>Sample<select id="sample"><option value="">All samples</option></select></label>
<label>Symbiont / bin<select id="symbiont"><option value="">All symbionts</option></select></label>
<label>Section<select id="pathway"></select></label>
<label>Find gene<input id="query" type="search" placeholder="Gene or HMM accession…"></label>
<label>View<select id="view"><option value="genes">Gene presence</option><option value="pathways">Pathway completeness</option></select></label>
<label>Cell size<input id="size" type="range" min="13" max="42" value="21"></label><button id="reset">Reset</button></section>
<div class="section-heading"><h2 id="section-title"></h2><p id="section-note"></p></div>
<section class="toolbar"><div id="legend"></div><div><button id="download-tsv">Export table</button> <button id="download-svg">Export SVG</button></div></section>
<div class="matrix-card"><div id="viewport" tabindex="0" aria-label="Scrollable interactive pathway heatmap"><div id="spacer"></div><canvas id="heatmap" role="img" aria-label="Click a heatmap cell to inspect evidence"></canvas></div><div id="empty" hidden>No bins or genes match these filters.</div></div>
<div class="foot"><span id="shown"></span><span>Click a cell for loci, coordinates and HMM evidence.</span></div>
<section id="detail" aria-live="polite"><div class="detail-heading"><h2>Evidence</h2><button id="close-detail" hidden>Clear</button></div><p>Select a gene or pathway cell above.</p></section>
<details class="methods"><summary>Methods and interpretation</summary><dl id="methods"></dl><p>Sections show the principal biosynthesis components of each pathway. Alternative-fusion labels, supporting domains and downstream or salvage targets are omitted from the main plots. Contributing HMMs, including fusion profiles, provide present/absent evidence for the corresponding components. The complete HMM searches and original pathway scores are retained.</p><div id="warnings"></div></details>
<footer><a href="pathway_summary.csv" download>Pathway table</a> · <a href="gene_states.csv" download>Gene presence</a>'''+(' · <a href="pathway_master.xlsx" download>Master spreadsheet (.xlsx)</a>' if cohort else '')+'''<span>MetaHopper / PathwayGenie</span></footer></main>
<script type="application/json" id="pathway-data">'''+payload+'''</script><script>'''+script+'''</script></body></html>'''
    atomic_text(path,content);return Path(path)
