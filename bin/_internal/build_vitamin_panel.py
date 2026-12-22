"""Rebuild the bundled vitamin extension from the verified B-vitamin collection ZIP.

Maintainer utility only; normal annotation uses the already bundled model files.
"""
import argparse
import csv
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import re
import zipfile

REPO = Path(__file__).resolve().parents[2]
PANEL = REPO / 'pathwaygenie/Pathway_Gene_HMMs'
CONFIG = REPO / 'pathwaygenie/pathwaygenie_config.json'
ALIASES = {
    'ribE': 'ribC', 'bioH': 'bioH_activity', 'folQ_alternatives': 'folQ',
    'nadB': 'NAD_iminoaspartate', 'nadB2': 'NAD_iminoaspartate',
    'thiH': 'thiamine_iminoacetate', 'thiO': 'thiamine_iminoacetate',
    'panD': 'beta_alanine', 'panP': 'beta_alanine',
    'folE': 'folate_GTPCH', 'folE2': 'folate_GTPCH',
    'cbiK': 'B12_cobalt_insertion', 'cbiX': 'B12_cobalt_insertion',
    'cbiL': 'corrin_C20_methylase', 'cobI': 'corrin_C20_methylase',
    'cbiH': 'corrin_C17_methylase', 'cobJ': 'corrin_C17_methylase',
    'cbiF': 'corrin_C11_methylase', 'cobM': 'corrin_C11_methylase',
    'cbiJ': 'corrin_6A_reduction', 'cobK': 'corrin_6A_reduction',
    'cbiC': 'corrin_8_mutase', 'cobH': 'corrin_8_mutase',
    'cobO': 'B12_adenosylation', 'pduO': 'B12_adenosylation', 'eutT': 'B12_adenosylation',
}
FUSIONS = {'thiDE': ['thiD', 'thiE'], 'ribBA': ['ribA', 'ribB'],
           'coaBC': ['coaB', 'coaC'], 'pabAB': ['pabA', 'pabB'], 'cysG': ['cobA_methyl', 'sirC']}
ROUTES = [
 ('thiamine', 'Thiamine (B1; ThiG route to TMP)', 'B1', 'thiC thiD thiF thiS thiG thiamine_iminoacetate thiE',
  'ThiH or ThiO supplies iminoacetate. ThiG family evidence remains unassayed for confirmation. Shared DXP/sulfur supply is assumed.'),
 ('thiamine_thi4', 'Thiamine (B1; Thi4 route to TMP)', 'B1', 'thiC thiD thi4 thiE',
  'Alternative thiazole route; a broad Thi4-family hit cannot alone confirm bacterial Thi4 activity.'),
 ('niacin_aspartate', 'Niacin / NAD (B3; aspartate route)', 'B3', 'NAD_iminoaspartate nadA nadC nadD nadE',
  'NadB or NadX/NadB2 supplies iminoaspartate. Downstream NAD enzymes also occur in salvagers; all selected upstream steps are required.'),
 ('niacin_kynurenine', 'Niacin / NAD (B3; kynurenine route)', 'B3', 'kynA kynB kmo kynU haao nadC nadD nadE',
  'Alternative tryptophan-derived route. Kmo lacks a selected specific model and remains unassayed. Catabolic homologs need pathway context.'),
 ('pantothenate', 'Pantothenate (B5; PanE route)', 'B5', 'panB panE beta_alanine panC',
  'PanD or PanP provides beta-alanine. PanG and physiological IlvC replacements are not inferred from generic reductase evidence. CoA synthesis is downstream activation.'),
 ('pyridoxal_dxp', 'Pyridoxal phosphate (B6; DXP-dependent)', 'B6', 'dxs epd pdxB serC pdxA pdxJ pdxH',
  'DXP-dependent PLP synthesis. Shared Dxs/SerC activities alone cannot establish vitamin synthesis.'),
 ('pyridoxal_pdxST', 'Pyridoxal phosphate (B6; PdxST)', 'B6', 'pdxS pdxT',
  'Separate DXP-independent, glutamine-fed route. PdxS can use free ammonia under some conditions; PdxT is required only by this selected route definition.'),
 ('folate', 'Folate (B9; conventional pterin/PABA route)', 'B9', 'folate_GTPCH folQ folB folK pabA pabB pabC folP folC folA',
  'FolE or FolE2 initiates the pterin branch. FolB2 and nonorthologous phosphatase alternatives are not universal required genes. Chorismate supply is assumed; FolM does not substitute automatically for FolA.'),
 ('cobalamin_corrin_anaerobic', 'B12 corrin ring (early cobalt)', 'B12',
  'cobA_methyl sirC B12_cobalt_insertion corrin_C20_methylase corrin_C17_methylase corrin_C11_methylase cbiG cbiD corrin_6A_reduction cbiE cbiT corrin_8_mutase cbiA_cobB',
  'Early-cobalt route from uroporphyrinogen III. Shared Cbi/Cob HMMs support one activity, not two enzymes. This phase alone does not establish cobalamin production.'),
 ('cobalamin_corrin_aerobic', 'B12 corrin ring (late cobalt)', 'B12',
  'cobA_methyl corrin_C20_methylase cobG corrin_C17_methylase corrin_C11_methylase cobF corrin_6A_reduction cbiE cbiT corrin_8_mutase cbiA_cobB cobN cobS_chelatase cobT_chelatase',
  'Late-cobalt/CobG route. The CbiE/T models assay the two activities provided by CobL; both are required. CobZ alternatives remain candidates. This phase alone does not establish cobalamin production.'),
 ('cobalamin_nucleotide_loop', 'B12 nucleotide-loop assembly', 'B12',
  'cobR B12_adenosylation cbiP_cobQ pduX cobD cbiB cobU cobT_ligand cobS_loop cobC',
  'Late assembly including aminopropanol supply. CobR/PduX are unassayed. Adenosylation and several loop enzymes also function in salvage. Corrin-ring and lower-ligand phases must be assessed separately.'),
 ('cobalamin_dmb_aerobic', 'B12 DMB lower ligand (BluB)', 'B12', 'bluB',
  'Oxygen-dependent DMB formation from reduced FMN: one selected reaction, not the whole B12 pathway. Other cobamides may have different lower ligands.'),
 ('cobalamin_dmb_bzaAB', 'B12 DMB lower ligand (BzaAB)', 'B12', 'bzaA bzaB bzaC bzaD bzaE',
  'Anaerobic benzimidazole route initiated by BzaA plus BzaB. BzaC has no native cutoff in the published file and remains unassayed.'),
 ('cobalamin_dmb_bzaF', 'B12 DMB lower ligand (BzaF)', 'B12', 'bzaF bzaC bzaD bzaE',
  'Alternative initiation by BzaF replaces the BzaA/B pair. BzaC remains unassayed; the route cannot be declared supported without it.'),
]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def components(target):
    return [] if target == 'cobL' else FUSIONS.get(target, [ALIASES.get(target, target)])


def unique(values):
    return list(dict.fromkeys(values))


def partition_libraries(models, profiles, config):
    """Keep independently verifiable vitamin libraries small and cacheable."""
    vitamin = {r['model_id']: r['vitamins'].split(',')[0] for r in profiles}
    groups = {}
    for model in models:
        if model.get('library') and model['group'] != 'context_only':
            groups.setdefault(vitamin[model['accession']], []).append(model)
    libraries = []
    for vit in ('B1', 'B2', 'B3', 'B5', 'B6', 'B7', 'B9', 'B12'):
        part, size = 1, 0
        for model in groups.get(vit, []):
            if size and size + model['bytes'] > 8_000_000:
                part += 1; size = 0
            name = f'vitamins_{vit}_{part}'
            model['library'] = name + '.hmm'
            if not any(lib['group'] == name for lib in libraries):
                libraries.append(dict(group=name, path='libraries/'+name+'.hmm',
                                      cutoff_mode='trusted', context_only=False))
            size += model['bytes']
    libraries.append(dict(group='vitamin_context', path='libraries/vitamin_context.hmm',
                          cutoff_mode='trusted', context_only=True))
    config['extra_libraries'] = libraries


def build(collection):
    with zipfile.ZipFile(collection) as z:
        base = 'Bacterial_B_vitamin_HMMs/'
        rows = list(csv.DictReader(io.StringIO(z.read(base+'model_manifest.tsv').decode()), delimiter='\t'))
        coverage = list(csv.DictReader(io.StringIO(z.read(base+'pathway_coverage.tsv').decode()), delimiter='\t'))
        cfg = json.loads(CONFIG.read_text())
        manifest = json.loads((PANEL/'download_manifest.json').read_text())
        existing = {m['accession']: m for m in manifest['models']}
        if any(m.get('library') for m in existing.values()):
            raise ValueError('This panel already contains a vitamin extension; rebuild from the original base panel.')
        with (PANEL/'gene_model_map.tsv').open() as f:
            reader = csv.DictReader(f, delimiter='\t'); fields = reader.fieldnames; mapping = list(reader)
        for target in coverage:
            for c in components(target['target']):
                cfg['components'].setdefault(c, dict(label=c, assay_scope='not_assayed', notes=target['notes']))
        records = {}
        for part in z.read(base+'B_vitamins.hmm').decode().split('//'):
            if not part.strip():
                continue
            data = (part.lstrip('\r\n')+'//\n').encode()
            acc = re.search(rb'^ACC\s+(\S+)', data, re.M)
            name = re.search(rb'^NAME\s+(\S+)', data, re.M).group(1).decode()
            key = acc.group(1).decode() if acc else next(r['model_id'] for r in rows if r['hmm_name'] == name)
            records[key] = data
        for r in rows:
            a = r['model_id']
            if r['library'] != 'B_vitamins.hmm':
                path = PANEL/'review_only/BzaC.hmm'; path.parent.mkdir(exist_ok=True)
                path.write_bytes(z.read(base+r['library'])); continue
            data = records[a]
            if sha(data) != r['source_sha256']:
                raise ValueError('Source bytes differ: '+a)
            targets = r['targets'].split(',')
            comps = unique(c for t in targets for c in components(t))
            specific = (r['source'] == 'Shelton et al.' or (r['source'] != 'EBI-EMBL' and
                        r['ncbi_family_type'] in ('equivalog', 'equivalog_domain')))
            if 'cobZ_ring' in targets:
                specific = False  # TcuA/B homologs also occur outside B12 synthesis.
            if a in existing:
                rule = cfg['model_rules'][a]
                rule['components'] = unique(rule['components']+(comps if specific else []))
            else:
                original = data
                if not r['original_accession']:
                    data = re.sub(rb'(?m)^(NAME\s+[^\n]+\n)', lambda m: m.group(1)+('ACC   '+a+'\n').encode(), data, count=1)
                relative = 'hmms/vitamins/'+a+'.hmm'; path = PANEL/relative
                path.parent.mkdir(exist_ok=True); path.write_bytes(data)
                header = dict(line.split(None, 1) for line in data.decode().splitlines()
                              if line.startswith(('NAME ', 'ACC ', 'LENG ', 'TC ', 'GA ')))
                header = {k: v.strip() for k, v in header.items()}
                group = 'function_models' if specific else 'context_only'
                model = dict(key=a.split('.')[0], accession=a,
                    source_database='Pfam' if r['source'] == 'EBI-EMBL' else 'Published Bza HMM' if r['source'] == 'Shelton et al.' else 'TIGRFAM' if a.startswith('TIGR') else 'NCBIfam',
                    group=group, url=r['source_url'], relative_file=relative, original_name=header['NAME'],
                    description=r['product'], length=int(header['LENG']), TC=header['TC'], GA=header.get('GA', ''),
                    sha256=sha(data), bytes=len(data), targets=unique(ALIASES.get(t, t) for t in targets),
                    library='vitamins.hmm' if specific else 'vitamin_context.hmm', upstream_sha256=sha(original))
                if not r['original_accession']:
                    model['derived_accession'] = a
                manifest['models'].append(model)
                rule = dict(target='/'.join(unique(ALIASES.get(t, t) for t in targets if t != 'cobL')) or '/'.join(targets),
                    components=comps if specific else [], target_call='specific' if specific else 'domain_only',
                    context_only=not specific, min_hmm_coverage=0.85 if any(t in FUSIONS for t in targets) else 0.6,
                    notes=r['evidence_scope']+'; '+r['product'])
                if len(set(targets)&{'cbiH','cobJ','cbiL','cobI','cbiF','cobM','cbiJ','cobK','cbiC','cobH','cbiE','cbiT','cobL'}) > 1:
                    rule['target_call'] = 'shared_family' if specific else 'domain_only'
                cfg['model_rules'][a] = rule
                source = dict.fromkeys(fields, '')
                source.update(target_gene=rule['target'], pathway=r['vitamins'], model_accession=a,
                    source_database=model['source_database'], panel_role=group, model_scope=r['ncbi_family_type'],
                    source_product=r['product'], native_hmm_name=r['hmm_name'], bundle_hmm_name=a,
                    model_length=r['model_length'], sequence_cutoff=r['tc_sequence'], domain_cutoff=r['tc_domain'],
                    native_TC=header['TC'], native_GA=header.get('GA', ''), curated_taxonomic_range=r['taxonomic_range'],
                    selection_basis='Verified B-vitamin collection; source activity annotation and specificity retained',
                    local_hmm=relative, direct_download_url=r['source_url'], model_page=r['source_url'],
                    sha256=sha(data), interpretation_notes=rule['notes'])
                mapping.append(source)
            if specific and not rule['context_only']:
                for c in rule['components']:
                    cfg['components'][c]['assay_scope'] = 'targeted'
        partition_libraries(manifest['models'], rows, cfg)
        cfg['description'] = 'Activity-level amino-acid and B-vitamin panel; alternative vitamin routes and unassayed steps are explicit.'
        def extra(vit, route):
            return unique(c for t in coverage if vit in t['vitamins'].split(',') for c in components(t['target']) if c not in route)
        for pid, label, vit, route, note in ROUTES:
            route = route.split(); extras = extra(vit, route)
            cfg['pathways'].append(dict(id=pid, label=label, vitamin=vit,
                scored_components=[c for c in route if cfg['components'][c]['assay_scope'] == 'targeted'],
                route_components=route, extra_components=extras,
                target_genes=unique(rule['target'] for rule in cfg['model_rules'].values() if set(rule['components'])&set(route+extras)),
                notes=note, route_scope='Selected route/phase only. Panel coverage is the fraction of assayed activities; unassayed route steps remain unresolved.'))
        for pid, vit in [('riboflavin', 'B2'), ('biotin', 'B7')]:
            p = next(p for p in cfg['pathways'] if p['id'] == pid); p['vitamin'] = vit
            if pid == 'biotin':
                p['scored_components'] = [c for c in p['route_components'] if cfg['components'][c]['assay_scope'] == 'targeted']
                p['notes'] = 'BioC/BioH-dependent precursor route followed by BioF/A/D/B. BioH is now assayed; alternative precursor enzymes are shown separately and do not become universal required genes.'
            p['extra_components'] = unique(p['extra_components']+extra(vit, p['route_components']))
            p['target_genes'] = unique(p['target_genes']+[r['target'] for r in cfg['model_rules'].values() if set(r['components'])&set(p['route_components']+p['extra_components'])])
        CONFIG.write_text(json.dumps(cfg, indent=2)+'\n')
        manifest['updated_date'] = '2026-12-22'
        (PANEL/'download_manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
        with (PANEL/'gene_model_map.tsv').open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(mapping)
        for source, dest in [('SOURCES.md','B_vitamin_sources.md'), ('pathway_coverage.tsv','B_vitamin_pathway_coverage.tsv'), ('model_manifest.tsv','B_vitamin_model_manifest.tsv')]:
            (PANEL/'provenance'/dest).write_bytes(z.read(base+source).replace(b'\r\n', b'\n'))
    spec = importlib.util.spec_from_file_location('panel_download', PANEL/'download_hmms.py')
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    module.build_libraries(manifest['models'], PANEL)
    (PANEL/'VALIDATION.txt').write_text(f"Integrated panel: {len(manifest['models'])} source HMMs; {3+len(cfg['extra_libraries'])} search libraries.\nNative parameters and thresholds retained; broad models are context-only.\nBzaC retained separately without a fabricated cutoff.\n")
    paths = sorted(p for p in PANEL.rglob('*') if p.is_file() and p.name != 'SHA256SUMS.txt' and '__pycache__' not in p.parts)
    (PANEL/'SHA256SUMS.txt').write_text(''.join(f'{sha(p.read_bytes())}  {p.relative_to(PANEL)}\n' for p in paths))
    print(f"Profiles: {len(manifest['models'])}; pathway/route rows: {len(cfg['pathways'])}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('collection', type=Path, help='Verified Bacterial_B_vitamin_HMMs.zip')
    build(parser.parse_args().collection)
