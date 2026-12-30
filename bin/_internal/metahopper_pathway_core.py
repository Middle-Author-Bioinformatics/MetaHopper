"""Project searched HMM evidence onto the core genes shown in each pathway."""
from __future__ import annotations


POSITIVE_STATES = {'detected', 'present', 'pseudogene', 'partial'}
NEGATIVE_STATES = {'not_detected', 'absent', 'candidate_only'}


def _items(value):
    if isinstance(value, str):
        return {item for item in value.split(';') if item}
    return set(value or [])


def build_core_display(data, config=None):
    """Return core definitions/calls without modifying the complete HMM results.

    Only scored components become columns. A fusion profile can contribute to
    each core component it assays, while its alternative target remains outside
    the plot. Missing assessments never become absence calls.
    """
    catalog = {row['accession']: row for row in data.get('model_catalog', [])}
    if not catalog:
        return [], []
    rules = (config or {}).get('model_rules', {})
    contributors = {}
    for accession, model in catalog.items():
        components = set(rules.get(accession, {}).get('components', []))
        components.add(model['target'])
        for component in components:
            contributors.setdefault(component, set()).add(accession)
    if config is None:
        # A saved positive hit retains component links even if its original
        # configuration is unavailable. Do not infer unseen model assignments.
        for hit in data.get('hits', []):
            accession = hit.get('model_accession')
            if accession in catalog:
                for component in _items(hit.get('components')):
                    contributors.setdefault(component, set()).add(accession)

    key = lambda row: (row.get('sample', ''), row['bin_id'])
    bins = [row for row in data.get('bins', [])
            if row.get('status') == 'ok' and row.get('source_state') == 'current']
    evidence = {(key(row), row['component']): row for row in data.get('gene_presence', [])}
    labels = {(row['pathway'], row['component']): row.get('label') or row['component']
              for row in data.get('definitions', [])}
    definitions, calls = [], []
    for pathway in data.get('pathways', []):
        pid = pathway['id']
        for component in dict.fromkeys(pathway.get('scored_components', [])):
            models = contributors.get(component, set())
            if not models:
                continue
            targets = {catalog[accession]['target'] for accession in models}
            definition = dict(pathway=pid, component=component,
                              label=labels.get((pid, component), component), pathways=[pid],
                              model_accessions=sorted(models), assay_scope='targeted')
            column = []
            for row in bins:
                matched, proteins, complete = set(), set(), True
                for target in targets:
                    record = evidence.get((key(row), target))
                    state = (record or {}).get('state')
                    if state not in POSITIVE_STATES | NEGATIVE_STATES:
                        complete = False
                        continue
                    if state in POSITIVE_STATES:
                        qualified = (_items(record.get('model_accessions')) |
                                     _items(record.get('matched_models')) |
                                     _items(record.get('matched_model_accessions')))
                        if not qualified:
                            complete = False
                            continue
                        selected = qualified & models
                        if selected:
                            matched.update(selected)
                            proteins.update(_items(record.get('proteins')))
                if not matched and not complete:
                    # Omit this comparison column if a negative would require
                    # assuming that an absent assessment was a completed search.
                    break
                column.append(dict(definition, **{k: row[k] for k in ('sample', 'symbiont') if k in row},
                                   bin_id=row['bin_id'], state='detected' if matched else 'not_detected',
                                   model_accessions=sorted(matched), matched_models=';'.join(sorted(matched)),
                                   proteins=';'.join(sorted(proteins))))
            else:
                definitions.append(definition)
                calls.extend(column)
    return definitions, calls
