"""Current run layout, with read compatibility for earlier curation runs."""
import json
from pathlib import Path


def state_path(root):
    root=Path(root)
    return root/'v2_run.json' if (root/'v2_run.json').is_file() else root/'run.json'


def state(root):
    return json.loads(state_path(root).read_text())


def is_curation(root):
    root=Path(root)
    if (root/'v2_run.json').is_file(): return True
    try: return state(root).get('workflow')=='curation'
    except (OSError,ValueError): return False


def analysis_root(root):
    root=Path(root)
    return root/'initial' if (root/'v2_run.json').is_file() else root


def binning_work(root):
    root=Path(root)
    return root/'work/binning' if not (root/'v2_run.json').is_file() else root/'binning'


def bins_directory(root,rank='genus',stage='final'):
    root=Path(root)
    try:
        record=state(root)
        flat=record.get('workflow')=='curation'
    except (OSError,ValueError):flat=False
    expansion=root/'expansion_run.json'
    if expansion.is_file():flat=flat or json.loads(expansion.read_text()).get('flat_layout',False)
    if flat:
        return root/'bins'/('curated' if rank=='curated' else 'spraynpray/'+rank)
    return (root/'final' if stage=='final' else root)/'bins'/rank
