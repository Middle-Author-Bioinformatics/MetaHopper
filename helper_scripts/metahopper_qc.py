#!/usr/bin/env python3
"""CheckM and QUAST on a standalone genome folder."""
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from helper_scripts._internal.metahopper_standalone import standalone
from helper_scripts._internal.metahopper_v2_quality import assess

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bins-dir', required=True, type=Path)
    p.add_argument('-o', '--out', required=True, type=Path)
    p.add_argument('-c', '--config', required=True, type=Path)
    p.add_argument('-t', '--threads', type=int, default=16)
    p.add_argument('--memory', type=int, default=64)
    a = p.parse_args()
    if a.threads < 1 or a.memory < 1:
        p.error('Positive threads and memory required')
    try:
        with standalone(a.bins_dir, a.out) as root:
            bins = [dict(id=f.stem, fasta=f) for f in sorted((root / 'final/bins/curated').glob('*.fasta'))]
            assess(bins, root / 'quality', json.loads(a.config.read_text()), a.threads, a.memory)
            print(root / 'quality/quality.tsv')
    except (ValueError, OSError, RuntimeError) as exc:
        p.exit(1, f'ERROR: {exc}\n')

if __name__ == '__main__':
    main()
