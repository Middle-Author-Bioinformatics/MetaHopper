#!/usr/bin/env python3
"""Compatibility entry point; use MetaHopper-unsupervised.py."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from helper_scripts._internal.metahopper_pipeline import cli

if __name__ == '__main__':
    print('Deprecated entry point: use MetaHopper-unsupervised.py.', file=sys.stderr)
    cli()
