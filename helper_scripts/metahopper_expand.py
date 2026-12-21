#!/usr/bin/env python3
"""Expand each bin once with Unicycler, measure quality, and write an interactive report."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bin._internal.metahopper_v2_expand import cli

if __name__ == '__main__':
    cli()
