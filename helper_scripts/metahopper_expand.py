#!/usr/bin/env python3
"""Expand an exported V2 bin set, evaluate versions, then annotate selected FASTAs."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from helper_scripts._internal.metahopper_v2_expand import cli

if __name__ == '__main__':
    cli()
