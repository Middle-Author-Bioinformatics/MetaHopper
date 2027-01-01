#!/usr/bin/env python3
"""Collect the preferred original or expanded version of each curated bin."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bin._internal.metahopper_best_bins import main

if __name__ == '__main__':
    raise SystemExit(main())
