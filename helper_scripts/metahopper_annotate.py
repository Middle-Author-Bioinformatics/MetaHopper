#!/usr/bin/env python3
"""Annotate genome bins with Bakta and profile amino-acid and B-vitamin pathways."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from bin.metahopper_pathways import main
if __name__ == "__main__":
    raise SystemExit(main())
