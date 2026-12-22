#!/usr/bin/env python3
"""Build a phylogenomic tree from supplied genomes with GToTree 2."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bin.metahopper_phylogeny import main
if __name__ == '__main__':
    raise SystemExit(main())
