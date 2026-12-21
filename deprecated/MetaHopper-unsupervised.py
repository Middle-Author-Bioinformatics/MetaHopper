#!/usr/bin/env python3
"""Retired command; the default workflow is now MetaHopper.py."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from bin._internal.metahopper_curation import cli
if __name__ == '__main__':
    print('This command is retired. Use MetaHopper.py.',file=sys.stderr)
    cli()
