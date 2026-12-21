#!/usr/bin/env python3
"""Retired standalone Bakta command; annotation now runs through PathwayGenie."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from bin.metahopper_annotate import main
if __name__ == "__main__":
    main()
