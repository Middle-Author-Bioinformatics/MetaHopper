#!/usr/bin/env python3
"""Unsupervised MetaHopper command-line entry point."""
import runpy
from pathlib import Path

if __name__ == '__main__':
    runpy.run_path(str(Path(__file__).with_name('MetaHopper.py')), run_name='__main__')
