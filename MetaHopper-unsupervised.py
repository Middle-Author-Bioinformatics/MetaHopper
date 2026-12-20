#!/usr/bin/env python3
"""Unsupervised MetaHopper command-line entry point."""
if __name__ == '__main__':
    from bin._internal.metahopper_runtime import ensure_environment
    ensure_environment()

from bin._internal.metahopper_pipeline import cli

if __name__ == '__main__':
    cli()
