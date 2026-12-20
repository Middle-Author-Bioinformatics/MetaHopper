#!/usr/bin/env python3
if __name__ == '__main__':
    from helper_scripts._internal.metahopper_runtime import ensure_environment
    ensure_environment()

from helper_scripts._internal.metahopper_v2 import cli

if __name__ == '__main__':
    cli()
