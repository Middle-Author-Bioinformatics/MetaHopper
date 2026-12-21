#!/usr/bin/env python3
if __name__ == '__main__':
    from bin._internal.metahopper_runtime import ensure_environment
    ensure_environment()
from bin._internal.metahopper_curation import cli
if __name__ == '__main__':
    cli()
