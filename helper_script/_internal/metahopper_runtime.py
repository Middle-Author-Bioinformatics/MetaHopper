"""Start the public pipeline commands in their existing Conda environment."""
import os
from pathlib import Path
import shutil
import sys


ENVIRONMENT = 'metahopper-lean'
ATTEMPTED = '_METAHOPPER_CONDA_ATTEMPTED'


def ensure_environment():
    # Help/version remain available without requiring an installed Conda environment.
    if not sys.argv[1:] or any(arg in ('-h', '--help', '--help_all', '--help-all', '--version') for arg in sys.argv[1:]):
        return
    prefix = os.environ.get('CONDA_PREFIX')
    active = os.environ.get('CONDA_DEFAULT_ENV', '')
    if prefix and (active == ENVIRONMENT or Path(prefix).name == ENVIRONMENT) and Path(sys.prefix).resolve() == Path(prefix).resolve():
        return
    if os.environ.get(ATTEMPTED):
        raise SystemExit('ERROR: Conda did not start Python in metahopper-lean; check that environment before retrying.')
    conda = shutil.which(os.environ.get('CONDA_EXE', 'conda')) or shutil.which('conda')
    if not conda:
        raise SystemExit('ERROR: Conda not found. Put conda on PATH or activate metahopper-lean before running MetaHopper.')
    environment = dict(os.environ, **{ATTEMPTED: '1'})
    command = [conda, 'run', '--no-capture-output', '-n', ENVIRONMENT,
               'python', str(Path(sys.argv[0]).resolve()), *sys.argv[1:]]
    print('Starting MetaHopper in the metahopper-lean Conda environment.', file=sys.stderr, flush=True)
    try:
        os.execvpe(conda, command, environment)
    except OSError as error:
        raise SystemExit('ERROR: Could not start metahopper-lean: ' + str(error)) from None
