"""Shared immutable FASTA input snapshot for standalone downstream modules."""
from pathlib import Path
import hashlib
import json
import shutil
import fcntl
from bin._internal.metahopper_layout import initialize,bins_directory
from contextlib import contextmanager

from bin._internal.metahopper_layout import run_path
def checksum(path):
    with path.open('rb') as handle:
        h = hashlib.sha256()
        for block in iter(lambda: handle.read(1048576), b''):
            h.update(block)
        return h.hexdigest()

def genomes(directory):
    directory = Path(directory).resolve()
    if not directory.is_dir():
        raise ValueError(f'Not a genome directory: {directory}')
    files = sorted(p for p in directory.iterdir() if p.is_file() and p.suffix.lower() in ('.fa', '.fna', '.fasta'))
    if not files or len({p.stem for p in files}) != len(files):
        raise ValueError('Supply nonempty FASTA files with unique filename stems')
    if any(not p.stat().st_size for p in files):
        raise ValueError('Empty genome FASTA')
    return files

@contextmanager
def standalone(directory, output):
    source, root = Path(directory).resolve(), Path(output).resolve()
    if source == root or root.is_relative_to(source) or source.is_relative_to(root):
        raise ValueError('Input and output directories must be separate')
    files = genomes(source)
    root.mkdir(parents=True, exist_ok=True)
    with (root / '.standalone.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = root / 'standalone_inputs.json'
        expected = {p.stem + '.fasta': checksum(p) for p in files}
        if not manifest.exists():
            if any(p.name != '.standalone.lock' for p in root.iterdir()):
                raise ValueError('Choose a new empty standalone output directory')
            initialize(root)
        bindir = bins_directory(root,'curated')
        if manifest.exists():
            if json.loads(manifest.read_text()) != expected or not bindir.is_dir() or {p.name: checksum(p) for p in bindir.iterdir() if p.is_file()} != expected:
                raise ValueError('Genome inputs changed; choose a new output directory')
        else:
            bindir.mkdir(parents=True)
            for p in files:
                shutil.copyfile(p, bindir / (p.stem + '.fasta'))
            if {p.name: checksum(p) for p in bindir.iterdir()} != expected:
                raise ValueError('Input changed during copying')
            classification = run_path(root, 'final/classification')
            classification.mkdir()
            (classification / 'contig_classification.tsv').write_text('contig\tdomain\tgenus\n')
            manifest.write_text(json.dumps(expected, indent=2) + '\n')
        yield root
