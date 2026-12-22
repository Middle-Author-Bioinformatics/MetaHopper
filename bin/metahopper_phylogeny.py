#!/usr/bin/env python3
"""Build a phylogenomic tree from genome FASTAs with GToTree 2."""
from __future__ import annotations
import argparse
import glob
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

SUFFIXES = ('.fasta', '.fna', '.fa')


def genome_inputs(folder):
    folder = folder.expanduser().resolve()
    if not folder.is_dir():
        raise ValueError('Genome FASTA folder not found: ' + str(folder))
    genomes, suffixes, names = [], set(), set()
    for path in sorted(folder.iterdir()):
        if not path.is_file():
            continue
        name = path.name[:-3] if path.name.lower().endswith('.gz') else path.name
        suffix = next((s for s in SUFFIXES if name.lower().endswith(s)), None)
        if not suffix:
            continue
        stem = name[:-len(suffix)]
        if not stem or stem in names:
            raise ValueError('Use distinct genome filenames (ignoring FASTA/gzip extensions): ' + path.name)
        if not path.stat().st_size:
            raise ValueError('Empty genome FASTA: ' + str(path))
        names.add(stem)
        genomes.append(path)
        suffixes.add(path.name[len(stem):])
    if len(genomes) < 2:
        raise ValueError('Provide at least two genome FASTAs (.fa, .fna or .fasta, optionally .gz). '
                         'Put your bins and reference genomes in the same folder.')
    # GToTree 2 expands quoted patterns itself, avoiding command-line size limits
    # and temporary lists that could change the fingerprint on resume.
    patterns = [glob.escape(str(folder)) + '/*' + s for s in sorted(suffixes)]
    return folder, genomes, patterns


def tool_prefix(config=None):
    settings = json.loads(config.expanduser().read_text()) if config else {}
    if not isinstance(settings, dict) or not isinstance(settings.get('tools', {}), dict):
        raise ValueError('Config must be a JSON object; tools must be an object containing executable prefix arrays')
    prefix = settings.get('tools', {}).get('gtotree', ['gtotree'])
    if not isinstance(prefix, list) or not prefix or not all(isinstance(s, str) and s for s in prefix):
        raise ValueError('tools.gtotree must be an executable prefix array, for example '
                         '["conda", "run", "--no-capture-output", "-p", "/path/to/mh-gtotree", "gtotree"]')
    if not shutil.which(prefix[0]):
        raise ValueError('GToTree launcher not found: ' + prefix[0] +
                         '. Activate your GToTree 2 environment, or supply -c CONFIG with tools.gtotree.')
    probe = subprocess.run(prefix + ['--version'], text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=60)
    match = re.search(r'\bGToTree\s+v?(\d+)\.', probe.stdout or '', re.I)
    if probe.returncode or not match or int(match.group(1)) < 2:
        raise ValueError('This helper requires GToTree 2 (executable: gtotree). '
                         'Check tools.gtotree / your active environment.\n' + (probe.stdout or '')[-1500:])
    return prefix


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
        epilog='Place your bins and reference genomes in the same input folder. '
               'Only supplied genomes are included; filenames provide the genome labels.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-i', '--input', required=True, type=Path, help='Folder of nucleotide genome FASTAs and references')
    parser.add_argument('-o', '--out', required=True, type=Path, help='GToTree output directory')
    parser.add_argument('-t', '--threads', type=int, default=16, help='Total CPU budget')
    parser.add_argument('-H', '--hmm-set', default='Bacteria', help='GToTree marker-set name or custom HMM file')
    parser.add_argument('-c', '--config', type=Path, help='Optional MetaHopper config containing tools.gtotree')
    parser.add_argument('--resume', action='store_true', help='Continue this GToTree output using its saved checkpoints')
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error('--threads must be positive')
    try:
        folder, genomes, patterns = genome_inputs(args.input)
        out = args.out.expanduser().resolve()
        if out == folder or folder.is_relative_to(out):
            raise ValueError('Choose an output directory that does not contain your input genome folder')
        if out.exists() and not out.is_dir():
            raise ValueError('Output is not a directory: ' + str(out))
        if out.is_dir() and any(out.iterdir()) and not args.resume:
            raise ValueError('Output already contains files; use --resume to continue: ' + str(out))
        prefix = tool_prefix(args.config)
        hmm = Path(args.hmm_set).expanduser()
        hmm_set = str(hmm.resolve()) if hmm.is_file() else args.hmm_set
        command = prefix + ['-f', *patterns, '-H', hmm_set, '-j', str(args.threads), '-M', '1', '-o', str(out)]
        if args.resume:
            command.append('-R')
        print(f'GToTree: {len(genomes)} supplied genomes; marker set {hmm_set}.', flush=True)
        completed = subprocess.run(command)
        if completed.returncode:
            print('ERROR: GToTree failed; see its output above and ' + str(out / 'gtotree-runlog.txt'), file=sys.stderr)
            return completed.returncode if completed.returncode > 0 else 128 - completed.returncode
        tree = out / (out.name + '.tre')
        if not tree.is_file() or not tree.stat().st_size:
            raise ValueError('GToTree finished without a tree; check ' + str(out / 'gtotree-runlog.txt'))
        print('Tree: ' + str(tree))
        print('Alignment: ' + str(out / 'aligned-SCGs.faa'))
        print('Genome statistics: ' + str(out / 'genomes-summary-info.tsv'))
        return 0
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        parser.exit(1, 'ERROR: ' + str(error) + '\n')


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        raise SystemExit(130)
