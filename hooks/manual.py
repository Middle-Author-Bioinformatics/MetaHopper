"""Publish the PDF's five Markdown chapters on the web without copying sources."""
from pathlib import Path

from mkdocs.structure.files import File


def on_files(files, config):
    manual = Path(config.config_file_path).resolve().parent / 'manual'
    for chapter in ('index', 'reads', 'analysis', 'downstream', 'results'):
        files.append(File.generated(config, f'manual/{chapter}.md',
                                    abs_src_path=str(manual / f'{chapter}.md')))
    return files
