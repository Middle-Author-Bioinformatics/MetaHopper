"""Locate a moved candidate run without changing its recorded identity."""
from pathlib import Path


class CandidatePaths:
    """Rebase internal paths onto the directory explicitly supplied by the user.

    Infer the previous run root from the catalogue's known layout suffix, not
    from a filesystem search or the run folder's name. Prefer this copy even
    when the old copy still exists. Callers retain the original registry and
    verify its signature and the resolved files' recorded checksums.
    """
    def __init__(self,root,registry):
        self.root=Path(root).expanduser().resolve()
        self.registry=registry
        catalogue=Path(registry['catalogue']).expanduser()
        self.original_root=None
        if catalogue.is_absolute():
            if catalogue.is_relative_to(self.root):self.original_root=self.root
            else:
                for tail in ('initial/final/assembly/consolidated_contigs.fasta',
                             'final/assembly/consolidated_contigs.fasta','assembly.fasta'):
                    parts=Path(tail).parts
                    if catalogue.parts[-len(parts):]==parts:
                        self.original_root=Path(*catalogue.parts[:-len(parts)])
                        break

    def resolve(self,value):
        path=Path(value).expanduser()
        if '..' in path.parts:raise ValueError('File points outside its result directory: '+str(path))
        if not path.is_absolute():path=self.root/path
        elif path.is_relative_to(self.root):pass
        elif self.original_root is not None and path.is_relative_to(self.original_root):
            path=self.root/path.relative_to(self.original_root)
        else:raise ValueError('File points outside its result directory: '+str(path))
        path=path.resolve()
        if not path.is_relative_to(self.root):
            raise ValueError('File points outside its result directory: '+str(path))
        return path

    @property
    def catalogue(self):return self.resolve(self.registry['catalogue'])

    @property
    def classification(self):return self.resolve(self.registry['classification'])
