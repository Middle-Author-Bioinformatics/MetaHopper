# MetaHopper working rules

- Use the simplest solution that fully satisfies the request. Preserve requested functionality.
- Define shared command-line options once. Show supported options in normal help; reject unsupported options explicitly. Do not silently accept or override flags.
- Keep the single active pipeline entry point named `MetaHopper.py`; its default is candidate-bin curation. Shared implementation belongs in `bin/_internal/`; retired entry points belong in `deprecated/`.
