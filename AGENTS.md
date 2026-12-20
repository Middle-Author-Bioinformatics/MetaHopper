# MetaHopper working rules

- Use the simplest solution that fully satisfies the request. Preserve requested functionality.
- Define shared command-line options once. Show supported options in normal help; reject unsupported options explicitly. Do not silently accept or override flags.
- Keep the active pipeline entry points named `MetaHopper-supervised.py` and `MetaHopper-unsupervised.py`. Shared implementation belongs in `helper_scripts/_internal/`; retired entry points belong in `deprecated/`.
