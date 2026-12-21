# Retired entry points

Use `MetaHopper.py` in the repository root to generate candidate bins and stop
for manual review. The public downstream commands are in `helper_scripts/`:

- `metahopper_export.py`: recover saved bin or graph-path sequences.
- `metahopper_expand.py`: expand selected bins and assess their quality.
- `metahopper_annotate.py`: run Bakta and PathwayGenie.
- `metahopper_summary.py`: compare pathway results across samples.

The former `metahopper_pathways.py` name is retained here and forwards to the
annotation implementation. The retired Bakta-only `metahopper_annotate.py` is
distinct from the public combined annotation command. Shared pipeline code and
the parser are in `bin/_internal/`.
