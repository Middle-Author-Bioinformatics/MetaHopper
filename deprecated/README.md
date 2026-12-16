# Retired entry points

Use the two active commands in the repository root:

- `MetaHopper-supervised.py`: generate candidate bins and stop for manual review.
- `MetaHopper-unsupervised.py`: run automatic targeted reassembly and optional downstream analysis.

The scripts here forward old invocations to those same implementations and print a
deprecation notice. They do not contain separate pipeline versions. The shared
engine and parser are in `helper_script/_internal/metahopper_pipeline.py`.
