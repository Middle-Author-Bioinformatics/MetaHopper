# Server use and local reports

Run MetaHopper on your analysis server as described in [Running an analysis](usage.md).
Curation runs create a standalone HTML; one-shot runs also create a portable ZIP.
For standalone tools and local batches, start with the
[helpers guide](helpers.md). Secondary candidate MAG versions are
covered in [MetaBAT2, COMEbin and TaxVAMB](secondary-binning.md).

## Refresh a local report

To use the current two-tab **Bins / BinaRena** viewer with an existing
unsupervised run, rebuild from its saved final bins:

```bash
conda activate metahopper-lean
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_report.py" \
  -i /data/project/Sample01 --bin-set final --view curation \
  -o /data/project/reports/Sample01.html
```

This uses the same viewer as supervised runs, including live selected sequence
length, saved bins, fullscreen, local FASTA ZIP exports and graph-path exports.
It reads the saved matching assembly, feature table and bin FASTAs; it does not
run read QC, assembly, binning, CheckM or annotation. Only existing taxonomic
bin sets appear. To generate additional MetaBAT2/COMEbin/TaxVAMB candidates,
use the separate supervised [reuse workflow](v2.md#reuse-a-completed-v1-run).
Saved CheckM scores are labelled as saved summaries, not newly measured scores.
Use `--bin-set preliminary` to review the original bins instead.

`-o` writes exactly the requested file; without it the output is
`Sample01/metahopper_report.html`. Refreshing that file does not update a
previously copied `reports/Sample01.html` automatically. The curation HTML is
standalone and does not create a portable ZIP. Exported TSVs work with
`metahopper_export.py` and the matching assembly; targeted expansion requires
a supervised run and its candidate registry.

For a completed curation run, refresh only the standalone HTML:

```bash
python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" --refresh-report /data/project/Sample01
```

The shared report helper also detects supervised runs with `v2_run.json` and
refreshes their verified candidate catalogue, preserving curation identities.

For a one-shot run's three-tab **Bins / BinaRena / Annotation** report, rebuild
the HTML and ZIP from saved results:

```bash
conda activate metahopper-lean
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_report.py" -i /data/project/Sample01 --view analysis
```

This uses saved results and does not rerun assembly, classification, CheckM,
Bakta or PathwayGenie. To include new analysis results, run the relevant module
first, then refresh the report.

## Share the ZIP

Copy `/data/project/Sample01/metahopper_portable.zip` to your project’s shared
folder. Recipients extract the entire archive, keep the folder structure intact
and open `metahopper_report.html` in a browser. See [portable sharing](sharing.md)
for graph and sequence exports.

## Add analysis to saved final bins

Annotate selected current bacterial bins:

```bash
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_annotate.py" \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final --bins YOUR_BIN_STEM -t 24
```

Run/reuse pathways separately:

```bash
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_pathways.py" run \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final -t 24 -j 3
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_report.py" -i /data/project/Sample01
```

For **CheckM only** across completed final genus bins:

```bash
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_postprocess.py" \
  --source /data/project -c /data/config/metahopper.json \
  --checkm-only --skip-report -t 24 --memory 64
```

Use `-i /data/project/Sample01` instead of `--source` for one run, or repeat
`--sample NAME` with `--source`. CheckM checkpoints are reused. This mode leaves
assembly, NR, mapping and final bin FASTAs intact and does not run annotation or
pathways. It writes `postprocess_status.json` and `postprocess.log`.

Omitting `--checkm-only` runs the postprocessor's CheckM, Bakta and PathwayGenie
workflow on existing final genus bins, with all three tools configured. Use
`--skip-report` if you plan to refresh the HTML and ZIP separately.
A report refresh alone never supplies missing analysis results.

## Retention

Keep the complete run (FASTA, provenance, classification, bins, source graphs,
annotation/pathway output, status records and logs), its site configuration and
software/database versions. Retain input reads and reference data according to
your project policy. Keep the original run to support resume and reanalysis.
Deleted intermediates/logs cannot always be reconstructed from HTML.
