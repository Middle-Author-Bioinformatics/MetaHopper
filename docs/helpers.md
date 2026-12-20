# Downstream analysis tools

## Expand the chosen bins

```bash
python "$HOME/bin/MetaHopper/helper_scripts/metahopper_expand.py" \
  -i /data/project/Sample01 \
  --bins /data/curation/metahopper_saved_bins.tsv \
  -o /data/project/Sample01_expanded \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128
```

A saved curation JSON, report-exported FASTA ZIP, or directory of unchanged
catalogue-contig FASTAs is also accepted by `--bins`. Text inputs resolve sequences
from the verified backend catalogue; older FASTA inputs also undergo exact sequence
checks. Unknown IDs, altered sequences, overlapping ownership and wrong-run files
are rejected. Expansion requires positive prokaryotic evidence for every seed contig, including
prokaryotic Tiara predictions for otherwise unclassified contigs.

Reads are recruited competitively against the **full preliminary assembly**,
with unambiguous mappings assigned separately to each curated seed. The same deterministic, at-most-200× recruited read pool
is used for all three modes. Conservative, normal and bold are alternative
Unicycler candidates; bold is not assumed to be correct or less fragmented.

Each produced FASTA and the original curated seed receive QUAST/CheckM. A replacement
must retain at least 95% of seed sequence (alignment identity at least 95%), remain
within 0.95–1.25× the seed length, and improve contiguity. It must also lose no more
than one percentage point of CheckM completeness or gain more than one percentage
point of contamination. Among passing versions, fewer contigs and higher N50 take
priority, followed by marker scores; conservative wins exact mode ties. Otherwise
the seed is retained. These are safeguards, not proof against chimeric joins.

Taxonomy is inherited from consensus labels of the curated seed, **not newly
verified taxonomy for recruited sequence**. The export baseline, source candidate bins and seed rank are recorded separately;
expanded contigs retain that provenance. Mixed-rank seeds can have unclassified
consensus labels. Bakta follows the existing bacterial-scope and translation-code
checks; skipped bins receive explicit reasons. PathwayGenie searches the chosen
set. An annotation failure stops the helper with a failed status rather than
claiming complete results. `--skip-annotation` explicitly requests only expansion
and quality assessment. `--modes normal` limits expansion to one mode when needed.
Rerun the same command after fixing a failure; completed assembly versions and
quality results are verified and reused, while competitive recruitment and final
coverage/feature generation are repeated. Changed inputs/settings require a new
output directory.

## Export bin or graph FASTAs

`metahopper_export.py` takes a saved-bin TSV plus its matching assembly FASTA to
create a bin FASTA ZIP. For a selected graph path, supply its path TSV and matching
GFA to produce an overlap-checked FASTA. It extracts sequences without rerunning
analysis and refuses incomplete exports or existing output filenames.
See [bin FASTA exports](v2.md#download-saved-bins-as-fastas) and
[graph-path exports](v2.md#select-and-export-a-graph-path).

## Assess and annotate saved bins

`metahopper_assess_annotate.py` runs CheckM, Bakta and PathwayGenie on saved final genus bins from a one-shot run. Use `--checkm-only` for quality assessment alone.

```bash
repo="$HOME/bin/MetaHopper"
config="$HOME/.config/metahopper/config.json"
```

Run the following commands as needed:

```bash
python "$repo/helper_scripts/metahopper_assess_annotate.py" \
  -i Sample01 -c "$config" -t 24
python "$repo/helper_scripts/metahopper_pathways.py" run \
  -i Sample01 -c "$config" --rank genus -t 24 -j 3
python "$repo/helper_scripts/metahopper_report.py" -i Sample01 --bin-set final
```

Postprocessing assesses genus bins with CheckM and runs Bakta/PathwayGenie.
For CheckM at all requested ranks, use the main resume command with `--checkm`.
The report helper rebuilds HTML and ZIP from saved results; it does not fill in
missing analyses. Share the extracted `metahopper_portable.zip` contents for local
inspection, bin FASTA downloads, annotations and graphs. No hosted service is required.

## Bakta annotation

`metahopper_annotate.py` runs or refreshes bacterial gene annotations on saved run bins. See [Bakta](annotation.md).

## Pathway analysis

`metahopper_pathways.py` runs or imports HMM-based pathway searches on saved run bins. See [PathwayGenie](pathways.md).

## Extend the Kraken2 database

`metahopper_kraken_db.py` builds a new database version from reviewed eukaryotic contigs or qualifying contigs from a completed run. See [database extension](host-filtering.md#add-eukaryotic-contigs-for-future-runs).

## Summarize several samples

Put sample output folders under a project directory:

```bash
python "$repo/helper_scripts/metahopper_summary.py" \
  --source /data/project -o /data/project/Summary
python "$repo/helper_scripts/metahopper_gene_content.py" \
  --source /data/project -o /data/project/Gene_content
```

The summary writes sample, bin-quality and pathway TSVs, JSON, a local HTML report
and `metahopper_summary.zip`. It reads saved metrics; missing quality stays empty.
It makes no model/API calls. HMM panel completion and route status are reported
as saved evidence, not proof of metabolic function.

The gene-content tool produces the comparative presence/absence/pseudogene and
HMM matrices, with SVG/PNG/TSV exports. It selects named genera with saved
completeness **>20% in at least one sample** and checks for missing/stale required
analyses before export. See [comparative matrices](gene-content.md).
Use repeated `--run RUN` instead of `--source` on either tool to choose samples
explicitly. Results from incomplete runs are identified by the summary; the
matrix completeness check remains strict.

## Run a collection

The manifest batch helper below targets **MetaHopper-unsupervised.py**. For V2, invoke
MetaHopper-supervised.py once per library with a new output folder, as in [usage](usage.md).

For a short list, a shell loop around the main command is sufficient. For a
reusable list, create a tab-separated manifest (paths relative to that file):

```text
sample	read1	read2	run
Sample01	reads/Sample01_R1.fq.gz	reads/Sample01_R2.fq.gz	results/Sample01
Sample02	reads/Sample02_R1.fq.gz	reads/Sample02_R2.fq.gz	results/Sample02
```

```bash
python "$repo/helper_scripts/metahopper_batch.py" \
  --manifest samples.tsv --task run --log-dir batch_logs --plan -- \
  -c "$config" -t 24 --memory 128 --checkm --annotate bakta --pathways pathwaygenie
```

Inspect the printed commands, then remove `--plan` to execute. Jobs run
sequentially with per-sample logs and `batch_status.json`. A failed sample stops
the batch; `--keep-going` continues but still exits nonzero if any sample fails.
Optional manifest columns are `assembly`, `assembly_graph` and `host`.
For saved runs, only `sample` and `run` columns are required:

```bash
python "$repo/helper_scripts/metahopper_batch.py" \
  --manifest runs.tsv --task resume --log-dir batch_logs -- --checkm
python "$repo/helper_scripts/metahopper_batch.py" \
  --manifest runs.tsv --task report --log-dir report_logs
```

`--task postprocess` is also available. The batch helper adds no analysis flags
by default; in particular, request `--checkm` explicitly. It does not publish results.

## Why original and reassembled contigs appear together

The final assembly uses accepted reassemblies for eligible source bins, and
retains original contigs for bins whose reassembly was rejected, skipped or not
attempted. Seeing both prefixes across the plot is expected. It should not show
both versions of the same source bin. Audit saved provenance with:

```bash
python "$repo/helper_scripts/metahopper_provenance.py" -i Sample01
```

A mixed-source warning is a reason to inspect that run's source records and
reassembly outcomes; never remove all original contigs just because of their prefix.

The plot's colour choices focus on bins, taxonomy and source. Marker size can use
length, GC, coverage or coding density, with linear, root, square, cube and log
scales, or uniform points. These controls change appearance, not membership.
