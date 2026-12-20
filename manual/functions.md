# Annotation and pathways

## Bakta annotation

Bakta targets bacterial genomes and plasmids. This module processes bacterial bins
at one rank, skips literal Unclassified and domain-only catch-all bins, and skips
bins with conflicting or non-bacterial domain calls. Unresolved contigs may remain
within a bacterial taxonomic group; inspect the recorded bacterial fraction and
bin composition before interpreting functions as one organism's capabilities.

Add the standard prepared Bakta database to your existing configuration:

```json
{
  "bakta_db": "/data/databases/bakta/db",
  "bakta_args": ["--skip-plot"]
}
```

These are additions to the complete existing JSON object. They do not replace
`diamond_db`, `taxdump` or your other settings. To invoke Bakta in a separate
conda environment, merge this entry into `tools`:

```json
"bakta": ["conda", "run", "--no-capture-output", "-n", "bakta_env", "bakta"]
```

## Annotate an existing run

```bash
python /path/to/MetaHopper/helper_scripts/metahopper_annotate.py \
  -i /data/project/Sample01 -c /path/to/config.json \
  --rank genus --bin-set final -t 24
```

This requires only Bakta and its prepared database, not a repeat of the upstream
analysis. It also refreshes the HTML report. `--bins Sodalis,Symbiopectobacterium`
limits the requested bins; valid existing annotations of other bins are retained.
Changed unselected inputs are labelled stale. `--force` reannotates requested
bins regardless of the successful cache. A six-hour per-bin timeout is the
default; `--timeout-h 0` disables it.

## Annotate during a new analysis

```bash
python MetaHopper-unsupervised.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c config.json -o sample_metahopper -t 24 --memory 128 \
  --annotate bakta --annotation-rank genus
```

Only one rank is annotated, avoiding duplicate annotation across nested taxonomic
partitions. Bins run sequentially using the requested threads. A failed bin is
recorded and later bins continue. The standalone command exits nonzero if a
requested annotation fails; the main pipeline records annotation warnings.

Bakta uses metagenome CDS prediction by default (`--meta`), preserves contig
headers, and does not mark all contigs complete or circular. Use standalone
`--mode single` or main `--annotation-mode single` for single-genome training.
The default translation table is 11, including for Vidania. Nasuia, Zinderia and
Spiroplasma labels provide code-4 hints. Conflicting code hints require explicit metadata.
Verify code choices for your genomes; taxon hints do not prove the genetic code.

For per-bin overrides, add `"annotation_metadata": "annotation_metadata.tsv"`
to the config. Relative database and metadata paths resolve from that config.

```tsv
rank	bin	translation_table
genus	Spiroplasma	4
genus	Sodalis	11
```

Create this as a tab-delimited file.
The bin value is the filename stem, without `.fasta`. An optional `domain`
column can explicitly establish a bin as `Bacteria` when its taxonomy is unresolved.
Codes 4, 11 and 25 are supported. The standalone `--translation-table` or main
`--annotation-translation-table` sets the general default. Managed parameters
cannot be replaced through `bakta_args`; other Bakta options can be supplied as
an array. The standard Bakta database is required now; additional specialist
databases are not required by this integration.

## Outputs and later modules

For final bins, outputs are under `final/annotation/<rank>/`:

| Output | Contents |
| --- | --- |
| `summary.tsv` | Per-bin status, reason, genetic code, sequence size and feature counts |
| `annotation_manifest.json` | Tool/database identity, bin results and module status |
| `<bin>/bakta/annotation.*` | Raw Bakta GenBank, GFF3, proteins, feature DNA, JSON, TSV and other outputs |
| `<bin>/features.tsv` | Normalized contig/locus IDs, feature type, 1-based inclusive coordinates, strand, gene, product and db cross-references |
| `<bin>/result.json` | Input/configuration fingerprint and completed/failed/skipped state |
| `<bin>/modules.json` | Per-bin entry points and status for downstream modules |

The report's **Annotation** tab summarizes actual completed results and links to
files when the full run folder is available. Download links will not work if
only the HTML has been uploaded to a report hosting service.

The cache considers input bytes, Bakta version, command prefix, database version
metadata, selected code, mode and extra options. Database content is not hashed
in full; use standalone `--force` (or main-pipeline `--force-overwrite`) if a database was changed in place without updating its
version metadata. Previous successful outputs remain available until a new
annotation completes, while a failed rerun is marked failed rather than current.

Bakta alone does not run PathwayGenie, BGC detection or a dedicated virulence
screen. Unrun modules remain `not_run`, with no fabricated zero counts.
[PathwayGenie](https://metahopper.readthedocs.io/en/latest/pathways/) is available as a separate optional analysis. Future modules can consume the same
`.faa`, `.gbff`, coordinates and locus IDs through `modules.json`. Bakta's own
expert annotations are retained in its raw output; they are separate from a
future dedicated screening workflow.

## PathwayGenie

PathwayGenie is bundled under `pathwaygenie/`, including its 114-profile source
collection, model provenance, pathway rules and HMM libraries. It calls ORFs with
Prodigal and searches with HMMER independently of Bakta. No separate checkout or
HMM download is needed. The base environment supplies the required executables.

## Run on a new or existing analysis

Add `--pathways pathwaygenie --pathway-rank genus --pathway-jobs 3` to the main
pipeline, or run on saved final bins:

```bash
python helper_scripts/metahopper_pathways.py check
python helper_scripts/metahopper_pathways.py run \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final -t 24 -j 3
python helper_scripts/metahopper_report.py -i /data/project/Sample01 --pathways-rank genus
```

With 24 worker threads and three concurrent bins, each HMMER job receives eight
worker CPUs. Prodigal is single-threaded; minor coordinator overhead is extra.
The wrapper writes `final/pathways/genus/`. Repeating the command reuses compatible
ORF and search outputs. To import an existing extracted output directory, see
`python helper_scripts/metahopper_pathways.py import --help` and specify `--results-dir`.

## Read the results

| File | Interpretation |
| --- | --- |
| `pathway_heatmap.csv` | Percent of configured **scored components** supported, not percent functional activity or abundance |
| `pathway_status.csv` | Target-panel complete/partial/no detection/bin failed |
| `route_status.csv` | Evidence for the selected conventional reaction set, including missing/unmeasured steps |
| `pathway_summary.long.csv` | Numerators, denominators, missing components and interpretation notes |
| `accepted_hits.csv`, `review_hits.csv` | Accepted support and candidates/fragments/ambiguities needing review |
| `component_evidence.long.csv`, `component_definitions.csv` | Trace from each configured component to proteins and assay scope |
| `neighborhoods.csv`, `operon_candidates.csv` | Same-contig context and matches to reference patterns |
| `bin_qc.csv`, `run_manifest.json`, `config_used.json` | Per-bin success, provenance, software, hashes and configuration |

A score of 100 means the scored target panel has support; unmeasured reactions
may still prevent a complete route. Failed bins are `NA`, not all-zero rows.
No accepted hit differs from an unassayed component or a fusion-only assay with
no fusion hit. Neighborhoods do not bridge contigs or prove transcription.

The report's **Annotation → Pathways** view includes summary coverage, panel
genes, accepted/missing/review evidence, protein details and filtered TSV exports.
Stale or failed bins do not supply negative biological calls. Regenerating a
report reads saved results; it does not launch HMM searches.

## Assay details

The module applies model-specific curated score cutoffs and coverage rules;
it does not use one universal E-value to assign every function. Bin-wide evidence
and local neighborhood/operon heuristics are separate results. The panel covers
selected conventional biosynthetic reactions, not every alternative route.
For fast-evolving reduced symbionts, missed ORFs and divergent homologs need
additional investigation.

Read the [full bundled PathwayGenie manual](https://github.com/Middle-Author-Bioinformatics/MetaHopper/blob/main/pathwaygenie/README.md)
for model cutoffs, fusion handling, pathway definitions, unassayed steps,
reference operons, configuration changes, cache rules and source attribution.
Changing the HMM library or gene-calling settings can require new external
searches; changing post-search rules can reuse raw searches. Preserve raw outputs.
