# Annotation and pathways

## Bakta annotation

Bakta targets bacterial genomes and plasmids. Supply a folder containing one
FASTA file per bacterial genome. Select the bins before running annotation;
the helper processes all supplied FASTAs. An explicit non-bacterial `domain` in
annotation metadata causes that bin to be skipped.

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

## Annotate a folder of genomes

```bash
python helper_scripts/metahopper_annotate.py \
  -i /data/project/Sample01/bins/curated -o /data/pathways/Sample01 \
  -c /path/to/config.json -t 24 -j 3
```

This runs Bakta followed by bundled PathwayGenie on every supplied genome. It
writes a separate pathway report and preserves the main dashboard. PathwayGenie
uses the active Python environment and bundled HMMs and rules automatically.
The only analysis options are `-i`, `-o`, `-c`, `-t` and `-j`.

The main pipeline stops for curation. Run annotation after exporting or expanding
the chosen bins. Repeat the same command to continue after a failure; valid
completed results are reused. Choose a new output folder to start a fresh analysis.

Bakta uses metagenome CDS prediction by default (`--meta`), preserves contig
headers, and does not mark all contigs complete or circular.
The default translation table is 11, including for Vidania. Nasuia, Zinderia and
Spiroplasma labels provide code-4 hints. Conflicting code hints require explicit metadata.
Verify code choices for your genomes; taxon hints do not prove the genetic code.

For per-bin overrides, add `"annotation_metadata": "annotation_metadata.tsv"`
to the config. Relative database and metadata paths resolve from that config.

```tsv
rank	bin	translation_table
curated	Spiroplasma	4
curated	Sodalis	11
```

Create this as a tab-delimited file.
The bin value is the input filename stem. The helper uses the internal partition
name `curated`; use that value in `rank`, or leave `rank` blank. An optional
`domain` column can override the assumption that supplied genomes are bacterial.
Codes 4, 11 and 25 are supported; the general default is 11. Managed parameters
cannot be replaced through `bakta_args`; other Bakta options can be supplied as
an array. The standard Bakta database is required now; additional specialist
databases are not required by this integration.

## Outputs and later modules

Bakta outputs are under `OUT/annotation/curated/`:

| Output | Contents |
| --- | --- |
| `summary.tsv` | Per-bin status, reason, genetic code, sequence size and feature counts |
| `annotation_manifest.json` | Tool/database identity, bin results and module status |
| `<bin>/bakta/annotation.*` | Raw Bakta GenBank, GFF3, proteins, feature DNA, JSON, TSV and other outputs |
| `<bin>/features.tsv` | Normalized contig/locus IDs, feature type, 1-based inclusive coordinates, strand, gene, product and db cross-references |
| `<bin>/result.json` | Input/configuration fingerprint and completed/failed/skipped state |
| `<bin>/modules.json` | Per-bin entry points and status for downstream modules |

The helper writes a separate HTML pathway report. Raw Bakta outputs and
normalized features remain under `OUT/annotation/curated/`. See
[pathway analysis](https://metahopper.readthedocs.io/en/latest/pathways/) for the
heatmap, pseudogene states and evidence downloads.

The cache considers input bytes, Bakta version, command prefix, database version
metadata, selected code, mode and extra options. Database content is not hashed
in full; choose a new output folder if a database was changed in place without
updating its version metadata. Previous successful outputs remain available until a new
annotation completes, while a failed rerun is marked failed rather than current.

The annotation helper runs both Bakta and PathwayGenie. Dedicated BGC and
virulence screens are separate analyses. Unrun modules remain `not_run`.
[PathwayGenie](https://metahopper.readthedocs.io/en/latest/pathways/) provides the HMM pathway evidence. Future modules can consume the same
`.faa`, `.gbff`, coordinates and locus IDs through `modules.json`. Bakta's own
expert annotations are retained in its raw output; they are separate from a
future dedicated screening workflow.

## PathwayGenie

PathwayGenie is bundled under `pathwaygenie/`, including its 114-profile source
collection, model provenance, pathway rules and HMM libraries. It searches Bakta proteins with HMMER and uses GenBank CDS coordinates and pseudogene flags. No separate checkout or
HMM download is needed. The base environment supplies the required executables.

## Run on a folder of genomes

```bash
python helper_scripts/metahopper_annotate.py \
  -i /data/project/Sample01/bins/curated -o /data/pathways/Sample01 \
  -c /data/config/metahopper.json -t 24 -j 3
```

With 24 worker threads and three concurrent bins, each HMMER job receives eight
worker CPUs. PathwayGenie runs in the active Python environment and uses the
bundled HMMs and rules. Existing JSON PathwayGenie overrides are ignored.
Bakta still uses its configured launcher and database. Dependencies are checked
automatically before annotation.

The report is `/data/pathways/Sample01/Sample01.html`, and the detailed pathway
outputs are under `pathways/curated/` within that output folder. Repeat the same
command to continue an interrupted analysis using compatible completed results.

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

The standalone pathway report includes summary coverage, panel genes,
accepted/missing/review evidence, protein details and filtered TSV exports.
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
