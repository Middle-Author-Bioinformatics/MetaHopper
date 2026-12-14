# Downstream genome analysis

Run the helper commands from the shared MetaHopper `helper_script` directory. Use absolute paths for sample data and configuration.


## Standalone genome folders

Quality assessment, bacterial annotation and pathway analysis accept the same
`--bins-dir`, `-o`, `-c` and `-t` options. Supply one uncompressed FASTA
per genome (.fa, .fna or .fasta), with unique filename stems. The output
directory stores a checksum-verified snapshot of the input genomes. Use the
same output directory for successive modules on unchanged inputs.

```bash
python metahopper_qc.py --bins-dir genomes -o analysis -c config.json -t 24 --memory 128
python metahopper_annotate.py --bins-dir genomes -o analysis -c config.json -t 24 --assume-bacterial
python metahopper_pathways.py run --bins-dir genomes -o analysis -c config.json -t 24 -j 1
```

Only use the bacterial annotation option for genomes known to be bacterial.
It does not infer taxonomy. Quality results are in `analysis/quality/quality.tsv`;
annotation and pathway results are in `analysis/final/annotation/curated/`
and `analysis/final/pathways/curated/`. Standalone modules do not require
FASTQ reads or a completed MetaHopper run. Expansion still requires the
original supervised run and matching curated contigs.


## Convert exported TSVs to genome FASTAs

For saved bin assignments, use the matching assembly catalogue:

```bash
python metahopper_export.py \
  --bins /data/curation/saved_bins.tsv \
  --assembly /data/project/Sample01/initial/final/assembly/consolidated_contigs.fasta \
  -o /data/curation/bins.zip
unzip /data/curation/bins.zip -d /data/curation/bins
```

For an ordered graph path, use the matching GFA:

```bash
python metahopper_export.py \
  --path /data/curation/graph_path.tsv \
  --gfa /data/project/Sample01/initial/megahit/assembly.gfa \
  -o /data/curation/graph_path.fasta
```

Supply the matching assembly with `--assembly` if graph segments lack sequences. Exports validate sequence identities and graph overlaps. Keep the original TSVs.

## Expand the chosen bins

```bash
python metahopper_expand.py \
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


## Quality assessment

Expansion includes QUAST and CheckM. For an existing unsupervised run, assess saved final genus bins without assembly or read mapping:

```bash
python metahopper_assess_annotate.py \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  -t 24 --checkm-only
```

For a standalone folder of exported FASTAs, use CheckM directly in the prepared environment:

```bash
conda activate checkm_env
checkm lineage_wf -x fasta -t 24 /data/curation/bins /data/curation/checkm
```

Compare completeness, contamination, genome length, contig count and N50. Reduced symbionts may lack lineage markers; marker estimates alone do not establish genome quality.

## Combined quality and functional analysis

`metahopper_assess_annotate.py` runs CheckM, Bakta and PathwayGenie on saved final genus bins from an unsupervised run. It does not accept arbitrary genome folders. Omit `--checkm-only` to run all three.

```bash
python metahopper_assess_annotate.py \
  -i /data/project/Sample01 -c /data/config/metahopper.json -t 24
```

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

### Annotate an existing run

```bash
python metahopper_annotate.py \
  -i /data/project/Sample01 -c /path/to/config.json \
  --rank genus --bin-set final -t 24
```

This requires only Bakta and its prepared database, not a repeat of the upstream
analysis. It also refreshes the HTML report. `--bins Sodalis,Symbiopectobacterium`
limits the requested bins; valid existing annotations of other bins are retained.
Changed unselected inputs are labelled stale. `--force` reannotates requested
bins regardless of the successful cache. A six-hour per-bin timeout is the
default; `--timeout-h 0` disables it.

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

### Annotation outputs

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


### Annotate an exported genome directly

```bash
conda activate bakta_env
bakta --db /data/databases/bakta/db --threads 24 \
  --output /data/curation/Sodalis_annotation /data/curation/bins/Sodalis.fasta
```

## PathwayGenie

PathwayGenie is bundled under `pathwaygenie/`, including its 114-profile source
collection, model provenance, pathway rules and HMM libraries. It calls ORFs with
Prodigal and searches with HMMER independently of Bakta. No separate checkout or
HMM download is needed. The base environment supplies the required executables.

### Run on saved bins

Add `--pathways pathwaygenie --pathway-rank genus --pathway-jobs 3` to the main
pipeline, or run on saved final bins:

```bash
python metahopper_pathways.py check
python metahopper_pathways.py run \
  -i /data/project/Sample01 -c /data/config/metahopper.json \
  --rank genus --bin-set final -t 24 -j 3
```

With 24 worker threads and three concurrent bins, each HMMER job receives eight
worker CPUs. Prodigal is single-threaded; minor coordinator overhead is extra.
The wrapper writes `final/pathways/genus/`. Repeating the command reuses compatible
ORF and search outputs. To import an existing extracted output directory, see
`python metahopper_pathways.py import --help` and specify `--results-dir`.

### Read the results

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

### Assay details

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
## Comparative gene-content matrices

`helper_script/metahopper_gene_content.py` is an optional postprocessor for paper-style
gene-content matrices: genes across columns, samples/bins down rows, and colours
for gene status, with category strips when supplied. It runs on saved outputs and never repeats assembly,
classification or annotation. This creates a separate cohort report; it does not
change the per-sample reports.

Import the published SymCap-format table directly:

```bash
python metahopper_gene_content.py \
  --symcap-table /path/to/Sulcia_genome_contents_table.csv \
  --exclude-trna --exclude-uncharacterized \
  -o Sulcia_gene_content --pdf --png
```

The required leading CSV columns are `gene_name,gene_type,funct_category`,
followed by one column per genome. `Functional`, `Putative`, `Pseudogene` and
`Absent` are preserved as the source's classifications. Blank cells mean **not
assessed**, not absence. Integer tRNA copy counts are preserved. The publication's
trailing empty CSV column is accepted; unknown statuses and duplicate IDs fail
explicitly. Both filters are optional and exclude only their stated feature
types/categories. The examples remain the publication's data, not results for
your own metagenomes.

Compare all eligible genera across saved MetaHopper samples:

```bash
python metahopper_gene_content.py \
  --source "$HOME/Jagiellonian/Aphrophora" \
  -o Symbiont_gene_content
```

No genus list is required. A named genus qualifies when **at least one sample has
saved CheckM completeness strictly greater than 20%**. Exactly 20% does not pass;
missing scores do not pass. Quality is read from the same per-rank summaries and
rank-qualified CheckM table used by the main report. Higher-rank fallback names
and unclassified bins are excluded. This is selection on saved evidence, not a
new CheckM run or a claim that the bin is a complete, pure genome.

Each selected genus gets its own matrix and a sidebar entry. All sample rows are
retained for that genus, including lower-completeness instances. Unrecovered bins are labelled **Bin not recovered**, never gene absence. Required
missing/failed/stale analyses stop the export by default (see validation below). The
expandable selection table lists inclusion/exclusion reasons and best scores.
A qualifying genus without named genes in a completed annotation remains listed
with an explanatory empty view.

Alternatively repeat `--run /path/to/sample_run` for selected runs. Optional
`--min-completeness` changes the cohort threshold; `--bins Wolbachia` explicitly
selects named bin stems and bypasses completeness selection, preserving manual
comparisons of reduced symbionts or runs without scores. Automatic selection is
at genus rank; another rank requires explicit `--bins`.

### Two evidence sources

Each genus has two selectable views, generated automatically from saved results:

| View | Columns and calls |
| --- | --- |
| **Bakta annotations** | Exact gene-name matches, with recorded pseudogene and truncated-feature flags |
| **PathwayGenie HMMs** | Configured pathway components and accepted/review HMM evidence from saved PathwayGenie tables |

Switch sources above the matrix. The HMM view does not match Bakta gene names or
infer pseudogenes from HMM scores. It preserves model accessions, hit status,
specificity, scores, E-values, coverage and source component states in hover and
pinned evidence. Shared-family matches are not promoted to demonstrated enzyme
function. The matrix uses a **common fully assayed component set** across recovered,
current bins. Components outside a sample's panel, reactions with no sufficiently
specific model, and fusion-only assays are excluded from the matrix and listed
under **assay limitations** with the original evidence. This preserves the limits
of the saved panel without plotting unmeasured reactions as gene calls. The
per-genus JSON retains the excluded component list and reasons.

**No qualifying HMM hit** means that a component was assayed but no accepted hit
was found. It is a completed search result, not a missing file or confirmed gene
absence. Candidate/review hits stay separate. Current bin checksums must match
the recorded PathwayGenie inputs.

### Validate saved analyses before exporting

Validation runs automatically before a saved-run export. It checks **every
recovered named genus in every discovered sample**, including genera that do not
pass the completeness threshold, for:

- A bin FASTA and a valid saved completeness score for automatic selection.
- Completed Bakta results matching the current bin's input checksum, plus readable
  annotation evidence.
- Finished PathwayGenie results, current bin checksums, required evidence tables
  and configuration, per-bin success, expected component/pathway rows, and
  consistency between accepted HMM hits and component states.

Sample folders with `run.json` are discovered even if they have not reached the
final-bin stage. Samples with no bins at the requested rank are errors. A FASTA
listed in a bin summary but missing on disk is an error. A genus that was not
recovered in another sample is an expected empty row. An explicit non-bacterial
Bakta scope skip is accepted only when its saved input checksum is current;
other skipped or stale annotations need attention. Generic catch-all bins are
outside this gene-content audit. Explicit `--bins` bypasses completeness
selection and its score requirement, but does not hide gaps in other named bins.

The exporter writes `analysis_validation.tsv` and `analysis_validation.json`,
lists errors in the terminal, and **exits unsuccessfully without generating or
refreshing the dashboard** if required analyses are missing, failed, stale or
inconsistent. An older dashboard in the output folder stays unchanged. The audit
checks the saved inputs needed for these matrices; it does not certify every
upstream pipeline stage, independently validate CheckM's input provenance, or
establish genome completeness/biological absence.

Run the audit alone, without creating figures:

```bash
python metahopper_gene_content.py --source . --check-only -o Symbiont_gene_content
```

Complete the specific analyses listed in the TSV, then repeat the normal export
command. The checker never starts assembly, Bakta, CheckM or HMM searches.
[Annotation](https://metahopper.readthedocs.io/en/latest/annotation/), [CheckM](https://metahopper.readthedocs.io/en/latest/usage/) and [PathwayGenie](https://metahopper.readthedocs.io/en/latest/pathways/)
describe the respective saved-run operations. A missing or insufficiently
specific HMM profile is a library limitation; repeating the same search cannot
supply it. An older standalone HTML cannot supply missing raw evidence.

For an intentional partial comparison, `--allow-incomplete` explicitly bypasses
the validation failure. Its HTML carries a prominent **INCOMPLETE ANALYSES**
banner and the full audit. Missing results stay unavailable, not negative calls.
`--check-only` still returns a failure when errors exist, even with this override.
The generated dashboard embeds the audit so colleagues can inspect what was
checked.

### Reading and exploring the matrix

- **Teal:** a matching named annotation was detected.
- **Gold:** all matching copies carry saved pseudogene flags.
- **Purple:** only partial/truncated or pseudogene copies were found.
- **Light grey:** no exact gene-name match in a current annotation (**Not detected**).
- **Very light grey:** **Bin not recovered** in this sample.
- **Grey with a diagonal:** **Analysis unavailable** in an explicitly allowed incomplete export.

In the HMM view, teal means an accepted HMM component hit, blue means a candidate
or review hit, and light grey means **No qualifying HMM hit**. Assay limitations
are listed separately, outside the matrix. Only statuses present in the matrix
appear in its legend. Review candidates are never silently promoted to accepted hits.

Imported curated tables additionally preserve source-functional and source-absent
calls. **Question marks have been removed.** Unknown biological absence is
explained in the status legend and hover details instead.

Hover over a cell for sample, gene, product, status, completeness, contamination,
copy count and recorded annotation evidence. Click to pin full evidence, or use
the matrix's arrow keys/Enter. Filters select genes, samples, status and varying
calls; the column-width and Fit controls help navigate wide matrices. Canvas
rendering draws only the visible viewport. **SVG, PNG and TSV buttons** export the current evidence source and filtered
view, including the complete filtered matrix rather than only the visible
scroll region. SVG stays editable; PNG has a white background and scales very
wide figures to fit browser canvas limits. Both include sample/gene labels and
legends. Browser PNG export needs no matplotlib or network connection. Export
filenames distinguish Bakta and PathwayGenie.

“Unassigned” in earlier exports meant **no functional category was supplied**.
It never meant a missing gene or an unknown gene state. The dashboard now always
shows a separate gene-status legend. Functional category strips and a category
filter appear only when a curated table or `--panel` supplies categories; no
functional categories are inferred from gene symbols or guessed from products.

The annotation-only mode uses **exact gene symbols**, not newly computed
orthogroups or homology. It labels calls **Detected**, **Flagged pseudogene**,
**Uncertain / partial**, or **Not detected**. A gene name does not establish
function, and a missing annotation does not establish gene absence. It does not
perform SymCap's curated six-frame/HMM searches, rescue missed ORFs, or infer
ancestral losses. Those are separate analysis steps for fast-evolving symbionts.

By default the named-gene union supplies columns. For a fixed assay, pass
`--panel panel.tsv` with columns `gene_name`, `gene_type` and `funct_category`
(only `gene_name` is required). The panel controls names and categories, not
homology thresholds. `--order source` preserves input order; the default groups
genes by functional category. Gene symbols and source category spellings are
preserved.

Outputs: `gene_content.html` (self-contained dashboard), `gene_content.svg`
(editable full comparison), `gene_content.tsv` (per-cell evidence), and
`gene_content.json` (source calls, bin quality and selection evidence). Cohort exports also write `gene_content_hmm.svg`/`.tsv` and individual genus
outputs under `taxa/`; each genus's `pathwaygenie/` folder contains its HMM view. Optional `--pdf` and
`--png` create per-genus figures and require matplotlib; standard outputs use
Python's standard library. These CLI flags pre-render server figures; the dashboard's PNG button works without them. Keep the complete checkout, including the viewer
JavaScript/CSS, together when generating reports. The generated HTML embeds
those assets and needs no internet, installation or adjacent assets for browsing
or filtered SVG/PNG/TSV downloads.

Related analysis targets from the planthopper paper include genome-size/GC/CDS
scatterplots (Fig. 2), category and per-gene retention summaries (Fig. 3), and
gene-by-sample plots coloured by contributing symbiont (Fig. 5). These are not
inferred by this first matrix exporter. In particular, phylogenetic gene-loss
reconstruction needs an explicit tree and evolutionary model, and complementary
gene content does not by itself demonstrate metabolite exchange.

## Phylogenomic analysis

For a genome tree, select quality-screened FASTAs and suitable reference genomes. A standalone marker-based workflow such as GToTree can align conserved proteins and infer a tree. A dedicated general-purpose MetaHopper phylogenomics helper is not currently documented; do not assume it is available in the shared installation.
