# Genome annotation and pathways

`metahopper_annotate.py` runs **Bakta by default**, then searches its proteins with
PathwayGenie's bundled HMM panel. It uses GenBank CDS coordinates for proximity
and keeps Bakta pseudogene flags. Gene-name and locus-tag number suffixes do not
determine HMM calls or order. This replaces the public `metahopper_pathways.py`
command. Expansion and annotation are separate commands.

## Analyze a folder of bin FASTAs

```bash
python helper_scripts/metahopper_annotate.py \
  -i /data/Sample01_bins/bins -o /data/pathways/Sample01 \
  -c /data/config.json -t 24 -j 3
```

The input contains one `.fasta`, `.fa` or `.fna` file per bin. Saved export labels
are retained. The output contains copied input bins, Bakta outputs, HMM evidence,
CSV tables, a portable `pathway_profile.json`, and **`Sample01.html`**.

The config needs `bakta_db` and a working `tools.bakta` prefix. Install `biopython`
and `openpyxl` in the Python environment running these helpers; HMMER must also
be available. The updated environment specification includes these dependencies.
Use the **full Bakta database**, without `--skip-pseudo`, for pseudogene detection.
A light database or disabled detection is identified as unassessed in the report.

Repeat the same command after a failure. Exact-input Bakta outputs and verified
HMM searches are reused. Changed standalone FASTA inputs require a new output
folder; existing scientific results are preserved.

The command accepts only these analysis options, plus standard `-h`/`--help`:

| Option | Meaning |
| --- | --- |
| `-i BINS` | Required folder of bacterial genome FASTAs |
| `-o OUT` | Required annotation output folder |
| `-c CONFIG` | Required MetaHopper JSON configuration for Bakta and its database |
| `-t THREADS` | Total worker threads; default 16 |
| `-j JOBS` | Concurrent PathwayGenie bins; default three, or fewer if `-t` is smaller |

PathwayGenie, its HMMs and its rules always come from this MetaHopper installation.
PathwayGenie runs in the active Python environment. Legacy PathwayGenie paths,
launchers, environment names and extra arguments in the JSON do not override these
choices. Bakta still uses its existing database and `tools.bakta` configuration.
Dependencies and bundled resources are checked automatically before annotation.

## Missing Biopython

`No module named 'Bio'` means Biopython is missing from the Python environment
running PathwayGenie. Activating Conda alone does not install it. The startup
check identifies the active interpreter and an installation command. For the
standard installation, install these dependencies in `metahopper-lean`:

```bash
conda install -n metahopper-lean -c conda-forge biopython openpyxl
```

Older expansion versions ran annotation after writing the expanded HTML report.
A PathwayGenie failure therefore leaves useful assembly and Bakta results, while
the overall expansion status remains failed and the final ZIP may be missing.
Finish annotation on those saved expanded bins without repeating assembly
(older output layouts store these bins under `final/bins/curated/`):

```bash
python helper_scripts/metahopper_annotate.py \
  -i /data/Sample01_expanded/final/bins/curated -o /data/pathways/Sample01 \
  -c /data/config.json -t 24 -j 3
```

This finishes the separate annotation analysis; it does not rewrite the older
expansion's completion record or rebuild its final ZIP. To finish that original
combined job, fix the dependency and repeat its original command with the same
code version. Expansion settings changed between versions, so do not resume an
older expansion output with a different expansion algorithm.

## Interpret the heatmap

| Cell | Evidence |
| --- | --- |
| Black: Present | A qualifying HMM sequence match |
| White: Absent | No qualifying match in a completed search |

The report opens on **All pathways**, with a small gap separating each pathway's
columns. Use the **Section** selector to focus on an individual amino acid or B
vitamin. Both the individual-sample report and the cross-sample summary use this
default in gene presence and pathway completeness views. SVG exports preserve
the gaps; TSV exports contain only data columns. Reset returns to All pathways.
Each section shows only its principal scored biosynthesis components; All
pathways retains these same core components across sections.

Alternative-fusion labels, supporting domains, regulators, downstream activation
and salvage targets are omitted as separate columns. Their HMM searches are
retained. A qualifying fusion match contributes to its constituent core
components: for example, RibBA evidence supports RibA and RibB without adding a
separate RibBA column. The riboflavin section therefore shows only RibA, RibB,
RibD, RibH and riboflavin synthase (the panel's RibC/RibE target).

All 545 configured HMMs remain searchable; the complete 190-target inventory and
original hit tables are retained in the saved evidence. Click a displayed gene
for contributing model accessions and locus details. Present/absent remains a
model-match result, not experimental proof of an active pathway.

Completed runs record the full searched-model inventory. Older saved reports can
be upgraded when their recorded library checksums match the installed panel.
An unavailable inventory or failed analysis is reported separately and never
converted to an absent gene call.

Completeness is the fraction of configured **scored components** supported by
intact accepted matches. Pseudogene-only and partial-only components do not count
as intact. The numerator, denominator and reaction-route status remain available.
A 100% panel score is not proof of function. No hit is not proof of biological
absence in an incomplete genome. Model-specific HMM cutoffs and coverage floors
are preserved; Bakta gene names alone do not assign pathway membership.

Select a section, then filter by sample, symbiont/bin or gene. Click cells for Bakta locus tags,
coordinates, strand, HMM scores/coverage and pseudogene notes. Switch to pathway
completeness or export the current section as TSV and SVG. Reports work offline. The compact,
grouped gene columns follow the supplied paper's style; no phylogeny is invented.

## Compare samples

Put the pathway output folders under one parent, then run:

```bash
python helper_scripts/metahopper_summary.py \
  -i /data/pathways -o /data/Pathway_summary
```

When the parent also contains earlier annotation attempts, choose the desired
outputs explicitly with repeated `--run` arguments. For example, from a folder
containing `annotated2_Sample01/`, `annotated2_Sample02/`, and older results:

```bash
inputs=()
for directory in annotated2_*/; do inputs+=(--run "$directory"); done
metahopper_summary.py "${inputs[@]}" -o Pathway_summary
```

The summary reads saved profiles and rebuilds the HTML using the installed
report viewer; it does not rerun Bakta or HMM searches. Updating MetaHopper and
repeating this summary command adds current report controls to the combined
report without repeating annotation. Existing standalone HTML files retain the
viewer embedded when they were created; repeat their original annotation
command to refresh them while reusing compatible completed results.

Outputs are **`Pathway_summary.html`**, **`pathway_master.xlsx`**,
`pathway_summary.csv`, `gene_states.csv` and `summary.json`. The gene CSV and the
spreadsheet's **Gene states** sheet contain only `present` / `absent` calls for
the displayed core biosynthesis components. The original detailed evidence remains in the
saved JSON profile and native PathwayGenie tables. The spreadsheet also has a
completeness matrix, bin status and methods. The HTML compares
pathways within samples and the same named symbiont across samples. Distinct bins
remain distinct; matching labels are not proof of strain identity.

Matching panel definitions, HMM libraries and scoring/neighborhood settings are
required. Failed/missing results are excluded from presence/absence calls. Changed evidence
and duplicate sample names are rejected. The helper also retains its older saved-run summary
interface for folders without pathway profiles.

## Saved MetaHopper bins

Point `-i` directly at the FASTA folder you want to annotate, such as
`Sample01/bins/curated/` or an exported bin folder. For older layouts, use the
corresponding folder under `final/bins/`. Always supply `-o` for the separate
annotation analysis; the saved run's dashboard is preserved.

Native HMMER files, accepted/review hits, coordinates, component definitions,
per-bin status and checksums remain available under `OUT/pathways/curated/`.
Raw Bakta annotations are under `OUT/annotation/curated/`.

Neighborhoods use physical distance and the number of intervening **all CDSs**,
with defaults of 20,000 bp and five intervening CDSs. Windows do not cross contigs.
Origin-spanning joined features retain their GenBank parts but are excluded from
linear operon scoring. These context heuristics do not prove transcription.

The standalone bundled PathwayGenie script retains its legacy Prodigal interface
for older direct callers; MetaHopper's pathway helper always supplies Bakta.
