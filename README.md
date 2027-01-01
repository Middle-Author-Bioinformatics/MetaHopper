# MetaHopper

MetaHopper recovers candidate microbial genomes from metagenomic reads or a
supplied assembly and provides an interactive report for manual curation.
It runs on Linux with Python and Conda.

1. Run read QC, assembly, protein-based taxonomy and candidate binning.
2. Compare CheckM/QUAST results and review contigs in BinaRena.
3. Export chosen bins, expand genomes and annotate them separately.

A bin may contain multiple genomes or strains. Taxonomy, quality estimates,
coverage, composition and graph connections provide separate lines of evidence.

## Run

Use your shared installation and external configuration, or follow the
[installation guide](docs/installation.md) and [configuration](docs/configuration.md).

```bash
conda activate metahopper-lean
python /path/to/MetaHopper/MetaHopper.py \
  -1 Sample01_R1.fq.gz -2 Sample01_R2.fq.gz \
  -o Sample01 -c /path/to/config.json -t 24 --memory 128
```

`MetaHopper.py` is the single active pipeline. Default candidate methods are
MetaBAT2 and SprayNPray; COMEbin and TaxVAMB are optional. `--assembly FASTA`
uses an existing assembly. Without reads, read-dependent analyses are skipped.
`--add-unicycler` optionally adds one pooled second assembly before binning.
`--phyloflash-only` runs only the SSU survey and writes its native report and
sequences under `OUT/phyloflash/`; see [the survey-only command](docs/usage.md#run-only-phyloflash).

Repeat the same command to continue automatically, or run:

```bash
python /path/to/MetaHopper/MetaHopper.py -o Sample01
```

Saved settings and verified completion records determine which stages need work.
`--help` shows every supported option.

## Find results

| Path within `Sample01/` | Contents |
| --- | --- |
| `Sample01.html` | Standalone interactive report |
| `assembly.fasta` | Final contigs used in the report |
| `raw_assembly.fasta` | Original assembly before filtering and renaming |
| `raw_assembly.gfa`, `assembly.gfa` or `graphs/` | Available source graphs with native segment IDs |
| `assembly_files.json`, `contig_provenance.tsv` | Graph locations and source mappings |
| `bins/` | Bin FASTAs grouped by method |
| `quality/` | CheckM and QUAST results |
| `classification/`, `binarena/`, `scg/` | Final taxonomy, plot features and marker evidence |
| `intermediate_files/` | Retained reads, stage results, checkpoints and logs |

Keep `intermediate_files/` for continuation and expansion. Earlier runs keep
their saved layout; all commands recognize both layouts. See the
[output guide](manual/results.md) for details and graph interpretation.

## Export, expand and annotate

Export your selections as a TSV from the HTML, then run:

```bash
metahopper_export.py -i Sample01 --bins saved_bins.tsv -o Sample01/curated_bins
metahopper_expand.py -i Sample01 --bins Sample01/curated_bins \
  -o Sample01/curated_bins_expanded -t 24 --memory 128
metahopper_best_bins.py -i Sample01/curated_bins_expanded -o Sample01/best_bins
metahopper_annotate.py -i Sample01/best_bins \
  -o Sample01/annotated_bins -c /path/to/config.json -t 24 -j 3
```

These public helpers are in `helper_scripts/`; add that folder to `PATH` or
use absolute script paths. Shared code is in `bin/_internal/` and retired
entry points are in `deprecated/`.

Export requires exactly one of `--bins TSV` or `--path TSV`, plus `-i RUN`.
It locates matching saved assemblies and graphs automatically. Graph-path
exports check orientation, overlaps and recorded sequence identities.

Expansion recruits competitively against the full candidate assembly, assigns
each confident template to at most one curated bin, and assembles each pool
separately with Unicycler in normal mode by default. Recruited depth is capped internally at 200×, with no built-in
time limit. Before/after quality results are in `bin_comparison.tsv`. A dedicated
child output directory is supported; repeating the command continues compatible
work while protecting original source files.

`metahopper_best_bins.py` collects the preferred original or expanded version of
each bin into a separate FASTA folder. Its default prioritizes contig reduction,
allows at most 5% relative completeness loss and rejects contamination increases.
Decisions are recorded in `selection.tsv`; see
[selection rules](docs/helpers.md#collect-the-best-bin-versions).
For contamination-independent ranking with completeness/sequence-loss checks,
use `--rule contiguity-only`.

Annotation runs Bakta and bundled PathwayGenie. Missing hits do not establish
gene absence, and panel coverage does not measure pathway activity. Compare
saved pathway profiles with `metahopper_summary.py`.

## Documentation and development

The [manual](docs/index.md) is hosted at
[metahopper.readthedocs.io](https://metahopper.readthedocs.io/en/latest/).
A [single-file manual](manual/MetaHopper_User_Manual.md) is included.

See [development validation](docs/reference.md#development-validation) for tests
and their limits. Record `MetaHopper.py --version` and `git rev-parse HEAD` for
provenance. Build docs with `python -m mkdocs build --strict` after installing
`requirements-docs.txt`.
