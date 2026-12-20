# Commands and defaults

## Entry points

All paths below are relative to a complete checkout. Use `--help` on each command
for the installed revision. The Python used for the main pipeline and
postprocessor must have numpy/scikit-learn/pysam; report-only modules use the
standard library. External analyses need their configured tools/databases.

| Command | Purpose |
| --- | --- |
| `python helper_scripts/metahopper_batch.py --help` | Run an explicit sample manifest sequentially with logs and status |
| `python helper_scripts/metahopper_summary.py --source PROJECT -o OUT` | Saved quality, annotation and HMM pathway summaries across runs |
| `python helper_scripts/metahopper_provenance.py -i RUN` | Audit retained original/reassembled sources |
| `python MetaHopper-supervised.py` | Reads → candidate bins → standalone curation report; optional quality with `--checkm` |
| `python MetaHopper-supervised.py --help_all` | Complete supervised option reference with shared flags and phase restrictions |
| `python helper_scripts/metahopper_expand.py -i RUN --bins FILE.tsv -o OUT` | Expand and assess the chosen bins; optional annotation |
| `python helper_scripts/metahopper_kraken_db.py --help` | Extend a rebuildable mixed database with eukaryotic references as a new version |
| `python helper_scripts/metahopper_config.py --add-tools --output CONFIG` | Add missing launchers, preserving custom settings and a backup |
| `python helper_scripts/metahopper_diagnostics.py --name "First Last" --v2` | Save installation and CPU-binner checks |
| `python MetaHopper-unsupervised.py` | Reads → taxonomic partitions → guarded final assembly → optional analyses/report |
| `python helper_scripts/metahopper_report.py -i RUN` | Regenerate presentation and graph data from saved outputs |
| `python helper_scripts/metahopper_package.py -i RUN` | Create a portable ZIP from current HTML and saved assets |
| `python helper_scripts/metahopper_graph.py -i RUN --bin-set final` | Write a graph catalogue without rerunning assembly |
| `python helper_scripts/metahopper_annotate.py -i RUN -c CONFIG` | Bakta on saved bacterial bins |
| `python helper_scripts/metahopper_pathways.py check` | Validate bundled HMM panel and executables |
| `python helper_scripts/metahopper_pathways.py run -i RUN` | HMM pathway analysis on saved bins |
| `python helper_scripts/metahopper_postprocess.py -i RUN -c CONFIG` | CheckM/Bakta/PathwayGenie on saved final genus bins; `--checkm-only` narrows it |
| `python helper_scripts/metahopper_gene_content.py --source PROJECT -o OUT` | Separate cohort matrix from saved annotations |
| `python helper_scripts/metahopper_inspect.py -i RUN` | Coverage/junction inspection with optional reference trees |

## Main pipeline flags

Both active commands define their shared options in one parser. `-h`, `--help`
and `--help_all` list every supported flag. Input, QC, filtering, taxonomy and
BinaRena flags have the same names, types and meanings. The intentional binning
defaults are documented in both help outputs: supervised runs request all three
candidate methods; unsupervised runs request no additional binners by default.

Supervised-only options import saved preliminary results, refresh the curation
report and select the candidate random seed. Unsupervised-only options control
automatic reassembly, inspection and downstream annotation. Supplying an option
from the wrong workflow is an error; no unknown options are forwarded.

The tables below describe **MetaHopper-unsupervised.py**. For the curation route, see
[MetaHopper-supervised.py usage](usage.md) and its `--help_all`; it controls stage timing and
quality assessment itself.

This table records the current parser defaults. `None` means not supplied;
resource defaults are not universal sizing recommendations. Explicit resume
options override saved arguments. See [usage](usage.md) and [reuse](resume.md)
for behavior beyond the parser.

### Inputs and resources

| Option | Default | Description / choices |
| --- | --- | --- |
| `--version` | `—` | show program's version number and exit |
| `-1`, `--read1` | `None` |  |
| `-2`, `--read2` | `None` |  |
| `-o`, `--out` | `None` |  |
| `-c`, `--config` | `None` |  |
| `--assembly` | `None` | Skip MEGAHIT and use this FASTA |
| `--assembly-graph` | `None` | GFA1 (.gfa or .gfa.gz) matching --assembly; retained for report graphs |
| `--resume` | `None` | Continue a run; finished stages are reused |
| `--force-overwrite` | `False` | Rerun enabled stages, ignoring successful checkpoints and per-bin caches |
| `-t`, `--threads` | `16` |  |
| `--memory` | `64` | GB |

### Read QC and retention

| Option | Default | Description |
| --- | --- | --- |
| `--qc-min-length` | `50` | Minimum retained read/merged-fragment length in bp |
| `--no-merge-reads` | `False` | Disable overlap merging; passing orphans remain retained |

See [read QC](read-qc.md) for stream accounting and compatibility with old runs.

### Host subtraction

| Option | Default | Description |
| --- | --- | --- |
| `--host FASTA` | `None` | Host reference to subtract after QC, before MEGAHIT; plain or gzip |

See [host subtraction](host-filtering.md) for reference choice and limitations.

### Contigs and prefilter

| Option | Default | Description / choices |
| --- | --- | --- |
| `--min-contig-len` | `1000` | Contig length filter (bp), preliminary and reassembled |
| `--prefilter` | `tiara` |  Choices: tiara, none. |
| `--rescue-eukarya` | `True` | Coding-density and sampled taxonomy rescue; enabled by default with fixed internal thresholds |

### Diamond and taxonomy vote (7.4 algorithm)

| Option | Default | Description / choices |
| --- | --- | --- |
| `--max-orfs-per-contig` | `10` | ORFs searched per contig, or 'all' |
| `--orf-selection` | `spaced` | Which ORFs when a contig has more than the cap: evenly spaced along the contig, or the first N Choices: spaced, first. |
| `--bitscore-range` | `0.9` |  |
| `--max-hits-per-orf` | `5` |  |
| `--min-support` | `0.5` |  |
| `--support-denominator` | `all` |  Choices: all, named. |
| `--exclude-kingdoms` | `Metazoa,Viridiplantae` |  |

### Bins

| Option | Default | Description / choices |
| --- | --- | --- |
| `--ranks` | `['phylum', 'class', 'order', 'family', 'genus', 'species']` | Comma list of partition ranks |
| `--min-bin-length` | `50000` | Smaller bins cascade to the next called higher rank |
| `--min-bin-contigs` | `1` |  |

### Reassembly

| Option | Default | Description / choices |
| --- | --- | --- |
| `--skip-reassembly` | `False` |  |
| `--reassemble-rank` | `genus` |  |
| `--reassemble-categories` | `Bacteria,Archaea` |  |
| `--max-bin-mbp` | `20` |  |
| `--target-coverage` | `200` |  |
| `--reassembly-timeout-h` | `4` |  |
| `--mode` | `bold` |  Choices: bold, normal, conservative. |
| `--min-retained` | `0.95` |  |
| `--max-length-inflation` | `1.25` |  |

### Additional genome bin versions

| Option | Default | Description |
| --- | --- | --- |
| `--binning metabat2 comebin taxvamb` | off | Run one or more chosen backends on retained prokaryotic contigs |
| `--binning none` | — | Disable saved binning choices on resume |

See [binning](secondary-binning.md) for installation and outputs.

### Binarena and report

| Option | Default | Description / choices |
| --- | --- | --- |
| `--binarena-kmers` | `[4, 5, 6]` |  |
| `--binarena-methods` | `['pca']` |  |
| `--binarena-min-length` | `1000` |  |
| `--binarena-max-contigs` | `20000` |  |
| `--binarena-force` | `False` |  |
| `--binarena-seed` | `42` |  |
| `--binarena-include-excluded` | `False` | Also ordinate Tiara/kingdom-excluded contigs (they are always listed in the table) |
| `--inspect` | `endosymbionts` | 7.4 coverage/junction inspection (needs bowtie2 + samtools; trees need --references) Choices: endosymbionts, all, off. |
| `--references` | `None` | Reference-genome folder for inspection trees |
| `--report-max-points` | `25000` |  |
| `--skip-report` | `False` |  |
| `--skip-portable` | `False` | Skip the results-only ZIP |
| `--skip-phyloflash` | `False` |  |
| `--checkm` | `False` | Run CheckM on final bins (off by default) |

### Per-bin annotation

| Option | Default | Description / choices |
| --- | --- | --- |
| `--annotate` | `None` | Annotate final bacterial bins; requires config.bakta_db Choices: bakta. |
| `--annotation-rank` | `genus` | Annotate one rank to avoid duplicating nested bins |
| `--annotation-mode` | `meta` | Bakta CDS prediction mode Choices: meta, single. |
| `--annotation-translation-table` | `11` | Default code; recognized code-4 taxa and annotation_metadata can override it Choices: 4, 11, 25. |
| `--annotation-timeout-h` | `6` | Per-bin Bakta timeout; 0 disables it |
| `--pathways` | `None` | Run HMM pathway annotation before report generation Choices: pathwaygenie. |
| `--pathway-rank` | `genus` | One rank for HMM pathway annotation (default genus) |
| `--pathway-jobs` | `3` | Concurrent bins; shares the --threads worker budget |

## Important report/graph overrides

The report's `--graph-max-nodes` and catalogue command's `--max-nodes` default to
4,000,000 per source, separate from the interactive node limit. Large display
catalogues retain complete two-link mapped-contig neighborhoods. Embedded graph
JSON is limited to 32 MiB. `--skip-graphs` is a **report-generator** option, not a
main-pipeline flag. Add matching preliminary sources with report `--graph GFA`.
See [graphs](graphs.md) before increasing limits.

The report's `--apply-split TSV`, `--split-outdir` and `--contigs` support applying
exported manual assignments to FASTA. Read their installed `--help` and preserve
original results. Browser manual assignments do not automatically rewrite the
backend's bin FASTAs or launch downstream analyses.

## Development validation

Run Python regressions from the checkout:

```bash
python -m unittest discover -s tests -t . -p 'test_*.py' -v
node tests/test_bin_figures.cjs
node tests/test_annotation_browser.cjs
node tests/test_pathway_browser.cjs
node tests/test_report_controls.cjs
node tests/test_graph_interactions.cjs
node tests/test_gene_content_browser.cjs
```

`test_report_frontend.cjs` additionally accepts a generated report path; its
historical default fixture is not bundled in this checkout. Generate a suitable
fixture/report before invoking it. The tests exercise parsing, provenance,
matching, cache/failure isolation and report logic with fixtures/fake tools or
DOM/canvas harnesses. They do not establish real-tool installation, browser
visual correctness or biological validity. Use a representative real sample
before releasing changed scientific behavior.

Build [documentation](documentation.md) separately with `python -m mkdocs build --strict`.
