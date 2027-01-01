# Commands and defaults

`MetaHopper.py` is the single active pipeline. It stops for manual curation, with automatic candidate CheckM/QUAST. Public downstream helpers are in `helper_scripts/`; internal commands are in `bin/`, retired entry points in `deprecated/`.

## Main pipeline flags

Run `python MetaHopper.py --help_all` for the installed option reference. The table below uses the same parser definitions. Shared arguments are defined once; unsupported options are rejected.

| Option | Default | Description |
| --- | --- | --- |
| `-h`, `--help`, `--help_all`, `--help-all` | `—` | Show all supported options and exit |
| `--version` | `—` | show program's version number and exit |
| `-1`, `--read1` | `—` | Forward reads; existing output folders reuse saved reads |
| `-2`, `--read2` | `—` | Reverse reads; existing output folders reuse saved reads |
| `-o`, `--out` | `—` |  |
| `-c`, `--config` | `—` |  |
| `-t`, `--threads` | `16` | Worker threads; resume keeps the saved value unless supplied |
| `--memory` | `64` | Memory in GB; resume keeps the saved value unless supplied |
| `--diamond-hits` | `—` | Reuse seven-column MetaHopper DIAMOND hits for the exact supplied assembly and matching Prodigal settings |
| `--assembly` | `—` | Use this FASTA instead of MEGAHIT; reads are optional. Without reads, skip coverage, expansion, metabat2, comebin and taxvamb |
| `--trusted-contigs` | `—` | Recruit raw reads against these trusted contigs before fastp and assembly; keep both mates when either maps; phyloFlash uses the full library |
| `--megahit-kmers` | `—` | Initial MEGAHIT k-mer sizes: odd integers 15..255, increasing with steps <=28; omitted uses MEGAHIT defaults |
| `--kraken2-db` | `—` | Enable Kraken2 profiling with an existing preformatted database at this full path; also write an interactive taxonomic HTML report |
| `--scg-hmm` | `—` | Single-copy-gene HMM file; defaults to config scg_hmm or the bundled 104 bacterial marker HMMs |
| `--host` | `—` | Subtract reads aligned to this host reference after QC and before MEGAHIT (.gz supported) |
| `--qc-min-length` | `50` | Minimum passing read/merged-fragment length; quality thresholds are unchanged |
| `--no-merge-reads` | `False` | Keep all passing pairs unmerged; passing orphans are still retained |
| `--min-contig-len` | `1000` | Minimum contig length in bp |
| `--prefilter` | `tiara` | Contig domain prefilter |
| `--rescue-eukarya` | `True` | Rescue sampled contigs removed by Tiara/coding-density filtering when taxonomy supports Bacteria or Archaea |
| `--max-orfs-per-contig` | `10` | Initial NR-search ORFs per contig, or 'all'; controls the matched-NR reference breadth |
| `--orf-selection` | `spaced` | Select spaced ORFs or the first N when applying the ORF cap |
| `--bitscore-range` | `0.9` | Retained hit bitscore fraction |
| `--max-hits-per-orf` | `5` | Maximum hits per ORF used in voting |
| `--min-support` | `0.5` | Minimum taxonomic vote support |
| `--support-denominator` | `all` | Taxonomic vote denominator |
| `--exclude-kingdoms` | `Metazoa,Viridiplantae` | Comma-separated kingdoms to exclude |
| `--min-bin-length` | `50000` | Small taxonomic bins cascade to the next called higher rank |
| `--min-bin-contigs` | `1` | Minimum taxonomic bin contig count |
| `--binning` | `['metabat2', 'spraynpray']` | none skips all binning; all runs spraynpray, metabat2, comebin and taxvamb. spraynpray makes genus-level taxonomic partitions; metabat is an alias for metabat2. Accepts comma-separated or space-separated methods. Without reads, metabat2/comebin/taxvamb are skipped with a warning. Defaults to metabat2 and spraynpray; comebin and taxvamb are opt-in. The initial SprayNPray seed pass is internal; this list selects the final bin sets |
| `--checkm` | `True` | CheckM and QUAST quality assessment; enabled by default for final bins in this workflow |
| `--binarena-kmers` | `[4, 5, 6]` | Composition k-mer sizes |
| `--binarena-methods` | `['pca']` | Ordination methods |
| `--binarena-min-length` | `1000` | Minimum contig length for ordination |
| `--binarena-max-contigs` | `20000` | Ordination contig limit |
| `--binarena-force` | `False` | Allow ordination above the contig limit |
| `--binarena-seed` | `42` | Ordination random seed |
| `--binarena-include-excluded` | `False` | Also ordinate excluded contigs; all remain listed in the feature table |
| `--skip-phyloflash` | `False` | Skip the phyloFlash SSU survey (SPAdes, EMIRGE, positional coverage and interactive HTML) |
| `--phyloflash-only` | `False` | Run only the phyloFlash SSU survey on raw reads, then stop; requires -1, -o and -c, with optional -2, -t and --memory |
| `--add-unicycler` | `False` | Add one pooled Unicycler assembly of QC reads mapped to classified SprayNPray contigs, then bin that assembly; off by default |
| `--skip-reassembly` | `False` | Bin the initial assembly; the default when --add-unicycler is omitted |
| `--reassemble-rank` | `genus` | SprayNPray rank used to collect classified seed contigs into one read pool |
| `--reassemble-categories` | `all` | Comma-separated seed domains, or all classified bins; fully Unclassified bins are excluded |
| `--max-bin-mbp` | `0` | Exclude individual seed bins above this size in Mbp; 0 means no size limit |
| `--reassembly-timeout-h` | `0` | Timeout for the pooled Unicycler assembly in hours; 0 disables it |
| `--refresh-report` | `—` | Refresh a completed curation report without running analyses |
| `--seed` | `42` | Candidate binner random seed |

## Downstream commands

| Command | Result |
| --- | --- |
| `helper_scripts/metahopper_export.py -i RUN --bins FILE.tsv -o OUT` | Exact bin FASTA directory |
| `helper_scripts/metahopper_export.py -i RUN --path FILE.tsv -o OUT.fasta` | Graph-path sequence |
| `helper_scripts/metahopper_expand.py -i RUN --bins FASTA_DIR -o OUT` | Per-bin Unicycler expansion, automatic QC and new report |
| `helper_scripts/metahopper_best_bins.py -i EXPANSION -o OUT` | Collect preferred original/expanded bin FASTAs using saved quality |
| `helper_scripts/metahopper_annotate.py -i FASTA_DIR -o OUT -c CONFIG` | Bakta, pathway evidence and interactive heatmap |
| `helper_scripts/metahopper_summary.py -i PATHWAY_PARENT -o OUT` | Cross-sample workbook and interactive heatmap |
| `MetaHopper.py --refresh-report RUN` | Refresh a completed candidate HTML without rerunning analysis |
| `MetaHopper.py --phyloflash-only -1 READS -o OUT -c CONFIG` | SSU survey only; native report and sequences under OUT/phyloflash/ |

See [the workflow](usage.md), [output layout](results.md) and [helpers](helpers.md).

## Development validation

```bash
python -m unittest discover -s tests -t . -p 'test_*.py' -v
node tests/test_v2_browser.cjs
node tests/test_v2_graph.cjs
node tests/test_scg.cjs
python tests/curation_smoke.py
python -m mkdocs build --strict
```

The browser smoke test requires Playwright Chromium. Regression fixtures simulate external biological tools and check command contracts, caching, routing and report behavior; validate scientific performance on representative real data with the installed tools.
