# MetaHopper

[Download the PDF user manual](https://metahopper.readthedocs.io/en/latest/pdf/MetaHopper_User_Manual.pdf)

Read the same revised [user manual online](manual/index.md). Its five chapters
and the PDF are built from the same Markdown under `manual/`; the detailed
installation, workflow and reference guides remain available below.

MetaHopper turns metagenomic reads into candidate genome bins that you can review
on your own computer. A **contig** is an assembled DNA sequence; a **bin** is a
collection of contigs that may belong to the same genome.

The main route through this guide is **assemble → review bins → expand the chosen
bins**, using `MetaHopper-supervised.py`. The existing `MetaHopper-unsupervised.py` command remains
available for a continuous, one-shot analysis.

## Start here

1. [Use the shared installation](installation.md) or install the software once on the analysis server.
2. [Run a sample](manual/analysis.md) to assemble reads and generate candidate bins; add `--checkm` for optional candidate quality assessment.
3. [Review and export bins](v2.md#2-review-and-save-bins) in the standalone HTML report.
4. [Expand the chosen bins](helpers.md#expand-the-chosen-bins) and add functional analyses.

| Task | Guide |
| --- | --- |
| First analysis, supplied assembly, resume or reuse | [Running an analysis](usage.md) |
| Follow the complete curation workflow | [Review and export bins](v2.md) |
| Remove host/eukaryotic reads before assembly | [Host FASTA](host-filtering.md) or [optional Kraken2 cleanup](host-filtering.md) |
| Compare MetaBAT2, COMEbin and TaxVAMB bins | [Binning methods](secondary-binning.md) |
| Find the HTML, FASTAs, quality scores and graphs | [Results](results.md) |
| Add eukaryotic references for future cleanup | [Extend a Kraken2 database](host-filtering.md#add-eukaryotic-contigs-for-future-runs) |
| Summarize samples or create gene-content matrices | [Helper scripts](helpers.md) |
| Refresh/share reports or troubleshoot | [Server use](backend.md), [sharing](sharing.md), [troubleshooting](troubleshooting.md) |

A bin label or high completeness estimate does not establish a pure genome.
Review coverage, sequence composition, taxonomy and contamination together.
