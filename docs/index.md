# MetaHopper

[Download the PDF user manual](https://metahopper.readthedocs.io/en/latest/pdf/MetaHopper_User_Manual.pdf)

MetaHopper turns metagenomic reads into candidate genome bins that you can review
on your own computer. A **contig** is an assembled DNA sequence; a **bin** is a
collection of contigs that may belong to the same genome.

The main route through this guide is **assemble → review bins → expand the chosen
bins**, using `MetaHopperV2.py`. The existing `MetaHopper.py` command remains
available for a continuous, one-shot analysis.

## Start here

1. [Install the software and databases](installation.md) once on the analysis server.
2. [Run a sample](usage.md) to assemble reads, generate candidate bins and assess quality.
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

## A practical two- or three-day sequence

- **Day 1:** understand the inputs, check installation and start one sample. Assembly
  and database searches can run overnight. Use an instructor-provided completed
  run if the group needs results immediately.
- **Day 2:** compare bin sets, explore the contig plot, save bins and export their assignments.
- **Day 3:** expand the chosen bins, compare quality and examine annotations/pathways.
  For a two-day session, demonstrate this stage with prepared results.

A bin label or high completeness estimate does not establish a pure genome.
Review coverage, sequence composition, taxonomy and contamination together.
