# Running an analysis

MetaHopper.py is the single pipeline command. It generates candidate bins and stops for manual curation in the HTML report. Print every supported option with `--help_all` (also `--help` or `-h`).

## Paired short reads

```bash
python /path/to/MetaHopper/MetaHopper.py \
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  -o Sample01 -c config.json -t 24 --memory 128
```

The launcher uses `metahopper-lean` if needed. Other tools use the launchers in config.json. See [installation](https://metahopper.readthedocs.io/en/latest/installation/) and [configuration](https://metahopper.readthedocs.io/en/latest/configuration/).

## Run only phyloFlash

```bash
python /path/to/MetaHopper/MetaHopper.py \
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  -o Sample01_SSU -c config.json -t 24 --phyloflash-only
```

This runs the existing SPAdes/EMIRGE SSU survey on the original reads and stops.
Read 1 is required; read 2 is optional. Only `phyloflash_db` and the
`tools.phyloFlash.pl` launcher are needed from the configuration; NR, taxdump,
CheckM and metagenome-assembly dependencies are not checked.

Open `Sample01_SSU/phyloflash/sample.phyloFlash.html`. The same folder retains
SSU sequences and native tables. Logs and checkpoints are under
`intermediate_files/`. A failed survey exits with an error and keeps its logs.
Repeat the command, or supply only `-o Sample01_SSU`, to reuse a verified result
or retry unfinished work. Use a separate output directory from full analyses;
other analysis options are rejected in this mode.

## Workflow and defaults

The default run performs phyloFlash, fastp, MEGAHIT, protein-based taxonomy, contig filtering, candidate binning, CheckM/QUAST and the curation report. MetaBAT2 and SprayNPray are the default binning methods. COMEbin and TaxVAMB are optional. No automatic per-bin expansion or annotation happens in the main workflow.

The report is `Sample01/Sample01.html`. New runs have no `initial/` directory. All public candidate FASTAs are under `Sample01/bins/`; see [output files](results.md).

Use a new output directory for a different analysis. `--memory` is in GB and is a tool setting, not an operating-system memory limit.

## Supply an existing assembly

Add `--assembly assembly.fasta` to replace MEGAHIT. Reads are optional. Without reads, coverage and composition/coverage binners (MetaBAT2, COMEbin and TaxVAMB) are skipped with a warning, regardless of `--binning`.

`--diamond-hits hits.tsv` can reuse compatible seven-column MetaHopper hits for the exact assembly and Prodigal ORF identifiers. `--assembly-graph` is retired. A MEGAHIT run generates its graph automatically.

## Recruit raw reads to trusted contigs

```bash
python /path/to/MetaHopper/MetaHopper.py \
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  --trusted-contigs reference.fasta \
  -o Sample01_targeted -c config.json -t 24 --memory 128
```

BWA maps the original raw reads to the trusted reference before fastp. If either mate maps, both mates are retained. Individual single-end reads must map. QC and assembly use this subset; phyloFlash still surveys the whole raw library. No matching reads produces an explicit error before assembly.

A supplied assembly remains unchanged by read recruitment. The selected reads are used for coverage and subsequent read-based steps.

## Optional second assembly

Add `--add-unicycler` to a new run to recruit one pool of QC reads using classified SprayNPray contigs and assemble it once with Unicycler. Domain-level unclassified Bacteria/Viruses bins are eligible; the fully Unclassified group is excluded as seeds. The successful second assembly is classified against matched NR proteins and binned again. Proteins without a reduced-database match cast no taxonomy vote. `--add-spades` is retired.

This pooled step is separate from [per-bin expansion](downstream.md#genome-expansion). It is off by default. It does not iteratively recruit reads or select a separate assembly for each taxon.

## Binning and optional profiling

```text
--binning metabat,spraynpray                 # defaults; metabat aliases metabat2
--binning metabat,spraynpray,comebin,taxvamb  # optional neural methods
--binning all                               # every supported method
--binning none                              # skip all final binning
--megahit-kmers 21,41,61,81,99,119,141       # custom initial assembly k-mers
--kraken2-db /absolute/path/to/database      # optional profile and HTML tab
--host /data/host.fna.gz                     # post-QC host subtraction
```

Kraken2 profiling does not remove reads. Host subtraction removes reads matching a supplied host reference; [Tiara/coding-density filtering](reads.md) acts after assembly.

## Continue or refresh

```bash
python /path/to/MetaHopper/MetaHopper.py -o Sample01
python /path/to/MetaHopper/MetaHopper.py -o Sample01 -t 24 --memory 128
python /path/to/MetaHopper/MetaHopper.py --refresh-report Sample01
```

Existing output folders restore saved settings; repeated read flags are ignored. It reuses verified completed stages and retries unfinished work. An early failed run with no completed analysis can also be retried with its original command. Existing output folders continue automatically.

Old curation outputs containing `v2_run.json` and `initial/` remain resumable with their recorded layout. See [reuse details](https://metahopper.readthedocs.io/en/latest/resume/) and [reviewing bins](https://metahopper.readthedocs.io/en/latest/v2/#2-review-and-save-bins).

## phyloFlash failures

In a full analysis, phyloFlash requests its rich SPAdes/EMIRGE survey. If it fails, MetaHopper records the error, continues with QC/assembly, and shows the failure plus `intermediate_files/logs/phyloflash.log` in the PhyloFlash tab. This does not mark the SSU survey as successful.

With `--phyloflash-only`, a survey failure stops the command with a nonzero exit status.
