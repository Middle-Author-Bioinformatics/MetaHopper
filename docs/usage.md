# Running an analysis

For the revised concise workflow, read [Running MetaHopper](manual/analysis.md).
The detailed examples below cover additional input and reuse options.

Activate `metahopper-lean`. Use one pair of FASTQ files and a **new output directory**
per sample. Reads remain required even when you supply an existing assembly.
The examples use placeholder `/data/` paths; replace them with your own full paths.

Both commands use the same definitions for shared options. Print the complete
supported option reference with:

```bash
python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" --help_all
```

`-h`, `--help`, `--help_all` and `--help-all` print the same complete help in both
commands. Shared read QC, assembly, filtering, taxonomy and BinaRena settings have
the same names and meanings. Workflow-only options are grouped separately;
unsupported options are rejected instead of silently forwarded or ignored.
Shared initial-analysis options apply to new supervised runs from reads;
`--resume` and `--from-run` reuse saved settings. Help does not
require reads, configuration files or databases and does not start an analysis.

## Generate bins and the review report

After [installation](installation.md):

```bash
conda activate metahopper-lean

python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" \
  -1 /data/reads/Sample01_R1.fq.gz \
  -2 /data/reads/Sample01_R2.fq.gz \
  -o /data/project/Sample01 \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 --rescue-eukarya \
  --binning metabat2 comebin taxvamb
```

This runs read QC, MEGAHIT, taxonomy and candidate binning, then
writes `metahopper_report.html` and **stops for manual review**. It does not run
bin expansion, Bakta or PathwayGenie. `--memory` is in GB; it is a tool setting,
not an operating-system memory limit.

Taxonomic bins are saved at six ranks, from phylum to species. Add `--checkm`
to assess prokaryotic genus bins and additional bin sets with QUAST and CheckM
before the report opens; candidate quality assessment is optional. MetaBAT2 runs
three presets. COMEbin and TaxVAMB also run on CPUs. All three are the default;
`--binning metabat2` selects only MetaBAT2, and `--binning none` selects taxonomy only.
New supervised runs use CPU binning.
Do not add the one-shot workflow's `--annotate`, `--pathways` or
`--ranks` flags to this command.

`--rescue-eukarya` is the single rescue option and remains enabled by default.
High-coding-density Tiara exclusions receive a second taxonomic check, and
sampled removed contigs supported as Bacteria or Archaea are retained. The
coding-density threshold and existing 2% audit sampling are internal settings.
Rescue acts after assembly and cannot recover reads
already removed by preassembly cleanup.

Next: [review bins and export assignments](v2.md#2-review-and-save-bins).
For host-heavy samples, [optional Kraken2 cleanup](host-filtering.md) can remove
classified eukaryotic reads before MEGAHIT. A known host FASTA can instead be
supplied with `--host /data/references/host.fna.gz`.

## Supply an existing assembly

Use the same V2 command with these additional options:

```text
--assembly /data/assemblies/Sample01.fasta
--assembly-graph /data/assemblies/Sample01.gfa
```

The matching graph is optional; reads are still required for QC and coverage.
The FASTA replaces the MEGAHIT step. Supplying an existing assembly does not
apply new read cleanup retrospectively to that assembly.

## Reuse a completed one-shot run

```bash
python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" \
  --from-run /data/project/Sample01_onepass \
  -o /data/project/Sample01_curated \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128
```

This reuses preliminary assembly, taxonomy, coverage and plot coordinates.
It does not repeat QC, MEGAHIT or DIAMOND. Binning still needs its own sorted
coverage mapping, followed by optional candidate quality assessment when `--checkm`
is supplied. Keep the full source
run, including retained QC reads, available. The source is not modified.

## Continue or refresh a curation run

Continue an interrupted analysis:

```bash
python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" --resume /data/project/Sample01
```


Use `--resume` for an existing V2 output directory. Changed inputs, binning methods
or cleanup settings need a new output directory. See the [workflow guide](v2.md)
for the next stage and [resume details](resume.md) for the one-shot workflow.

## One-shot workflow with MetaHopper-unsupervised.py

The existing command and defaults are unchanged. This route performs guarded
reassembly during the initial run and can add annotation using explicit flags.
The following sections describe **MetaHopper-unsupervised.py**, rather than the curation step above.

Run from the complete checkout with the `metahopper-lean` environment active.
`MetaHopper-unsupervised.py` is case-sensitive on Linux. Commands below assume the optional
environments and databases in [installation](installation.md) and
[configuration](configuration.md) have been prepared.

### Paired short reads

```bash
python MetaHopper-unsupervised.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128
```

This enables Tiara, phyloFlash, guarded reassembly and endosymbiont inspection
by default. CheckM, Bakta and PathwayGenie are opt-in. `--memory` is in GB and
is a pipeline/tool setting, not an operating-system memory limit.

For a reduced workflow using only the base environment and NR/taxdump:

```bash
python MetaHopper-unsupervised.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128 \
  --prefilter none --skip-phyloflash --skip-reassembly --inspect off
```

Disabling Tiara changes which contigs are searched. This example still filters
short contigs and configured excluded kingdoms. Supply a single-end input with
`-1` alone; the main workflow always needs reads, including when an assembly is
supplied. Run the main CLI once per library and give each sample its own output directory.

### Subtract host reads

Add `--host /data/references/host.fna.gz` to filter QC reads before MEGAHIT.
Either mate mapping removes the whole pair. Use a curated host-only reference,
particularly when studying symbionts. See [host subtraction](host-filtering.md)
for cache settings, output counts and resume behavior.

### Existing assembly and matching graph

```bash
python MetaHopper-unsupervised.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --assembly assembly.fasta --assembly-graph assembly.gfa.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128
```

`--assembly` skips MEGAHIT. `--assembly-graph` requires the matching assembly and
accepts GFA1, plain or gzip. It is copied into the run for later review. Reads
are still used for QC, coverage and read recruitment. FASTA alone cannot supply
assembly connections. See [graph sources and mappings](graphs.md#graph-sources-and-mappings).

### Add quality and functional analysis

Append any of these options to a new analysis or an explicit resume:

```bash
python MetaHopper-unsupervised.py --resume /data/project/Sample01 \
  -c /data/config/metahopper.json -t 24 \
  --checkm --annotate bakta --annotation-rank genus \
  --pathways pathwaygenie --pathway-rank genus --pathway-jobs 3
```

This enables real extra analyses and can take substantial time. Verified
upstream stages are reused; stages without a compatible completion proof may
run again. To operate strictly on saved final bins, use the standalone modules
or [existing-final postprocessing](backend.md#add-analysis-to-saved-final-bins).

### Workflow and defaults

The default partitions are phylum, class, order, family, genus and species. Bins
without sufficient rank resolution receive higher-rank fallback names; small
bins merge upward. Reassembly uses genus by default. The candidate must retain
at least 95% of original sequence at 95% identity, have 95-125% of original total
length, and reduce contig count by at least 10% or increase N50 by at least 20%.
Otherwise original contigs are kept. Final taxonomy is inherited rather than
searched again with DIAMOND.

The classification search uses up to 10 evenly spaced ORFs per contig by default.
It is a taxonomic sample, not exhaustive annotation; Bakta and PathwayGenie
perform their own gene analysis. Composition is exported for manual curation,
not automatic coverage/GC/k-mer bin splitting.

`--rescue-eukarya` allows high-coding-density Tiara eukaryotic calls to enter
the taxonomic search. It is not a eukaryotic gene-annotation pipeline.

See [command defaults](reference.md), [resume and reuse](resume.md), and
[server use and local reports](backend.md).
