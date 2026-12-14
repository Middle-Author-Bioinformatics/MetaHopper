# Running an analysis

Activate `metahopper-lean`. Use one pair of FASTQ files and a **new output directory**
per sample. Reads remain required even when you supply an existing assembly.
The examples use placeholder `/data/` paths; replace them with your own full paths.

## Generate bins and the review report

After [installation](https://metahopper.readthedocs.io/en/latest/installation/):

```bash
conda activate metahopper-lean

python "$HOME/bin/MetaHopper/MetaHopperV2.py" \
  -1 /data/reads/Sample01_R1.fq.gz \
  -2 /data/reads/Sample01_R2.fq.gz \
  -o /data/project/Sample01 \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 --rescue-eukarya \
  --binning metabat2 comebin taxvamb --binning-device cpu
```

This runs read QC, MEGAHIT, taxonomy, candidate binning, QUAST and CheckM, then
writes `metahopper_report.html` and **stops for manual review**. It does not run
bin expansion, Bakta or PathwayGenie. `--memory` is in GB; it is a tool setting,
not an operating-system memory limit.

Taxonomic bins are saved at six ranks, from phylum to species. The genus bins
and additional prokaryotic bin sets receive quality assessment. MetaBAT2 runs
three presets. COMEbin and TaxVAMB also run on CPUs. All three are the default;
`--binning metabat2` selects only MetaBAT2, and `--binning none` selects taxonomy only.
Do not add the one-shot workflow's `--checkm`, `--annotate`, `--pathways` or
`--ranks` flags to this command.

`--rescue-eukarya` gives high-coding-density contigs predicted as eukaryotic by
Tiara a second taxonomic check. It acts after assembly and cannot recover reads
already removed by preassembly cleanup.

Next: [review bins and export assignments](https://metahopper.readthedocs.io/en/latest/v2/#2-review-and-save-bins).
For host-heavy samples, [optional Kraken2 cleanup](https://metahopper.readthedocs.io/en/latest/host-filtering/) can remove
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
python "$HOME/bin/MetaHopper/MetaHopperV2.py" \
  --from-run /data/project/Sample01_onepass \
  -o /data/project/Sample01_curated \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 --binning-device cpu
```

This reuses preliminary assembly, taxonomy, coverage and plot coordinates.
It does not repeat QC, MEGAHIT or DIAMOND. Binning still needs its own sorted
coverage mapping, followed by candidate quality assessment. Keep the full source
run, including retained QC reads, available. The source is not modified.

## Continue or refresh a curation run

Continue an interrupted analysis:

```bash
python "$HOME/bin/MetaHopper/MetaHopperV2.py" --resume /data/project/Sample01
```

Refresh only the HTML after a software update:

```bash
python "$HOME/bin/MetaHopper/MetaHopperV2.py" --refresh-report /data/project/Sample01
```

Use `--resume` for an existing V2 output directory. Changed inputs, binning methods
or cleanup settings need a new output directory. See the [workflow guide](https://metahopper.readthedocs.io/en/latest/v2/)
for the next stage and [resume details](https://metahopper.readthedocs.io/en/latest/resume/) for the one-shot workflow.

## One-shot workflow with MetaHopper.py

The existing command and defaults are unchanged. This route performs guarded
reassembly during the initial run and can add annotation using explicit flags.
The following sections describe **MetaHopper.py**, rather than the curation step above.

Run from the complete checkout with the `metahopper-lean` environment active.
`MetaHopper.py` is case-sensitive on Linux. Commands below assume the optional
environments and databases in [installation](https://metahopper.readthedocs.io/en/latest/installation/) and
[configuration](https://metahopper.readthedocs.io/en/latest/configuration/) have been prepared.

### Paired short reads

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128
```

This enables Tiara, phyloFlash, guarded reassembly and endosymbiont inspection
by default. CheckM, Bakta and PathwayGenie are opt-in. `--memory` is in GB and
is a pipeline/tool setting, not an operating-system memory limit.

For a reduced workflow using only the base environment and NR/taxdump:

```bash
python MetaHopper.py \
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
By default, either mate mapping removes the whole pair; `--host-keep-orphans`
rescues an unmapped mate as a single read. Use a curated host-only reference,
particularly when studying symbionts. See [host subtraction](https://metahopper.readthedocs.io/en/latest/host-filtering/)
for cache settings, output counts and resume behavior.

### Existing assembly and matching graph

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --assembly assembly.fasta --assembly-graph assembly.gfa.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01 \
  -t 24 --memory 128
```

`--assembly` skips MEGAHIT. `--assembly-graph` requires the matching assembly and
accepts GFA1, plain or gzip. It is copied into the run for later review. Reads
are still used for QC, coverage and read recruitment. FASTA alone cannot supply
assembly connections. See [graph sources and mappings](https://metahopper.readthedocs.io/en/latest/graphs/#graph-sources-and-mappings).

### Add quality and functional analysis

Append any of these options to a new analysis or an explicit resume:

```bash
python MetaHopper.py --resume /data/project/Sample01 \
  -c /data/config/metahopper.json -t 24 \
  --checkm --annotate bakta --annotation-rank genus \
  --pathways pathwaygenie --pathway-rank genus --pathway-jobs 3
```

This enables real extra analyses and can take substantial time. Verified
upstream stages are reused; stages without a compatible completion proof may
run again. To operate strictly on saved final bins, use the standalone modules
or [existing-final postprocessing](https://metahopper.readthedocs.io/en/latest/backend/#add-analysis-to-saved-final-bins).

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

See [command defaults](https://metahopper.readthedocs.io/en/latest/reference/), [resume and reuse](https://metahopper.readthedocs.io/en/latest/resume/), and
[server use and local reports](https://metahopper.readthedocs.io/en/latest/backend/).
