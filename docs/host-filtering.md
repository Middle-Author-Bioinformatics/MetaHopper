# Host subtraction and eukaryotic filtering

`--host` subtracts post-QC reads matching a host reference. `--trusted-contigs` instead selects raw reads matching a positive reference before QC. Both leave phyloFlash surveying the full raw library. Tiara acts on assembled contigs. `--kraken2-db` enables an optional taxonomic profile; it does not remove reads.

## Host subtraction

Use a curated host FASTA when host DNA dominates the library. MetaHopper aligns
post-QC reads to that reference with Bowtie2 and sends the retained reads to
MEGAHIT and subsequent coverage, recruitment, reassembly and inspection stages.
Host subtraction is **off unless `--host` is supplied**. Bowtie2 is already in the
base environment; provide your own host reference, with no extra database download.

```bash
python MetaHopper.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --host /data/references/host.fna.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01-hostfiltered \
  -t 24 --memory 128
```

## What is retained

Filtering happens **after trimming/overlap merging and before assembly**. Paired,
merged and passing-orphan streams remain disjoint; no read is duplicated.

| Post-QC input | Default action |
| --- | --- |
| Neither mate aligns to the host | Keep the pair |
| Either mate aligns to the host | Remove both mates |
| Merged fragment or single/orphan read aligns | Remove that record |
| Merged fragment or single/orphan read does not align | Keep as a single read |

Mapped reads are removed even with MAPQ 0; discordant host alignments also count.
The aligner uses end-to-end, very-sensitive mode. Divergent or partly host-derived
reads can remain, so this is depletion against one reference, not proof of microbial
origin or removal of all eukaryotic reads.

**Keep symbiont sequences out of the host FASTA.** Host assemblies can contain
bacterial contamination or integrated bacterial sequence; using those regions
can remove reads from organisms you intend to study. Include nuclear and, if
appropriate, organellar host sequence, after reviewing its provenance. A related
host reference may remove fewer reads than a reference from the sampled species.

Subtraction adds mapping time. It can reduce MEGAHIT's time and memory when a
substantial fraction of reads matches the host; total runtime is not guaranteed
to decrease. phyloFlash retains its earlier raw-read survey. With `--assembly`,
MEGAHIT is skipped: subtraction affects downstream reads and does not remove
contigs from the supplied assembly.

### Host subtraction outputs, cache and reruns

- `host_filter/retained.R1.fq.gz`, `retained.R2.fq.gz`, `retained.single.fq.gz`:
  filtered streams. Original inputs and QC outputs are retained.
- `host_filter/summary.json`: reference SHA-256, pairing policy and input,
  aligned, removed and retained counts. Counts are post-QC records; a merged
  fragment counts once. The report's run information and portable ZIP include
  this summary, without including the host genome, indexes or filtered FASTQs.
- `logs/host_index.log`, `logs/host_filter_lane*.log`: indexing/alignment logs.

The content-keyed index cache defaults to
`${XDG_CACHE_HOME:-$HOME/.cache}/metahopper/host-index`.
Builds are locked so concurrent samples cannot use an incomplete index. A cache
hit still hashes the supplied reference to verify its content.

Use a new output directory for a different host reference. Resume retains the saved host and pairing settings unless explicitly changed; changed inputs invalidate affected stages. If no reads remain, the pipeline stops before assembly and preserves its summary.

## Kraken2 profiling

Supply a full path to an existing preformatted database:

```text
--kraken2-db /absolute/path/to/kraken2_database
```

The directory must contain matching `hash.k2d`, `opts.k2d` and `taxo.k2d` files. MetaHopper writes the classification/report files plus a Krona-style HTML, visible in its own report tab. No database is automatically downloaded or built during a run.

### Prepare a database

Use an instructor-prepared database with all three compiled .k2d files. Database creation is an administrator task; the classifier executable and database are separate installations. See [configuration](configuration.md).

## Tiara and coding density

Tiara labels assembled contigs. Prokaryotic predictions go to DIAMOND regardless of coding density. Excluded/unknown contigs with coding density above 40% are searched too. Approximately 2% of removed contigs with predicted genes are audited; sampled contigs supported as Bacteria or Archaea are rescued. `--rescue-eukarya` is enabled by default. `--prefilter none` searches more broadly without the Tiara prefilter.
