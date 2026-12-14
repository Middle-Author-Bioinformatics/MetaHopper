# Read processing and assembly


MetaHopper 1.225 uses fastp to trim adapters/low-quality tails, merge supported
paired-read overlaps and retain passing orphan reads. A fragment that fails the
quality filter is still rejected. Maximizing usable data does not mean disabling
quality checks or forcing non-overlapping mates to merge.

| Output stream | Contents | Downstream use |
| --- | --- | --- |
| `qc/qc.R1.fq.gz`, `qc/qc.R2.fq.gz` | Passing pairs that were not merged | Paired input to MEGAHIT, BWA, Unicycler and inspection |
| `qc/qc.merged.fq.gz` | One sequence per successfully merged fragment | Combined into the single-read stream |
| `qc/qc.orphan.R1.fq.gz`, `qc/qc.orphan.R2.fq.gz` | Passing mates whose partner failed QC | Combined into the single-read stream |
| `qc/qc.single.fq.gz` | Merged fragments plus passing orphans | Single input alongside the paired files |
| `qc/read_manifest.json` | Counts/bases by source stream and retained input-read accounting | Audit of what was retained and how it was used |

Each input fragment is used once: a merged fragment replaces both mates; the
original mates are not also supplied as paired reads. Single reads never acquire
invented mates. Unmerged pairs retain their pairing. Empty streams are omitted
from downstream command lines, so even a dataset with all pairs merged can run.
All retained streams are mapped competitively against the same whole assembly;
depth is combined and covered positions are unioned across streams.

Defaults retain Q20-based filtering, at most 40% bases below Q20, and Q20 right-tail
trimming. The minimum retained read/merged-fragment length is **50 bp**. Overlap
merging requires at least 30 bp, at most 5 mismatches and at most 10% mismatches.
These are processing defaults, not universal settings for every library. The
fastp HTML/JSON and read manifest remain in the run and portable delivery.

Use `--qc-min-length 75` to restore the previous length threshold. Use
`--no-merge-reads` to keep all passing pairs unmerged; passing orphans are still
retained. Review fastp's adapter/quality profiles for each sequencing library.
Ambiguous/unmapped reads can be retained through QC and contribute to assembly
without qualifying for stringent bin-specific recruitment. Reassembly coverage
downsampling remains separately controlled by `--target-coverage` (default 200×).

The design follows the disjoint paired/merged/orphan streams in Tortuga's
[legacy Trimmomatic/FLASH QC script](https://github.com/Middle-Author-Bioinformatics/Tortuga/blob/main/legacy/QC_reads.sh).
Tortuga's current main pipeline instead uses a simpler fastp paired workflow;
MetaHopper uses fastp's supported merging/orphan outputs directly rather than
adding FLASH/Trimmomatic dependencies. See [fastp](https://github.com/OpenGene/fastp)
for its filtering and merging semantics.

## Existing runs

Refreshing HTML or making a ZIP does **not** rerun QC or change assemblies.
Existing assemblies therefore do not acquire reads that were previously lost.
To incorporate the new retention policy, rerun analysis from the original reads,
preferably into a new output directory so the previous deliverable stays intact.
Resuming with the new policy invalidates incompatible QC and dependent stages;
it is not a presentation-only refresh. A supplied assembly is retained as the
assembly input, while read-dependent mapping/reassembly stages must be refreshed.



MetaHopper offers two complementary ways to reduce eukaryotic sequence before assembly and simplify microbial binning. Both are optional and can be used together.

- **Host subtraction (Bowtie2):** removes reads matching a supplied host genome.
- **Eukaryotic filtering (Kraken2):** removes reads classified as eukaryotic using a taxonomic reference database, even when a specific host genome is unavailable.

Both act on reads before assembly; Tiara acts on assembled contigs afterward. Neither guarantees that retained reads are microbial.

## Host subtraction

Use a curated host FASTA when host DNA dominates the library. MetaHopper aligns
post-QC reads to that reference with Bowtie2 and sends the retained reads to
MEGAHIT and subsequent coverage, recruitment, reassembly and inspection stages.
Host subtraction is **off unless `--host` is supplied**. Bowtie2 is already in the
base environment; provide your own host reference, with no extra database download.

```bash
python MetaHopper-supervised.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --host /data/references/host.fna.gz \
  -c /data/config/metahopper.json -o /data/project/Sample01-hostfiltered \
  -t 24 --memory 128 --binning-device cpu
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

`--host-keep-orphans` instead rescues the unmapped mate of a host-positive pair
as a single read. This improves retention but can retain host sequence that the
reference fails to represent. It does not rescue a mate that itself aligns.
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
`${XDG_CACHE_HOME:-$HOME/.cache}/metahopper/host-index`. Set
`--host-cache-dir /data/cache/metahopper-host` to share a cache across runs.
Builds are locked so concurrent samples cannot use an incomplete index. A cache
hit still hashes the supplied reference to verify its content.

Use a new output directory to preserve an earlier analysis. On `--resume RUN`,
changing the host or pairing policy invalidates host subtraction and affected
downstream results while compatible QC remains reusable. `--no-host` clears a
saved host reference; omitting `--host` on resume keeps the saved setting.
If no reads remain, the run stops before assembly and leaves the summary for review.
Report regeneration uses saved results. Apply host subtraction during analysis.


## Eukaryotic filtering with Kraken2

Kraken2 filtering is **off by default**. Enable it with `--kraken2-db` in either
`MetaHopper-unsupervised.py` or `MetaHopper-supervised.py` for a new analysis:

```bash
python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" \
  -1 /data/reads/Sample01_R1.fq.gz \
  -2 /data/reads/Sample01_R2.fq.gz \
  -o /data/project/Sample01_filtered \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 \
  --kraken2-db /absolute/path/to/kraken2_database \
  --kraken2-confidence 0.1 \
  --rescue-eukarya --binning metabat2 comebin taxvamb --binning-device cpu
```

Replace the database path with a real installed database. A completed V1 import
inherits its original read processing; `--from-run` cannot apply a new preassembly
filter to an existing assembly. Use a new output directory for a filtered pilot.

### Prepare a database

Software is installed in [installation step 2](https://metahopper.readthedocs.io/en/latest/installation/#2-install-all-tools).
The config helper writes the `kraken2`, `kraken2-build` and `kraken2-inspect`
launchers. **The database is separate from the software.** Supply its full path
with `--kraken2-db` when you want cleanup; leave that flag out otherwise.

Use an NCBI-taxonomy DNA database containing relevant eukaryotic genomes and
Bacteria/Archaea. It needs `hash.k2d`, `opts.k2d` and `taxo.k2d` from the same
build. For insect samples, check that relevant insect/host sequences are present;
a human-only animal reference will miss much of the insect host.

For a teaching session, use an instructor-prepared database. Administrators can
build a standard reference once:

```bash
conda run --no-capture-output -n mh-kraken2 kraken2-build \
  --standard --db "$HOME/databases/metahopper/kraken2_base" \
  --threads 24 --use-ftp
```

This can require substantial disk, RAM and download time. The standard library
includes prokaryotes and human, rather than broad insect-host coverage. Extend it
with reviewed host/eukaryotic references using the helper below before expecting
insect-host depletion. Keep `library/`, `taxonomy/` and `seqid2taxid.map` for later rebuilding;
`kraken2-build --clean` removes build material needed for future extensions.
A downloaded database containing only compiled `.k2d` files can classify reads,
but cannot be extended without its original reference library and taxonomy.

[Kraken2's manual](https://github.com/DerrickWood/kraken2/blob/master/docs/MANUAL.markdown)
describes custom database construction and reference downloads.

### What is kept

The order is read QC, optional host-FASTA subtraction, optional Kraken2 depletion,
then MEGAHIT. Tiara and DIAMOND still analyze the retained assembly afterward.

Only fragments classified within **Eukaryota (taxid 2759 and descendants)** are
removed. All non-eukaryotic and unclassified fragments are retained. This removes
fungi and protists as well as animal hosts; leave it disabled when those are targets.

Paired FASTQs are classified together using Kraken2's combined paired-fragment
assignment. Both mates are retained or removed together. Passing merged fragments
and QC orphans are classified as single records. Input order, identifiers and read
counts are checked while writing the retained FASTQs. The confidence default of
0.1 and minimum three hit groups are MetaHopper's filter settings; they are not a
guarantee against classification errors. Confidence is configurable from 0 to 1.

All subsequent assembly, coverage, recruitment and expansion steps use the same
retained streams. No passing single-read stream is silently omitted.

### Outputs, reuse and timing

`kraken_filter/summary.json` records the database file identities, settings,
retained/removed counts and filtering duration. The folder also contains retained
paired/single FASTQs, a standard Kraken report per input stream, and per-fragment
classifications. The taxonomy subtree is read from Kraken's own report, avoiding
an unrelated NR taxdump version. Database/report errors stop the stage.

Completed filtering is reused only when its inputs, settings, database files and
output fingerprints match. V2 binning and later expansion use these filtered
reads too. V1 can disable a previously configured filter with `--no-kraken2` on
resume; changing read processing invalidates dependent results.

Removing a large host fraction may reduce MEGAHIT time and memory substantially,
but classification and FASTQ writing add work. Compare removal counts, assembly
runtime and retained microbial markers/coverage in a separate pilot before
estimating the time for all libraries. No fixed speedup is assumed.


