# Host subtraction and eukaryotic filtering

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
python MetaHopperV2.py \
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

The unsupervised workflow also offers `--host-keep-orphans` to rescue the unmapped mate of a host-positive pair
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
`${XDG_CACHE_HOME:-$HOME/.cache}/metahopper/host-index`. The unsupervised command
also accepts `--host-cache-dir /data/cache/metahopper-host` to share a cache across runs.
Builds are locked so concurrent samples cannot use an incomplete index. A cache
hit still hashes the supplied reference to verify its content.

Use a new output directory to preserve an earlier analysis. In the unsupervised
workflow, on `--resume RUN`,
changing the host or pairing policy invalidates host subtraction and affected
downstream results while compatible QC remains reusable. `--no-host` clears a
saved host reference; omitting `--host` on resume keeps the saved setting.
Supervised resume reuses the saved host and pairing settings; start a new run to change them.
If no reads remain, the run stops before assembly and leaves the summary for review.
Report regeneration uses saved results. Apply host subtraction during analysis.


## Eukaryotic filtering with Kraken2

Kraken2 filtering is **off by default**. Enable it with `--kraken2-db` in either
`MetaHopper.py` or `MetaHopperV2.py` for a new analysis:

```bash
python "$HOME/bin/MetaHopper/MetaHopperV2.py" \
  -1 /data/reads/Sample01_R1.fq.gz \
  -2 /data/reads/Sample01_R2.fq.gz \
  -o /data/project/Sample01_filtered \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 \
  --kraken2-db /absolute/path/to/kraken2_database \
  --rescue-eukarya --binning metabat2 comebin taxvamb
```

Replace the database path with a real installed database. A completed V1 import
inherits its original read processing; `--from-run` cannot apply a new preassembly
filter to an existing assembly. Use a new output directory for a filtered pilot.

### Prepare a database

Software is installed in [installation step 2](installation.md#2-install-all-tools).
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
guarantee against classification errors. The unsupervised command accepts confidence
values from 0 to 1; new supervised runs use the preset of 0.1.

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


### Add eukaryotic contigs for future runs

Use `helper_script/metahopper_kraken_db.py` after completing a sample analysis.
It combines the source database's full reference library with new eukaryotic
contigs and **builds a new database version**. Running jobs continue using their
original database. Future runs opt into the new version by its path.

#### Collect from a completed MetaHopper run

```bash
python "$HOME/bin/MetaHopper/helper_script/metahopper_kraken_db.py" \
  --from-run /data/project/Sample01 \
  --db "$HOME/databases/metahopper/kraken2_base" \
  -o "$HOME/databases/metahopper/kraken2_with_Sample01" \
  -c "$HOME/.config/metahopper/config.json" -t 24
```

Both one-shot and curation runs are supported, including curation runs created
with `--from-run`. The helper reads the original preliminary assembly and
classification table. It selects only contigs called **eukaryotic by both Tiara
and DIAMOND**, with at least 80% domain-vote support and 1,000 bp. These are
conservative selection rules, not proof of host origin. Contigs with bacterial,
archaeal, viral or unresolved domain calls are excluded. Missing analysis inputs
cause a clear error; Tiara-only calls are not silently treated as confirmed eukaryotes.

In particular, `excluded_tiara_eukarya_organelle.fasta` contains predicted calls
and organellar sequences, so the helper does not blindly add that entire file.
Inspect `qualifying_calls` and the selected sequences before relying on a new
reference set for biological conclusions.

#### Supply reviewed eukaryotic FASTA instead

For eukaryotic contigs reviewed separately, including older assemblies:

```bash
python "$HOME/bin/MetaHopper/helper_script/metahopper_kraken_db.py" \
  --euk-contigs /data/references/reviewed_euk_contigs.fasta \
  --db "$HOME/databases/metahopper/kraken2_with_Sample01" \
  -o "$HOME/databases/metahopper/kraken2_with_Sample02" \
  -c "$HOME/.config/metahopper/config.json" -t 24
```

Several FASTAs can follow `--euk-contigs`. Plain and gzip FASTA are accepted.
Only supply sequences you intend to treat as eukaryotic references: adding
symbiont contigs as eukaryotes can cause microbial reads to be removed later.

The helper assigns added sequences to **Eukaryota, taxid 2759**. It does not
invent host species names. It deduplicates its tracked additions across runs
and both DNA strands, retains the original prokaryotic references, preserves
reported k-mer/minimizer settings, checks that all original sequence/taxid mappings
survive the rebuild, and verifies that the rebuilt index contains
both eukaryotic and prokaryotic reference minimizers. It does not merge compiled
hash tables or append directly to an existing index.

#### Use and inspect the new version

For your next fresh analysis, add:

```text
--kraken2-db /full/path/to/kraken2_with_Sample02
```

Use the latest version as `--db` for the following extension. Existing runs do
not automatically switch databases or redo cleanup.

The output includes `build.log` and `_metahopper/`: the selected FASTA, cumulative
sequence/provenance table, selection counts, build parameters and inspection
reports. Adding references requires rebuilding the whole index. The helper uses
copy-on-write copies when the filesystem supports them, otherwise real copies;
allow space for the reference library and new index. It never uses writable hard
links into the old database. A failed build remains under `OUTPUT.building` with
its logs and a failed status; the requested output path is published only after
verification. Rename/remove the failed build folder before retrying that output.

Test the new database on a separate pilot. Compare removed/retained read counts
and microbial recovery before adopting it for all samples. Do not use improved
performance on the sample used to build the reference as an independent accuracy test.
