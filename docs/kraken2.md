# Remove eukaryotic reads before assembly

Kraken2 filtering is **off by default**. Enable it with `--kraken2-db` in either
`MetaHopper.py` or `MetaHopperV2.py` for a new analysis:

```bash
python /home/arkady.garber/bin/MetaHopper/MetaHopperV2.py \
  -1 /home/arkady.garber/Aphrophora/reads/APH_AS_37_R1.fq.gz \
  -2 /home/arkady.garber/Aphrophora/reads/APH_AS_37_R2.fq.gz \
  -o /home/arkady.garber/Aphrophora/v2_tests/APH_AS_37 \
  -c /home/arkady.garber/.config/metahopper/config.v2.json \
  -t 24 --memory 128 \
  --kraken2-db /absolute/path/to/kraken2_database \
  --kraken2-confidence 0.1 \
  --rescue-eukarya --binning metabat2 comebin taxvamb --binning-device cpu
```

Replace the database path with a real installed database. A completed V1 import
inherits its original read processing; `--from-run` cannot apply a new preassembly
filter to an existing assembly. Use a new output directory for a filtered pilot.

## Software and database

Install the classifier in its own environment, then add its launcher to `tools`
in your MetaHopper configuration:

```bash
mamba create -y -n mh-kraken2 --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda kraken2
```

```json
"kraken2": ["conda", "run", "--no-capture-output", "-n", "mh-kraken2", "kraken2"]
```

The database directory needs `hash.k2d`, `opts.k2d` and `taxo.k2d`. It must use
NCBI taxonomy and contain Eukaryota plus Bacteria or Archaea. Include relevant host
genomes: a database containing only human eukaryotic sequences is unlikely to
remove most reads from an insect host. A database's size alone does not establish
its host coverage. Metadata such as `inspect.txt` and `library_report.tsv` can help
identify what it contains. Use the Kraken2 database files from one database build;
do not combine index files from different downloads.

See the [upstream Kraken2 manual](https://github.com/DerrickWood/kraken2/blob/master/docs/MANUAL.markdown)
for database construction and classification parameters. A large database needs
substantial memory and may be limited by storage speed.

## What is kept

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

## Outputs, reuse and timing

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
