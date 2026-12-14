# Read processing and assembly

MetaHopper uses fastp for read QC and MEGAHIT for assembly. Passing merged reads and QC orphans are retained.

Two optional mechanisms reduce eukaryotic reads before assembly:

| Method | Option | Purpose |
| --- | --- | --- |
| Host subtraction | `--host host.fna.gz` | Remove reads matching a known host reference |
| Kraken2 filtering | `--kraken2-db /path/to/db` | Remove reads classified as eukaryotic |

Both may be used together. Kraken2 retains unclassified reads; use a database with relevant host and microbial references. Leave broad eukaryotic filtering disabled if eukaryotes are targets.

Tiara classifies assembled contigs. DIAMOND protein searches support taxonomic binning. `--rescue-eukarya` gives high-coding-density contigs predicted as eukaryotic a second taxonomic check.

See [filtering options](https://metahopper.readthedocs.io/en/latest/host-filtering/).
