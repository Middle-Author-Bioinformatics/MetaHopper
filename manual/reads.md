# Read processing and assembly

## Read quality and fragment retention

MetaHopper uses fastp to remove adapters and low-quality sequence. Overlapping paired reads are merged into longer fragments, improving the sequence available for assembly. Passing unpaired reads are retained rather than discarded with their failed mates. Each fragment contributes only once.

Default quality filtering uses Q20, a maximum of 40% bases below Q20, and a minimum retained length of 50 bp. Merging requires at least 30 bp of overlap, at most five mismatches and at most 10% mismatches.

| Output in `qc/` | Contents |
| --- | --- |
| `qc.R1.fq.gz`, `qc.R2.fq.gz` | Retained unmerged read pairs |
| `qc.merged.fq.gz` | Merged fragments |
| `qc.orphan.R1.fq.gz`, `qc.orphan.R2.fq.gz` | Passing unpaired reads |
| `qc.single.fq.gz` | Combined merged and unpaired reads |
| `fastp.html` | Library quality and filtering statistics |

## Host and eukaryotic sequence depletion

In host-associated metagenomes, microbial DNA may constitute only a small proportion of the library. Removing host sequence can reduce assembly complexity and improve the computational efficiency of microbial genome recovery. MetaHopper supports two optional approaches before assembly, distinct from Tiara's classification of assembled contigs.

### Reference-guided host subtraction (Bowtie2)

When a host genome is available, align reads to that reference and retain reads that do not match. By default, a pair is removed if either mate matches the host. Use a carefully reviewed host reference: contaminating symbiont sequences in that reference can cause loss of microbial reads.

```bash
python MetaHopper-supervised.py \\
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \\
  -o Sample01 -c config.json -t 24 --memory 128 \\
  --host host.fasta
```

### Eukaryotic filtering with Kraken2 (experimental — under development)

Kraken2 assigns reads to taxonomic groups using reference-derived sequence signatures. Reads classified within Eukaryota are removed; unclassified reads and reads assigned outside Eukaryota are retained. Unlike host subtraction, this approach does not require a single host genome but depends on the breadth and quality of the reference database. Do not use it when eukaryotes are targets.

```bash
python MetaHopper-supervised.py \\
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \\
  -o Sample01 -c config.json -t 24 --memory 128 \\
  --kraken2-db /data/databases/kraken2
```

Use an instructor-prepared database with relevant host and microbial genomes. Neither filter can retrospectively remove contigs from a supplied assembly.

## Assembly and contig taxonomy

MEGAHIT constructs a de Bruijn graph from the retained reads and resolves paths into contigs. Contigs shorter than 1,000 bp are excluded by default. Assembly graphs retain connections that may help resolve fragmented microbial genomes.

Tiara predicts broad cellular origin using nucleotide composition. Prodigal predicts coding sequences, and DIAMOND searches a representative set of proteins against a taxonomic reference database. Taxonomic votes across proteins assign contigs at ranks from phylum to species. Coverage and sequence composition provide complementary evidence for genome binning.

High-coding-density contigs predicted as eukaryotic by Tiara receive a second taxonomic check by default. This is particularly relevant to divergent, reduced symbiont genomes. The rescue is not exhaustive; an audit of excluded contigs estimates potential microbial sequence loss. A search without Tiara (`--prefilter none`) is more expensive but may be appropriate when the audit indicates substantial loss.
