# Downstream genome analysis

Run the examples from the shared MetaHopper `helper_script` directory. Use the actual paths to your data and configuration.

## Recover sequences from exported TSVs

Convert saved bin assignments into a ZIP containing one FASTA per bin. Use the exact assembly catalogue from which the contigs were selected.

```bash
python metahopper_export.py \\
  --bins saved_bins.tsv \\
  --assembly Sample01/initial/final/assembly/consolidated_contigs.fasta \\
  -o bins.zip
unzip bins.zip -d genomes
```

An ordered assembly-graph path can also be exported as a sequence, respecting segment orientation and overlap.

```bash
python metahopper_export.py \\
  --path graph_path.tsv --gfa assembly.gfa \\
  --assembly assembly.fasta -o graph_path.fasta
```

For the unsupervised workflow, the consolidated catalogue is under `final/assembly/` rather than `initial/final/assembly/`.

## Genome expansion

Fragmentation of metagenome-assembled genomes reflects uneven sequencing coverage, repeat regions and strain variation. Targeted read recruitment reduces assembly complexity by concentrating reads associated with the selected microbial genome.

```bash
python metahopper_expand.py \\
  -i Sample01 --bins saved_bins.tsv \\
  -o Sample01_expanded -c config.json -t 24 --memory 128
```

Expansion uses the original supervised run and its matching contigs. Reads are recruited competitively against the preliminary assembly. Three Unicycler strategies (conservative, normal and bold) are evaluated using the same recruited read pool (up to 200× coverage).

Candidates must retain at least 95% of the seed sequence at 95% identity, have 0.95–1.25 times the seed length, and improve contiguity without losing more than one percentage point of CheckM completeness or increasing contamination by more than one percentage point. The original seed is retained if no candidate passes. These criteria reduce, but do not eliminate, the risk of chimeric joins.

The expanded genome FASTAs are in `Sample01_expanded/final/bins/curated/`. Use `--skip-annotation` to perform expansion and quality assessment only.

## Genome quality assessment

CheckM estimates completeness and contamination using lineage-associated marker genes. QUAST describes assembly size, fragmentation and contiguity. Reduced symbionts may naturally lack conserved markers, so interpret marker estimates alongside genomic context and expected genome size.

```bash
python metahopper_qc.py --bins-dir genomes \\
  -o analysis -c config.json -t 24 --memory 128
```

The standalone modules accept one uncompressed FASTA per genome (.fa, .fna or .fasta) and share an output directory for unchanged input genomes. They do not require FASTQ reads.

| Metric | Interpretation |
| --- | --- |
| Completeness | Fraction of expected lineage markers recovered |
| Contamination | Excess marker copies, a proxy for mixed genomic content |
| Total length | Cumulative assembled sequence |
| N50 | Length at which contigs of that size or larger account for half of the assembly |
| Contig count | Degree of assembly fragmentation |

Quality results are in `analysis/quality/quality.tsv`.

## Structural and functional annotation with Bakta

Bakta predicts coding sequences, RNA genes and other genomic features and assigns functions using curated reference data. These annotations provide the foundation for investigating genome reduction, functional specialization and metabolic complementarity.

```bash
python metahopper_annotate.py --bins-dir genomes \\
  -o analysis -c config.json -t 24 --assume-bacterial
```

Use this option for bacterial genomes only. To annotate an existing unsupervised run instead:

```bash
python metahopper_annotate.py -i Sample01_unsupervised \\
  -c config.json --rank genus --bin-set final -t 24
```

The correct genetic code is particularly important for symbionts. For example, some lineages use translation table 4, in which UGA encodes tryptophan rather than a stop codon. Use `--translation-table 4` only when supported by the organism's biology; a mixed set may require per-bin metadata.

| Output in each Bakta directory | Contents |
| --- | --- |
| `.gbff` | Annotated genome (GenBank) |
| `.gff3` | Genomic feature coordinates |
| `.faa` | Predicted protein sequences |
| `.ffn` | Feature nucleotide sequences |
| `.tsv` | Feature annotation table |

Standalone annotations are under `analysis/final/annotation/curated/`.

## Metabolic reconstruction with PathwayGenie

PathwayGenie uses profile hidden Markov models (HMMs) to identify homologs of enzymes and other proteins associated with selected pathways. Its independent Prodigal/HMMER search complements general gene annotations, especially when gene names vary across organisms.

```bash
python metahopper_pathways.py run --bins-dir genomes \\
  -o analysis -c config.json -t 24 -j 1
```

For saved genus bins in an unsupervised run:

```bash
python metahopper_pathways.py run -i Sample01_unsupervised \\
  -c config.json --rank genus --bin-set final -t 24 -j 1
```

A pathway score describes evidence for the assayed components, not the activity of the pathway. A missing HMM hit may reflect true loss, incomplete assembly, divergent homologs or gene-prediction limitations. Genomic neighborhoods provide additional context but do not establish transcription or metabolite exchange.

| Output | Contents |
| --- | --- |
| `pathway_heatmap.csv` | Percentage of scored components supported |
| `pathway_status.csv` | Pathway panel status |
| `route_status.csv` | Evidence for conventional reaction sets |
| `accepted_hits.csv`, `review_hits.csv` | Supported and ambiguous protein hits |
| `component_evidence.long.csv` | Evidence for individual components |
| `neighborhoods.csv`, `operon_candidates.csv` | Same-contig gene context |

Standalone results are under `analysis/final/pathways/curated/`.

## Comparative gene content

Comparisons across related symbiont genomes can reveal conserved functions, lineage-specific gene loss and complementary biosynthetic capacities. MetaHopper generates gene-content matrices from saved CheckM, Bakta and PathwayGenie analyses.

```bash
python metahopper_gene_content.py \\
  --source /data/project -o Symbiont_gene_content
```

The default cohort includes named genera with a saved completeness score greater than 20% in at least one sample. The annotation-based view uses gene names and recorded pseudogene flags; the HMM view uses evidence for assayed pathway components. The exporter checks for missing or stale analyses before generating a matrix.

Unrecovered genomes and unavailable analyses are distinguished from genes not detected in an assessed genome. A gene-content comparison does not independently prove gene loss or metabolic exchange.

Outputs include an interactive HTML matrix, editable SVG figures and TSV tables of per-cell evidence. Use the HMM and annotation views together to identify patterns worth investigating.
