# Running an analysis

Use `MetaHopper-supervised.py --help` or `MetaHopper-unsupervised.py --help` for
the complete supported options. `--help_all` prints the same help. Both commands
share one definition of input, QC, filtering, taxonomy and BinaRena options;
options specific to one workflow are grouped explicitly.

## Supervised workflow

The supervised workflow generates candidate genomes for manual review. Taxonomic partitions use protein homology, while MetaBAT2, COMEbin and TaxVAMB provide complementary evidence based on coverage and sequence composition. The workflow writes an interactive HTML report and stops; it does not automatically expand or annotate the candidate bins.

```bash
python MetaHopper-supervised.py \
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  -o Sample01 -c config.json -t 24 --memory 128
```

The default binning methods are MetaBAT2, COMEbin and TaxVAMB. MetaBAT2 runs three parameter presets to explore alternative clustering boundaries:

| Preset | maxP | minS | maxEdges |
| --- | ---: | ---: | ---: |
| Sensitive | 99 | 50 | 400 |
| Standard | 95 | 60 | 200 |
| Specific | 90 | 75 | 100 |

These settings alter candidate membership; they are not rankings of genome quality. Use `--binning metabat2` for MetaBAT2 alone or `--binning none` for taxonomic partitions alone. Add `--checkm` to assess candidate bins with CheckM and QUAST before the report is generated, or assess selected genomes later.

### Supply an existing assembly

```bash
python MetaHopper-supervised.py \
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  --assembly assembly.fasta --assembly-graph assembly.gfa \
  -o Sample01 -c config.json -t 24 --memory 128
```

A compatible precomputed DIAMOND hits table can also be supplied with `--diamond-hits diamond/hits.tsv`. It must correspond to the same assembly, ORF identifiers and search settings. Existing hits cannot reveal homologs from proteins that were never searched.

### Continue or reuse a previous analysis

To continue an interrupted supervised analysis, use its existing output directory:

```bash
python MetaHopper-supervised.py --resume Sample01
```

To reuse a completed unsupervised analysis for supervised curation, supply the previous run directory. The original analysis remains intact.

```bash
python MetaHopper-supervised.py \
  --from-run Sample01_unsupervised -o Sample01 \
  -c config.json -t 24 --memory 128
```

Compatible completed stages are reused. Both commands use saved run metadata rather than repeating successful assembly and taxonomy stages unnecessarily.

### Save candidate genomes

In BinaRena, select contigs using coverage, GC content, composition and taxonomic evidence. The total selected sequence length is displayed before naming the bin. Export saved bin assignments as TSV for downstream analysis. This assembled length is not an estimate of complete genome size.

## Unsupervised workflow

The unsupervised workflow uses taxonomic bins as seeds for automatic targeted reassembly. Read recruitment concentrates reads associated with each bin, potentially improving genome contiguity.

```bash
python MetaHopper-unsupervised.py \
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  -o Sample01_unsupervised -c config.json -t 24 --memory 128
```

The same existing-assembly and host-depletion options can be used. Continue an interrupted analysis with:

```bash
python MetaHopper-unsupervised.py --resume Sample01_unsupervised
```

### Quality and functional analysis

Add the following options to a new run or a resume command to evaluate genome quality, annotate bacterial genes and reconstruct selected metabolic pathways:

```bash
python MetaHopper-unsupervised.py --resume Sample01_unsupervised \
  -c config.json -t 24 \
  --checkm --annotate bakta --annotation-rank genus \
  --pathways pathwaygenie --pathway-rank genus --pathway-jobs 3
```

Automatic reassembly is evaluated against the original bin to protect against sequence loss and inflated assemblies. Taxonomic classifications are inherited from the source contigs rather than independently reassigned after reassembly.
