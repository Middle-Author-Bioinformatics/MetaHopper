# Running an analysis

```bash
python "$repo/MetaHopperV2.py" \
  -1 Sample01_R1.fq.gz -2 Sample01_R2.fq.gz \
  -o Sample01 -c "$config" \
  -t 24 --memory 128 --rescue-eukarya \
  --binning metabat2 comebin taxvamb \
  --binning-device cpu
```

Use a new output directory for each sample. Adjust threads and memory for the server.

MetaHopper produces taxonomic bins from phylum to species and candidate bins from MetaBAT2, COMEbin and TaxVAMB. QUAST and CheckM assess eligible bins. The analysis stops at the HTML report for review.

To use an existing assembly, add `--assembly assembly.fasta` and optionally `--assembly-graph assembly.gfa`. Reads are still required.

Continue an interrupted run:

```bash
python "$repo/MetaHopperV2.py" --resume Sample01
```

For a one-shot analysis instead:

```bash
python "$repo/MetaHopper.py" \
  -1 Sample01_R1.fq.gz -2 Sample01_R2.fq.gz \
  -o Sample01_one_shot -c "$config" \
  -t 24 --memory 128 \
  --checkm --annotate bakta --pathways pathwaygenie
```
