# Downstream analysis

## Expand chosen bins

```bash
python "$repo/helper_script/metahopper_expand.py" \
  -i Sample01 --bins metahopper_saved_bins.tsv \
  -o Sample01_expanded -c "$config" \
  -t 24 --memory 128
```

Reads are recruited competitively for each curated bin. Unicycler generates alternative assemblies; QUAST, CheckM and sequence-retention checks guide selection. The original seed is retained if no candidate passes. Bakta and PathwayGenie analyze the chosen bins. Use `--skip-annotation` for expansion and quality assessment alone.

## Export sequences

```bash
python "$repo/helper_script/metahopper_export.py" \
  --bins metahopper_saved_bins.tsv \
  --assembly Sample01/initial/final/assembly/consolidated_contigs.fasta \
  -o saved_bins.zip
```

## Assess and annotate saved one-shot bins

```bash
python "$repo/helper_script/metahopper_postprocess.py" \
  -i Sample01_one_shot -c "$config" -t 24
```

Use `--checkm-only` for quality assessment alone.

## Compare samples

```bash
python "$repo/helper_script/metahopper_summary.py" \
  --source /data/project -o Summary
python "$repo/helper_script/metahopper_gene_content.py" \
  --source /data/project -o Gene_content
```

The summary collects saved metrics. Gene-content analysis produces comparative presence/absence, pseudogene and HMM matrices. Complete the required annotations first.

See [downstream tools](https://metahopper.readthedocs.io/en/latest/helpers/) for additional commands.
