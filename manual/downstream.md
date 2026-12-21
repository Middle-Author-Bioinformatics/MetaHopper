# Downstream genome analysis

The commands below can be run from any directory. Relative input and output paths are interpreted from your current directory. These examples assume Sample01 and the exported TSV are in the locations shown.

## Recover sequences from TSVs exported from interactive binning

Convert the saved bin assignments into a directory containing one FASTA per bin:

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_export.py \
  -i Sample01 --bins Sample01/metahopper_saved_bins.tsv \
  -o Sample01_bins
```

The FASTAs are written to Sample01_bins/bins/. Keep Sample01 available so the helper can retrieve the exact sequences used in the report.

For an ordered graph path exported from the graph viewer:

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_export.py \
  -i Sample01 --path graph_path.tsv -o graph_path.fasta
```

The helper resolves graph segment names against the saved graph, including segment orientation and overlap. The original matching run and graph files must remain available.

## Genome expansion

The expansion helper uses the selected bin FASTAs and the retained reads from the original MetaHopper run. Reads do not need to be supplied again.

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_expand.py \
  -i Sample01 --bins Sample01_bins/bins \
  -o Sample01_expanded \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json \
  -t 24 --memory 128 --skip-annotation
```

Expansion recruits reads competitively against the matching full assembly, then assembles each selected bin's read pool with Unicycler. Conservative, normal and bold assemblies are evaluated against the original bin. Candidates must retain at least 95% of the seed sequence, stay within the permitted size range, and improve assembly contiguity without materially worsening CheckM scores. The original bin is retained if none passes.

CheckM and QUAST run automatically. The `--skip-annotation` flag stops after expansion and quality assessment; omitting it also runs the configured Bakta and PathwayGenie analyses.

| Output | Contents |
| --- | --- |
| `Sample01_expanded/Sample01_expanded.html` | New interactive report for the chosen assemblies |
| `Sample01_expanded/bins/curated/` | Chosen bin FASTAs |
| `Sample01_expanded/quality/` | CheckM and QUAST results for assessed versions |
| `Sample01_expanded/chosen_bins.json` | Selected version for each bin |
| `Sample01_expanded/final/` | Chosen assembly, taxonomy, contig metrics, new PCA coordinates and freshly calculated marker estimates |

The expanded report uses the chosen sequences and recalculated coverage, composition and marker profiles. Keep its exported selections with the expanded run; contig identifiers may differ from the original run.

Use a separate expansion output directory, such as Sample01_expanded alongside Sample01. Repeat the same command to continue an interrupted expansion. No separate quality-assessment helper is needed.

## Metabolic reconstruction with PathwayGenie

Provide a directory of bin FASTAs. This analysis uses Bakta annotations, searches the predicted proteins against the pathway HMMs, uses GenBank coordinates for gene proximity, and retains Bakta pseudogene flags.

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_pathways.py \
  -i Sample01_expanded/bins/curated -o pathways/Sample01 \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json \
  -t 24 -j 3
```

Open pathways/Sample01/Sample01.html to explore pathways and individual gene components. The heatmap distinguishes detected genes, pseudogenes and genes not detected. A missing hit may reflect an incomplete assembly or a divergent gene rather than true absence. Pathway completeness describes the assayed components, not pathway activity.

## Compare pathway results across samples

Place each sample's pathway output directory under one parent directory, such as pathways/. Then run:

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_summary.py \
  -i pathways -o Pathway_summary
```

This produces Pathway_summary/pathway_master.xlsx and Pathway_summary/Pathway_summary.html, with pathway completeness across samples and symbionts and an interactive heatmap for exploring the underlying gene evidence.
