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
  -t 24 --memory 128
```

Expansion maps retained reads once against the full candidate assembly, including unselected contigs as competitors. A mapped read must have MAPQ at least 10. Each pair is assigned to at most one curated bin; mapped mates must support the same bin, while an unmapped mate follows its confidently mapped partner. Ambiguous matches, cross-bin pairs and pairs with a mate assigned to an unselected contig are excluded. Single reads also need a confident selected alignment. Unicycler assembles each bin's exclusive pool once in normal mode. Use `--mode conservative` or `--mode bold` to choose another mode.

CheckM and QUAST assess the original and expanded bins automatically. `bin_comparison.tsv` records before/after length, contig count, N50, L50, completeness and contamination. The output contains the expanded assemblies; quality scores do not automatically restore the original bin. Bakta and PathwayGenie run separately through `metahopper_annotate.py`.

| Output | Contents |
| --- | --- |
| `Sample01_expanded/Sample01_expanded.html` | New interactive report for the expanded assemblies |
| `Sample01_expanded/bins/curated/` | Expanded bin FASTAs |
| `Sample01_expanded/quality/` | CheckM and QUAST results for assessed versions |
| `Sample01_expanded/chosen_bins.json` | Expanded version and metrics for each bin |
| `Sample01_expanded/` | Chosen assembly, taxonomy, contig metrics, new PCA coordinates and freshly calculated marker estimates |

The expanded report uses the chosen sequences and recalculated coverage, composition and marker profiles. Keep its exported selections with the expanded run; contig identifiers may differ from the original run.

Use a dedicated expansion directory, such as Sample01/curated_bins_expanded. It may be inside the original run, but must not overlap source files or curated input FASTAs. Repeat the same command to continue an interrupted expansion; verified read pools are reused after an assembly failure. Use a new expansion directory for outputs originally generated with independent recruitment. No separate quality-assessment helper is needed.

## Genome annotation with Bakta and PathwayGenie

Provide a directory of bacterial genome FASTAs. The annotation helper runs Bakta, then uses bundled PathwayGenie, HMMs and rules in the active Python environment. It uses GenBank coordinates for gene proximity and retains Bakta pseudogene flags. Its only analysis options are -i, -o, -c, -t and -j. Repeat the same command to continue an interrupted annotation.

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_annotate.py \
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
