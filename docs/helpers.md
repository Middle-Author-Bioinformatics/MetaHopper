# Workshop helpers

The public `helper_scripts/` directory contains four commands:

| Helper | Input | Result |
| --- | --- | --- |
| `metahopper_export.py` | Bin TSV or graph-path TSV plus its saved run | Bin FASTA directory or graph-path FASTA |
| `metahopper_expand.py` | Completed run and selected bin FASTAs/TSV | Per-bin recruitment, Unicycler, automatic CheckM/QUAST and final report |
| `metahopper_pathways.py` | Folder of bin FASTAs | Bakta, pathway HMM evidence, pseudogene-aware heatmap and tables |
| `metahopper_summary.py` | Parent of pathway-analysis output folders | Master spreadsheet and interactive cross-sample heatmap |

## Export FASTAs

```bash
python helper_scripts/metahopper_export.py \
  --bins saved_bins.tsv -i /data/Sample01 -o /data/Sample01_bins
```

The export helper and graph-path interface are unchanged. They recover the exact
saved sequences without rerunning assembly or annotation.

## Expand the chosen bins

```bash
python helper_scripts/metahopper_expand.py \
  -i /data/Sample01 --bins /data/Sample01_bins/bins \
  -o /data/Sample01_expanded -c /data/config.json -t 24 --memory 128
```

Expansion still recruits reads competitively against the full preliminary
assembly, then assembles each bin's pool with Unicycler. Original seeds and eligible
versions receive automatic CheckM/QUAST. Retention, size, contiguity and marker
safeguards select the final bin. Bakta and PathwayGenie run on chosen bins unless
`--skip-annotation` is used. Repeat the same command to retry a failure.

The optional main-workflow `--add-unicycler` step is separate: it recruits one pool
with standard BWA sensitivity, then performs one pooled Unicycler assembly and fresh
binning. Coverage mapping and manual expansion retain their stringent settings.

## Analyze pathways and compare samples

```bash
python helper_scripts/metahopper_pathways.py \
  -i /data/Sample01_bins/bins -o /data/pathways/Sample01 \
  -c /data/config.json -t 24 -j 3

python helper_scripts/metahopper_summary.py \
  -i /data/pathways -o /data/Pathway_summary
```

See [pathway analysis](pathways.md) for heatmap states, requirements and outputs.

## Internal and retired tools

Implementation commands live in `bin/`; shared modules and browser assets live
in `bin/_internal/`. Wrappers and imports use these locations. They include
binning, reports, graph handling, packaging, diagnostics, configuration, annotation,
provenance, batch operations and comparative gene content.

The standalone QC, Bakta and combined assessment commands are retired to
`deprecated/`; their backend functions remain available internally.
The main workflow runs CheckM/QUAST by default after bin creation, and manual
expansion assesses original seeds and eligible assembly versions automatically.
The bacterial marker-panel estimates remain separate from CheckM.
A pure TSV-to-FASTA export does not trigger a new biological analysis.
