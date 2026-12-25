# Workshop helpers

The public `helper_scripts/` directory contains four commands:

| Helper | Input | Result |
| --- | --- | --- |
| `metahopper_export.py` | Bin TSV or graph-path TSV plus its saved run | Bin FASTA directory or graph-path FASTA |
| `metahopper_expand.py` | Completed run and selected bin FASTAs/TSV | Competitive recruitment, separate per-bin Unicycler assemblies, automatic QC and report |
| `metahopper_annotate.py` | Folder of bin FASTAs | Bakta, pathway HMM evidence, pseudogene-aware heatmap and tables |
| `metahopper_summary.py` | Parent of pathway-analysis output folders | Master spreadsheet and interactive cross-sample heatmap |

## Export FASTAs

Supply `-i RUN` and exactly one of `--bins TSV` or `--path TSV`, never both. Assemblies and graphs are located automatically; there is no export `--assembly` option.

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
  -o /data/Sample01/curated_bins_expanded -c /data/config.json -t 24 --memory 128
```

Expansion maps retained reads once against the full candidate assembly, with
unselected contigs as competitors. Each pair goes to at most one curated bin:
mapped mates must agree on the bin and have MAPQ at least 10; an unmapped mate
can follow its confident partner. Ambiguous mappings, cross-bin pairs and pairs
with a mapped mate outside the selection are excluded. Single reads need the
same confidence threshold. It runs Unicycler separately for each bin in normal mode; use
`--mode conservative` or `--mode bold` to choose another mode. Original and
expanded bins receive automatic CheckM/QUAST, with before/after results in
`bin_comparison.tsv`. The output contains the expanded assemblies; quality
scores do not automatically restore the original bin. Repeat the same command
to continue an interrupted expansion; verified recruitment pools are reused after assembly failure. Use a new output directory for older independent-recruitment expansions. A dedicated child output folder is allowed; source files remain protected. The internal depth cap is 200× and no execution timeout is imposed.

Run `metahopper_annotate.py` separately for Bakta and PathwayGenie annotation.

For a moved or renamed native run, pass its current directory with `-i` and the
actual curated-bin directory with `--bins`, wherever that directory was exported.
Internal paths are resolved within the selected run while its recorded signatures
and sequence checks remain unchanged. See [moved runs](troubleshooting.md#expansion-looks-for-an-old-absolute-path).

The optional main-workflow `--add-unicycler` step is separate: it recruits one pool
with standard BWA sensitivity, then performs one pooled Unicycler assembly and fresh
binning. Coverage mapping uses its own stringent settings.

## Analyze pathways and compare samples

```bash
python helper_scripts/metahopper_annotate.py \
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

The standalone QC, Bakta-only and combined assessment commands are retired to
`deprecated/`; their backend functions remain available internally. The former
`metahopper_pathways.py` command is also there; its public name is now
`metahopper_annotate.py` because it runs both Bakta and PathwayGenie.
The main workflow runs CheckM/QUAST by default after bin creation, and manual
expansion assesses original seeds and eligible assembly versions automatically.
The bacterial marker-panel estimates remain separate from CheckM.
A pure TSV-to-FASTA export does not trigger a new biological analysis.
