# Output directories and files

## Supervised output

For `MetaHopper-supervised.py`, `RUN` is the output directory passed with `-o`:

| Path | Contents |
| --- | --- |
| `metahopper_report.html` | Standalone Bins/BinaRena report for manual review |
| `v2_run.json` | Version, settings and completed/failed state |
| `initial/megahit/final.contigs.fa` | MEGAHIT preliminary assembly |
| `initial/megahit/assembly.gfa` | Graph for loading into the browser |
| `initial/assembly/preliminary_graph.gfa` or `.gfa.gz` | Supplied assembly graph, when used |
| `initial/classification/` | Preliminary taxonomy and Tiara evidence, including excluded contigs |
| `initial/final/bins/<rank>/` | Unexpanded taxonomic bin FASTAs |
| `binning/<method>/bins/` | Additional candidate FASTAs |
| `quality/quality.tsv` | QUAST and CheckM scores for assessed candidate bins |

Imported runs keep their original assembly/graph/read files in the source run.
The expansion helper writes chosen FASTAs and downstream results to a separate
output, including `metahopper_final_bins.zip`. See [the full workflow](https://metahopper.readthedocs.io/en/latest/v2/).

The remaining layout and interpretation below describe **MetaHopper-unsupervised.py**.

## Unsupervised output

`RUN` is the directory passed to `-o`. The initial analysis writes preliminary
partitions at the root; the consolidated retained result is under `final/`.
Even `--skip-reassembly` produces `final/`.

| Path within RUN | Meaning |
| --- | --- |
| `run.json` | Saved arguments, configuration, version and run outcome |
| `pipeline.log`, `pipeline_status.json` | Stage timeline and latest overall/per-stage state |
| `logs/`, `logs/commands.jsonl` | Tool logs and recorded commands |
| `work/checkpoints/` | Completion proofs used for compatible reuse |
| `qc/fastp.html`, `qc/fastp.json` | Read QC report and structured statistics |
| `host_filter/summary.json` | Reference, pairing policy and removed/retained counts when host subtraction was requested |
| `megahit/final.contigs.fa` or `assembly/preliminary_contigs.fasta` | Initial length-filtered assembly, depending on source |
| `megahit/assembly.gfa`, `megahit/assembly_graph.json` | De novo overlap graph and export provenance when available |
| `assembly/preliminary_graph.gfa` or `.gfa.gz` | Retained user-supplied graph when provided |
| `classification/contig_classification.tsv` | Preliminary per-contig taxonomy and metrics |
| `classification/excluded_animal_plant_contamination.fasta` | Contigs excluded by configured kingdom calls |
| `bins/<rank>/` | Preliminary taxonomic FASTAs, memberships and summaries |
| `binarena/binarena_input.tsv` | Preliminary contig metrics and ordinations |
| `reassembly/<rank>/<bin>/result.json` | Candidate acceptance/rejection/skip/failure and reason |
| `final/assembly/consolidated_contigs.fasta` | Retained original plus accepted reassembled contigs |
| `final/assembly/contig_provenance.tsv` | Mapping of final IDs to original/reassembled source records |
| `final/classification/contig_classification.tsv` | Final inherited taxonomic calls and contig metrics |
| `final/bins/<rank>/*.fasta`, `summary.tsv`, `bin_membership.tsv` | Final bin sequences, metrics and membership |
| `final/binarena/binarena_input.tsv` | Final contig metrics and ordinations |
| `final/checkm.tsv` | Saved quality results when CheckM was run |
| `final/annotation/<rank>/` | Bakta outputs, normalized features, cache/status records |
| `final/pathways/<rank>/` | PathwayGenie HMM results, component evidence and manifests |
| `inspection/inspection.json` | Coverage/junction inspection and optional tree outcomes |
| `assembly_graphs.final.json` | Graph catalogue when generated separately or during report generation |
| `metahopper_report.html` | Interactive Bins, BinaRena and Annotation report |
| `report_support/run_info.json`, `report_support/full_run.log` | Downloadable provenance and saved execution logs |

Some files exist only when their stage was requested and completed. An empty or
missing module is not a biological zero. A `completed` run may include optional
stage warnings; read `pipeline_status.json` and the module manifests.


## Expansion output

The expansion output directory contains candidate versions, quality results and the chosen genome FASTAs in `metahopper_final_bins.zip`. Annotation and pathway outputs are included when those analyses complete.
