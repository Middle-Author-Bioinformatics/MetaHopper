# Results and interpretation

## Curation run layout

For `MetaHopperV2.py`, `RUN` is the output directory passed with `-o`:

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

The remaining layout and interpretation below describe **MetaHopper.py**.

## Run layout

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

## Taxonomy and bins

Classification uses a bitscore-weighted vote over a configurable subset of
Prodigal ORFs. Default partitions are phylum through species. A bin may be named
after a higher called rank when a narrower assignment is missing or its total
sequence is too small. Domain-only catch-all bins can contain mixed lineages.
Taxonomic partitions are not automatically refined into strain-pure MAGs.

Composition (GC, k-mers and coverage) aids manual review. Plot proximity alone
does not prove shared organism origin. Missing ordination coordinates may reflect
length/point limits, not missing sequences in the assembly.

## Reassembly and retained assembly size

A candidate is accepted only if it meets sequence retention, length and
contiguity gates described in [usage](https://metahopper.readthedocs.io/en/latest/usage/#workflow-and-defaults).
Rejected or failed candidates leave the original contigs in the final result.
The Bins table summarizes the recorded outcome and actual before/final contig
counts and sequence-size changes. It does not substitute a rejected candidate
assembly's metrics for the retained final-bin result.
A more attractive candidate graph is not evidence that its rejected sequence
should replace the original.

**Retained assembly** in the viewer excludes removed host/other filtered contigs
and includes accepted reassemblies. It is not the input host-inclusive assembly
size or relative read abundance. The partition figure accounts for the displayed
assembly once at the selected rank, including unbinned sequence; a name search
does not shrink that total. Nested ranks must not be summed together.

## Quality and functions

### Why some ranks have CheckM scores and others do not

| Entry point | Default CheckM behavior |
| --- | --- |
| `MetaHopper.py` | Off. `--checkm` assesses final bins at every rank in `--ranks`; default phylum, class, order, family, genus and species |
| `helper_script/metahopper_batch.py` | Forwards explicitly requested `--checkm`; no extra analysis defaults |
| `helper_script/metahopper_postprocess.py` | Assesses saved final genus bins, reusing valid quality results where possible; preserves existing scores at other ranks |

The plain unbinned/catch-all `Unclassified` bin is excluded by the main CheckM
runner. Other bins can lack scores if their assessment failed or was never run.
Mixing full analyses with genus-only postprocessing can therefore produce all-rank
scores for some samples and genus-only scores for others. Check saved `run.json`,
`postprocess_status.json`, `final/checkm.tsv` and logs to establish a particular
sample's history. Refreshing HTML does not calculate missing CheckM estimates.

A higher-rank taxonomic partition can contain several genomes: its marker-based
quality estimates are not the quality of an individual MAG. Compare equivalent
ranks and interpret reduced symbionts in their lineage context.


CheckM completeness, contamination and strain heterogeneity describe the assessed
rank/bin. Genus quality scores do not establish phylum or family quality. Missing
scores remain `NA`; missing contamination is not zero. For highly reduced
symbionts, interpret marker-based estimates in their lineage context.

[Bakta](https://metahopper.readthedocs.io/en/latest/annotation/) reports gene features for supported bacterial bins;
[PathwayGenie](https://metahopper.readthedocs.io/en/latest/pathways/) reports evidence for a configured HMM panel.
Detected homologs do not establish expression, flux, activity or metabolite
exchange. Missing evidence does not prove absence. Failed, stale and unassessed
bins must remain distinct from analyzed bins with no accepted hits.

[Comparative matrices](https://metahopper.readthedocs.io/en/latest/gene-content/) generated from Bakta use exact gene
symbols rather than newly inferred orthology. Their "Not detected" cells are
annotation results, not proof of evolutionary gene loss.

## Explore and export

Use the [viewer guide](https://metahopper.readthedocs.io/en/latest/viewer/) for rank search, reset/back navigation, gene
filters and run downloads; use the [graph guide](https://metahopper.readthedocs.io/en/latest/graphs/) for node selection,
source coverage and TSV/FASTA export. Share the [portable ZIP](https://metahopper.readthedocs.io/en/latest/sharing/) to include the companion assets.

## Resume and reuse

## Curation workflow

```bash
python "$HOME/bin/MetaHopper/MetaHopperV2.py" --resume /data/project/Sample01
python "$HOME/bin/MetaHopper/MetaHopperV2.py" --refresh-report /data/project/Sample01
```

`--resume` continues compatible completed work; `--refresh-report` changes only
the HTML from a completed candidate run. Reusing an older one-shot run uses
`--from-run` and a separate new output directory. Repeating `-o` on a nonempty
V2 directory is rejected; use `--resume`. Keep retained reads and imported source
runs available for later expansion.

## One-shot workflow

The commands and checkpoint details below apply to **MetaHopper.py**.

Repeating a command with an existing `-o RUN` automatically checks completion
records and reuses successful stages with matching inputs, settings and outputs.
You can also restore a run's saved arguments with:

```bash
python MetaHopper.py --resume RUN
python MetaHopper.py --resume RUN --annotate bakta --annotation-rank genus -t 24
```

Explicit options supplied with `--resume` override saved arguments. A flag
such as `--checkm` can therefore add an optional stage without rerunning completed
assembly or classification. Use the standalone report command below when only
the HTML needs refreshing.

The parent output directory contains two small status files:

| File | Contents |
| --- | --- |
| `pipeline.log` | Append-only text timeline: step, time, running/completed/reused/failed/skipped state |
| `pipeline_status.json` | Current step, overall run status and the latest state of each step |

For example, `tail -n 20 RUN/pipeline.log` shows recent progress while a run is
active. Detailed tool logs remain in `logs/`; successful output metadata and
settings are retained under `work/checkpoints/`.

Reuse covers QC, assembly, Prodigal, Tiara, DIAMOND, taxonomy voting, coverage/read
pool mapping, preliminary bins/ordination, each reassembly candidate, consolidated
final-bin work, CheckM, inspection and Bakta's per-bin cache. Failed or interrupted
steps retry. A failed reassembly preserves its recruited reads for retry; pools
already removed after completed candidates do not trigger remapping. Missing
pools needed by unfinished candidates are regenerated. The HTML is always rebuilt.

Older runs can reuse compatible success checkpoints. A saved completed
`run.json` plus the required outputs can also verify older binning/final-bin and
CheckM stages that did not have individual checkpoints. Plain output directories
and free-text tool logs alone are not treated as proof of success. Stages without
a verifiable completion record rerun once and receive the new records.

To recompute all **enabled** stages, bypassing completion and per-bin caches:

```bash
python MetaHopper.py --resume RUN --force-overwrite
```

The flag applies only to that invocation. Input checks use paths, sizes and
nanosecond modification times, plus relevant settings and database/version
metadata; large FASTQs/databases are not hashed in full. Bakta additionally hashes
bin FASTAs. If files or software were edited in place while preserving those
identifiers, use `--force-overwrite`.

## Troubleshooting

## No source graph mapping

A missing graph mapping means the report cannot connect the selected final
contigs to a supported source graph. It does not by itself mean the assembly
failed. Inspect `assembly_graphs.final.json`: `counts`, `warnings` and `unmapped`
show how much was mapped and why other contigs were excluded.

`preliminary_graph_unavailable_or_unmatched` usually concerns original fallback
contigs whose matching preliminary graph was not retained or could not be
matched. A graph from a **rejected reassembly** cannot supply the original
contigs' true topology. For example, a supplied FASTA with no graph plus rejected
reassemblies can legitimately yield zero mapped graphs.

For an existing run, supply the original matching GFA1:

```bash
python helper_script/metahopper_report.py -i /data/project/Sample01 --graph /data/source/assembly.gfa
```

New runs accept `--assembly assembly.fasta --assembly-graph assembly.gfa`.
MEGAHIT runs may recover an overlap graph from retained outputs without
reassembling reads. Deleted intermediate segments/links are not fully recoverable.
Duplicate exact matches, rotated circular sequences, GFA2 and unnamed paths can
prevent safe mapping. See [graph scope and limits](https://metahopper.readthedocs.io/en/latest/graphs/).

## An extracted report shows old results

[Refresh the report and ZIP](https://metahopper.readthedocs.io/en/latest/backend/#refresh-a-local-report), then extract the new
ZIP into a fresh folder and open its `metahopper_report.html`.

## Graph/FASTA downloads fail

Extract the entire ZIP and keep its folder structure. For graph nodes that need
a source sequence, select the matching GFA from the extracted folder in the graph dialog. Multi-segment report contigs are
not silently substituted for selected source nodes. Missing `S` sequences or
invalid lengths produce an explicit error instead of an incomplete FASTA.

## Annotation is missing or stale

A report refresh imports saved annotations; it cannot create missing Bakta output.
Check `final/annotation/<rank>/summary.tsv` and per-bin `result.json`, confirm the
annotated rank and bacterial eligibility, then run the
[standalone annotation command](https://metahopper.readthedocs.io/en/latest/annotation/#annotate-an-existing-run).
Changed bin FASTAs invalidate earlier annotations. Failed or stale entries are
not current gene calls. Changing the viewer's rank does not annotate another rank.

## Bakta database compatibility or genetic code

Check the actual Bakta version and database `version.json`. Bakta 1.10.x requires
schema 5.x. Verify `bakta_db` points at the prepared database, not a software
checkout. Do not change metadata to pretend an incompatible schema is compatible.

Vidania now defaults to table 11. Existing code-4 annotations are not silently
rewritten; remove an erroneous explicit code-4 metadata override and rerun just
the affected bins. The changed code invalidates their annotation cache. Valid
unchanged annotations can be reused. See [translation metadata](https://metahopper.readthedocs.io/en/latest/annotation/).

## Resume repeats a stage

Reuse requires compatible inputs, options, tool/database metadata, completion
proofs and required outputs. A plain nonempty directory is insufficient.
Failures, missing outputs and legacy stages without proof can rerun once.
Paths/size/mtime changes can invalidate a checkpoint. Do not use
`--force-overwrite` to repair report presentation; it reruns enabled analyses.
See [resume and reuse](https://metahopper.readthedocs.io/en/latest/resume/).

## Optional analysis failed but the pipeline finished

The main pipeline can retain useful upstream results and record optional failures
as warnings. Read `pipeline_status.json`, tool logs, annotation summaries and
pathway `bin_qc.csv`; inspect the actual affected bins. Retry the failed module,
then regenerate the report and ZIP. Missing quality/function values are not zeros.

## Missing executables in a scheduled job

Confirm the job uses `metahopper-lean` and sees `conda` and required executables.
Configure absolute launcher paths when the scheduler does not initialize your
interactive shell. `tools` entries are argument arrays, not shell commands.
MAFFT/IQ-TREE and inspection tools must be on the calling environment's `PATH`.

