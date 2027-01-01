# Workshop helpers

Public downstream commands are in `helper_scripts/`:

| Helper | Input | Result |
| --- | --- | --- |
| `metahopper_export.py` | Bin TSV or graph-path TSV plus its saved run | Bin FASTA directory or graph-path FASTA |
| `metahopper_expand.py` | Completed run and selected bin FASTAs/TSV | Competitive recruitment, separate per-bin Unicycler assemblies, automatic QC and report |
| `metahopper_best_bins.py` | Completed expansion output | Preferred original/expanded FASTAs and a decision table |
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

## Collect the best bin versions

```bash
metahopper_best_bins.py -i Sample01/expanded_bins -o Sample01/best_bins
```

The helper reads `bin_comparison.tsv`, the completed quality records and the
original FASTA snapshots retained inside the expansion. It does not guess bin
identities from exported filenames, rerun assembly or quality tools, or change
the expansion report. Current and older output layouts are recognized.

The default **contiguity** rule treats completeness as a quality-control limit,
then ranks the expansion relative to the original's zero baseline:

```text
score = 100 × (before_contigs − after_contigs) / before_contigs
        + 2 × (before_contamination − after_contamination)
```

The first term is the percentage decrease in contig count; contamination uses
percentage points. Positive scores select the expansion, negative scores retain
the original. Equal scores prefer higher N50, then higher completeness; exact
ties retain the original. Assembly length is recorded but is not rewarded for
shrinking.

The expansion must pass both quality checks regardless of its score:

- Relative completeness loss must be at most **5%** of the original estimate:
  `100 × (before_completeness − after_completeness) / before_completeness`.
  For example, 80% to 76% is exactly a 5% relative loss, or four percentage points.
- Contamination must not increase.

Missing completeness, contamination or contig counts retain the original.
No minimum completeness threshold is applied; comparisons use versions of the
same bin. Measured zero is distinguished from an unavailable estimate.

For example, Sodalis changing from 96 to 83 contigs, 98.15% to 95.06%
completeness, and 2.47% to 1.23% contamination scores **+16.02**. Its relative
completeness loss is **3.15%**, so the expansion passes the cutoff and is selected.
The example Beta, Sulcia and Symbio bins retain their originals.

Other rules include `--rule conservative`, which requires no
completeness/contamination regression and uses contiguity to resolve equal marker
estimates; `--rule quality-score` maximizes completeness minus five times
contamination. These are ranking rules, not guarantees of biological accuracy.
In particular, CheckM can underestimate completeness in reduced symbiont genomes.

### Contiguity only, with sequence-loss quality control

```bash
metahopper_best_bins.py -i Sample01/expanded_bins \
  -o Sample01/best_bins_contiguity_only --rule contiguity-only
```

This rule ignores contamination, including an unavailable contamination estimate.
It chooses fewer contigs, using higher N50 when contig counts tie. Improved
completeness or lower contamination alone does not select an expansion.

Completeness is checked against assembly shrinkage using **relative** losses:

```text
sequence_loss = 100 × (before_length − after_length) / before_length
completeness_loss = 100 × (before_completeness − after_completeness) / before_completeness
```

Gains are treated as zero loss. If completeness decreases, reject the expansion
when that loss is at least **80% of sequence loss**. For example, losing 10% of sequence and 8% or
more of relative completeness fails this check; losing 10% of sequence and 2%
of relative completeness passes. If the assembly does not shrink, completeness
must not fall. Missing completeness, valid lengths or contig counts retain the
original. The cutoff scales with sequence loss; this rule uses no fixed 5% loss
limit and does not rank completeness as a benefit.

For the Sodalis example, sequence loss is 10.77% and relative completeness loss
is 3.15%, a ratio of about 0.29. It passes the 0.80 cutoff and the expansion is
selected for its 13 fewer contigs, regardless of contamination. The other three
example bins retain their originals.

The decision table includes the count-only `selection_score` (percentage fewer
contigs), relative sequence and completeness losses, and their ratio. The
contamination-weighted score is blank for this rule. The ratio is blank when
the assembly does not shrink. Rule and cutoff are saved in `best_bins.json`.

`best_bins/` contains one copied FASTA per bin, `selection.tsv` with the chosen
version, before/after measurements, contiguity score, relative completeness loss
and reason, `best_bins.json` with the rule, weights, cutoff and source checksums,
a copy of the comparison, and labels for downstream annotation.
The helper checks that each source still matches its saved quality assessment.
An identical rerun verifies and reuses the collection; changed settings, inputs
or existing output files require a new output directory. If `-o` is omitted,
`best_bins` is created beside the expansion directory.

Annotate the collected FASTAs directly:

```bash
metahopper_annotate.py -i Sample01/best_bins -o Sample01/annotated_best \
  -c /data/config.json -t 24 -j 3
```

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
