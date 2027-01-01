# Bin reassembly

## Optional pooled assembly

`MetaHopper.py --add-unicycler` recruits one QC-read pool using classified SprayNPray contigs, then runs Unicycler once before final classification/binning. It replaces `--add-spades` and is off by default. Fully Unclassified contigs are not seeds; domain-level unclassified Bacteria and Viruses are eligible.

Recruitment for this pooled step uses standard BWA sensitivity. The successful pooled assembly is used in full, without per-bin improvement gates or iterative read expansion. A failed pooled assembly leaves diagnostics and stops for retry.

## Manual genome expansion

After curation, use [metahopper_expand.py](helpers.md#expand-the-chosen-bins). This helper maps the retained reads once against the full candidate assembly, including unselected competitors. Reads need MAPQ at least 10. Each pair belongs to at most one curated bin: mapped mates must agree on that bin; an unmapped mate can follow its confident partner. Ambiguous mappings, cross-bin pairs and pairs with a mapped mate outside the chosen bins are excluded. Confidently selected single reads are retained.

Each bin's exclusive read pool is assembled separately with Unicycler, once in normal mode by default. Choose another mode with `--mode conservative` or `--mode bold`. Pools are downsampled to approximately 200× when needed, and verified pools can be reused after an assembly failure. Existing independent-recruitment expansions require a new output directory.

Original and expanded bins receive CheckM/QUAST, with before/after values in `bin_comparison.tsv`. The output contains the expanded assemblies; quality scores do not automatically substitute an original seed. Annotation is a separate command.

To collect the preferred version of each bin separately, use
[`metahopper_best_bins.py`](helpers.md#collect-the-best-bin-versions). Its default
prioritizes contig reduction, allowing up to 5% relative completeness loss while
rejecting contamination increases.

The expansion output contains its own named HTML report and fresh coverage, composition/PCA and marker estimates for the chosen sequences. See [downstream commands](manual/downstream.md).
