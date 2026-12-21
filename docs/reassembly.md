# Bin reassembly

## Optional pooled assembly

`MetaHopper.py --add-unicycler` recruits one QC-read pool using classified SprayNPray contigs, then runs Unicycler once before final classification/binning. It replaces `--add-spades` and is off by default. Fully Unclassified contigs are not seeds; domain-level unclassified Bacteria and Viruses are eligible.

Recruitment for this pooled step uses standard BWA sensitivity. The successful pooled assembly is used in full, without per-bin improvement gates or iterative read expansion. A failed pooled assembly leaves diagnostics and stops for retry.

## Manual genome expansion

After curation, use [metahopper_expand.py](helpers.md#expand-the-chosen-bins). This separate helper recruits reads competitively against the matching full assembly, then assembles each selected bin with Unicycler. Conservative, normal and bold versions share one recruited pool, downsampled to approximately 200× when needed.

Original seeds and eligible versions receive CheckM/QUAST. Chosen versions must retain at least 95% of the seed sequence, stay within the 0.95–1.25 length ratio, improve contiguity and avoid a CheckM completeness loss or contamination increase greater than one percentage point. Otherwise the original seed is retained.

The expansion output contains its own named HTML report and fresh coverage, composition/PCA and marker estimates for the chosen sequences. See [downstream commands](manual/downstream.md).
