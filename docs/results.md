# Results and interpretation

For the current directory layout, see [Output directories and files](manual/results.md).

## Curation run layout

The main report is `<output-directory-name>.html`, directly inside the directory supplied with `-o`. New runs keep assembly, QC, classification and phyloFlash at this level. Public FASTAs share `bins/`, grouped by method; private mapping/training files remain under `work/binning/`.

`run.json` saves settings and status. `pipeline_status.json` records per-stage outcomes. A phyloFlash warning can coexist with a completed main analysis; its tab and `phyloflash/status.json` retain the failure.

## Taxonomy and bins

SprayNPray generates genus-level taxonomic partitions, with fallback names when a narrower call is missing. Fully Unclassified and domain-only groups may contain mixed lineages. MetaBAT2 presets are alternative partitions of the same assembly and can overlap across sets. They should not be combined into one genome set.

## Quality and functions

CheckM and QUAST run by default on eligible prokaryotic candidates. Viral/eukaryotic and catch-all taxonomic groups are outside CheckM scope. The 104-HMM completeness/redundancy estimates are separate bacterial marker measurements; naturally reduced genomes can lack expected markers.

Mean coverage in Bin Summary is weighted by contig length. Missing coverage remains unknown; a partial-data mean is labeled. Circularity is copied from supported assembler calls. Missing calls, including ordinary MEGAHIT FASTA headers, are unknown rather than confirmed linear.

## Reassembly and retained assembly size

Without `--add-unicycler`, the initial retained contigs are binned. With it, one pooled second assembly replaces the selected seed fraction when successful; other retained contigs remain. This is separate from manual expansion, which compares per-bin Unicycler versions against the original seed using sequence-retention, size, QUAST and CheckM safeguards.

Expansion writes its own named report, fresh coverage/PCA/marker profiles and `bins/curated/` under the supplied `-o` directory. [Downstream commands](manual/downstream.md) describe export, expansion and pathway analysis.

## Existing outputs

Earlier curation runs keep `v2_run.json`, `initial/` and `binning/`; resume reads their saved layout. Do not manually move their internal files to imitate the new layout. HTML refresh changes presentation and does not migrate data or rerun scientific stages.
