# Results and interpretation

For the current directory layout, see [Output directories and files](manual/results.md).

## Curation run layout

The report, `assembly.fasta`, `raw_assembly.fasta`, available graphs, bin FASTAs
and final quality results are directly inside the directory supplied with `-o`.
Working data and logs are under `intermediate_files/`. See the
[output table](manual/results.md) for paths and graph identifier conventions.
`run.json` records settings and status. Repeating the command continues
unfinished stages automatically. Older run directories keep their saved layout.

## Taxonomy and bins

SprayNPray generates genus-level taxonomic partitions, with fallback names when a narrower call is missing. Fully Unclassified and domain-only groups may contain mixed lineages. MetaBAT2 presets are alternative partitions of the same assembly and can overlap across sets. They should not be combined into one genome set.

## Quality and functions

CheckM and QUAST run by default on eligible prokaryotic candidates. Viral/eukaryotic and catch-all taxonomic groups are outside CheckM scope. The 104-HMM completeness/redundancy estimates are separate bacterial marker measurements; naturally reduced genomes can lack expected markers.

Mean coverage in Bin Summary is weighted by contig length. Missing coverage remains unknown; a partial-data mean is labeled. Circularity is copied from supported assembler calls. Missing calls, including ordinary MEGAHIT FASTA headers, are unknown rather than confirmed linear.

## Reassembly and retained assembly size

Without `--add-unicycler`, the initial retained contigs are binned. With it, one pooled second assembly replaces the selected seed fraction when successful; other retained contigs remain. This is separate from manual expansion, which runs Unicycler once per chosen bin and reports before/after CheckM and QUAST metrics.

Expansion writes its own named report, fresh coverage/PCA/marker profiles and `bins/curated/` under the supplied `-o` directory. [Downstream commands](manual/downstream.md) describe export, expansion and pathway analysis.

## Existing outputs

Earlier curation runs keep `v2_run.json`, `initial/` and `binning/`; resume reads their saved layout. Do not manually move their internal files to imitate the new layout. HTML refresh changes presentation and does not migrate data or rerun scientific stages.
