# Output directories and files

MetaHopper.py generates candidate bins and an interactive report, then stops for manual curation. There is now one workflow. Output files are written directly inside the directory provided with `-o`, without an `initial/` subdirectory.

For an output directory called Sample01, the main report is Sample01/Sample01.html.

| Path within the output directory | Contents |
| --- | --- |
| `Sample01.html` | Interactive report: PhyloFlash, Bin Summary, BinaRena, and Kraken2 if requested |
| `run.json` | Saved settings and run status |
| `pipeline.log`, `pipeline_status.json` | Analysis progress and stage status |
| `logs/` | Detailed tool logs |
| `phyloflash/` | SSU survey, HTML report and recovered sequences |
| `recruited_reads/` | Raw reads recruited using `--trusted-contigs`, if supplied |
| `qc/` | fastp reports and retained reads |
| `megahit/` or `assembly/` | Initial assembly and available assembly graph |
| `classification/`, `diamond/` | Initial contig taxonomy, protein predictions and DIAMOND results |
| `reassembly/` | Optional pooled Unicycler assembly, if `--add-unicycler` was supplied |
| `final/assembly/consolidated_contigs.fasta` | The exact assembly represented in the report |
| `final/assembly/contig_metrics.tsv` | Recorded circularity and assembler depth |
| `final/classification/` | Taxonomy and predicted proteins for the retained assembly |
| `final/binarena/` | Contig metrics and composition-based PCA coordinates |
| `final/scg/` | Per-contig hits to the bacterial marker HMMs |
| `bins/spraynpray/genus/` | SprayNPray taxonomic bin FASTAs |
| `bins/metabat2_sensitive/`, `bins/metabat2_standard/`, `bins/metabat2_specific/` | Three MetaBAT2 bin sets |
| `bins/comebin/`, `bins/taxvamb/` | Additional bin sets, if requested |
| `quality/quality.tsv` | Automatic CheckM and QUAST results |
| `work/` | Checkpoints and internal working files used for resume |

Default binning is MetaBAT2 and SprayNPray. All candidate bin FASTAs are grouped under `bins/`. MetaBAT2 presets are alternative partitions of the same assembly; they should not be combined into one genome set.

The optional `--add-unicycler` step recruits one pool of QC reads using classified SprayNPray contigs, including bins such as unclassified Bacteria and unclassified Viruses. Fully Unclassified contigs are excluded as seeds. Unicycler assembles that pool once, and the resulting assembly is classified and binned again. This is separate from the per-bin expansion described below. It replaces `--add-spades` and is off by default.

With `--trusted-contigs`, raw reads are mapped before fastp. Both mates are retained when either mate maps to the trusted reference. Subsequent QC and assembly use this subset. PhyloFlash still surveys the whole original library.

## Viewing and saving bins

Open Sample01.html in a web browser. Bin Summary shows assembly statistics, average coverage, circular contig counts, CheckM scores and the separate completeness/redundancy estimates from the 104 bacterial marker HMMs. Average coverage is weighted by contig length. Circularity is reported when supported by the assembler; missing calls are shown as unknown.

CheckM/QUAST run automatically for eligible prokaryotic candidate bins. Viral, eukaryotic and catch-all taxonomic groups do not receive CheckM scores. The bacterial marker estimates should not be interpreted as completeness estimates for viruses or eukaryotes.

In BinaRena, select contigs, provide a bin name and save the selection. The saved bin list shows sequence length and marker-based completeness/redundancy. Saving another selection under the same name adds those contigs to that bin. **Undo last bin change** reverses the most recent saved selection or other bin edit.

Export the saved bins as a TSV file to retain your selections after closing the report. The HTML does not automatically write edited bin FASTAs to the server.

If PhyloFlash fails, MetaHopper records the failure and continues with the remaining analysis. Its report tab shows the error and the path to logs/phyloflash.log.

Existing runs with an `initial/` directory can still be resumed; their saved layout is retained.
