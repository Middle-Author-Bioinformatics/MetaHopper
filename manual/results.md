# Output directories and files

MetaHopper.py generates candidate bins and an interactive report, then stops for manual curation. There is now one workflow. Output files are written directly inside the directory provided with `-o`, without an `initial/` subdirectory.

For an output directory called Sample01, the main report is Sample01/Sample01.html.

| Path within the output directory | Contents |
| --- | --- |
| `Sample01.html` | Interactive report |
| `assembly.fasta` | Exact final contig catalogue used by the report and exports |
| `raw_assembly.fasta` | Original assembly before filtering and final renaming; original selected bins for expansion |
| `raw_assembly.gfa` | Original graph, when generated or supplied |
| `assembly.gfa` or `graphs/` | Retained source graphs for final contigs, when available |
| `assembly_files.json` | Assembly/graph locations and identifier conventions |
| `contig_provenance.tsv`, `contig_metrics.tsv` | Source mappings, circularity and assembler depth |
| `bins/` | Candidate FASTAs grouped by method; expanded bins use `bins/curated/` |
| `quality/` | CheckM and QUAST results |
| `classification/`, `binarena/`, `scg/` | Final taxonomy, plot features and marker evidence |
| `annotation/`, `pathways/` | Downstream results when requested separately |
| `run.json` | Saved settings and status |
| `intermediate_files/` | Retained reads, stage assemblies, preliminary taxonomy/searches, working files, checkpoints and logs |

MEGAHIT's original contigs are retained before temporary working files are
removed. Its GFA is generated from saved MEGAHIT sequences and overlaps; graph
metadata records its scope. Graph segment IDs remain unchanged. Provenance and
the report's graph mappings relate them to renamed final contigs. A supplied
FASTA alone does not provide a native assembly graph.

Repeat the command with the same `-o` to continue automatically. Keep
`intermediate_files/` while continuation or expansion is needed. Existing runs
retain their saved layout; all helpers recognize their older paths.

Default binning is MetaBAT2 and SprayNPray. All candidate bin FASTAs are grouped under `bins/`. MetaBAT2 presets are alternative partitions of the same assembly; they should not be combined into one genome set.

The optional `--add-unicycler` step recruits one pool of QC reads using classified SprayNPray contigs, including bins such as unclassified Bacteria and unclassified Viruses. Fully Unclassified contigs are excluded as seeds. Unicycler assembles that pool once, and the resulting assembly is classified and binned again. This is separate from the per-bin expansion described below. It replaces `--add-spades` and is off by default.

With `--trusted-contigs`, raw reads are mapped before fastp. Both mates are retained when either mate maps to the trusted reference. Subsequent QC and assembly use this subset. PhyloFlash still surveys the whole original library.

## Viewing and saving bins

Open Sample01.html in a web browser. Bin Summary shows assembly statistics, average coverage, circular contig counts, CheckM scores and the separate completeness/redundancy estimates from the 104 bacterial marker HMMs. Average coverage is weighted by contig length. Circularity is reported when supported by the assembler; missing calls are shown as unknown.

CheckM/QUAST run automatically for eligible prokaryotic candidate bins. Viral, eukaryotic and catch-all taxonomic groups do not receive CheckM scores. The bacterial marker estimates should not be interpreted as completeness estimates for viruses or eukaryotes.

In BinaRena, select contigs, provide a bin name and save the selection. The saved bin list shows sequence length and marker-based completeness/redundancy. Saving another selection under the same name adds those contigs to that bin. **Undo last bin change** reverses the most recent saved selection or other bin edit.

Export the saved bins as a TSV file to retain your selections after closing the report. The HTML does not automatically write edited bin FASTAs to the server.

If PhyloFlash fails, MetaHopper records the failure and continues with the remaining analysis. Its report tab shows the error and the path to intermediate_files/logs/phyloflash.log.

Existing runs with an `initial/` directory can still be resumed; their saved layout is retained.
