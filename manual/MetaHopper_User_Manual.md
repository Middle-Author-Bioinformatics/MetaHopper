<p align="center">
  <img src="https://raw.githubusercontent.com/Middle-Author-Bioinformatics/MetaHopper/e2ba6335f58a5584e57d970abbb975ac813f275d/docs/assets/metahopper.svg" alt="MetaHopper logo" width="180">
</p>

# MetaHopper User Manual

## Contents

- [0. Getting started](#manual-index)
- [1. Read processing and assembly](#manual-reads)
- [3. Binning tools](#binning)
- [4. Running an analysis](#manual-analysis)
- [5. Downstream genome analysis](#manual-downstream)
- [6. Output directories and files](#manual-results)

<a id="manual-index"></a>

## 0. Getting started

MetaHopper is a workflow for recovering microbial genomes from metagenomic sequencing libraries. It combines protein-based taxonomy, sequence composition and read coverage to identify candidate genomes, including those of low-abundance and genome-reduced endosymbionts. Candidate bins can be further manually curated and processed with MetaHopper-supplied helper scripts


Use the shared installation and configuration supplied by your administrator. The `config.json` for the prepared configuration includes locations of conda environments:

```bash
/mnt/storage/users/symbio/software/metahopper-config/config.json
```
Be sure to run the following commands to ensure that the MetaHopper executables are available i your Bash session. You should only need to run this once"

```bash
echo 'export PATH="$MH_INSTALL_DIR:$PATH"' >> ~/.bashrc
echo 'export PATH="/mnt/storage/users/symbio/software/MetaHopper/:$PATH"' >> ~/.bashrc
echo 'export PATH="/mnt/storage/users/symbio/software/MetaHopper/helper_scripts/:$PATH"' >> ~/.bashrc
source ~/.bashrc
```


## 1. Phyloflash (SSU-based taxonomic summary)

Metahopper begins by running Phylflash, which extracts SSU rRNA reads, attempts assembly, and compares against the SILVA database (currently using version=144)



<a id="manual-reads"></a>

## 2. Read trimming and assembly

### Read quality and fragment retention

MetaHopper uses fastp to remove adapters and low-quality sequence. Overlapping paired reads are merged into longer fragments. Passing unpaired reads are retained and combined with merged reads for downstream analysis.

Default quality filtering uses Q20, a maximum of 40% bases below Q20, and a minimum retained length of 50 bp. Merging requires at least 30 bp of overlap, at most five mismatches and at most 10% mismatches.

| Output in `qc/` | Contents |
| --- | --- |
| `qc.R1.fq.gz`, `qc.R2.fq.gz` | Retained unmerged read pairs |
| `qc.merged.fq.gz` | Merged fragments |
| `qc.orphan.R1.fq.gz`, `qc.orphan.R2.fq.gz` | Passing unpaired reads |
| `qc.single.fq.gz` | Combined merged and unpaired reads |
| `fastp.html` | Library quality and filtering statistics |

### Reference-guided host subtraction (Bowtie2)

In host-associated metagenomes, microbial DNA may constitute only a small proportion of the library. Removing host sequence can reduce assembly complexity and improve the computational efficiency of microbial genome recovery (this is distinct from removal of eukaryotic contigs from assembled contigs using Tiara).


When a host genome is available and provided via --host flag, MetaHopper aligns reads to that reference genome and retain reads that do not match. By default, a pair is removed if either mate matches the host. Use a carefully reviewed host reference: contaminating bacterial sequences in that reference can cause loss of microbial reads.

```bash
MetaHopper-supervised.py \
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  -o Sample01 -t 24 --memory 128 \
  --host host.fasta \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json
```

Use an instructor-prepared database with relevant host and microbial genomes. Neither filter can retrospectively remove contigs from a supplied assembly.

### Assembly and contig taxonomy

MEGAHIT constructs a de Bruijn graph from the retained reads and resolves paths into contigs. Contigs shorter than 1,000 bp are excluded by default. Assembly graphs retain connections that may help resolve fragmented microbial genomes.

Tiara uses a deep-learning model that predicts broad cellular origin using nucleotide composition. If Tiara classifies a contig as Eukaryotic, it will be excluded from downstream analysis. These contigs can be selective retained via **--rescue-eukarya** flag, which keeps contigs with coding-densities above 40% regardless of Tiara classification

| Tiara classification | What happens |
|---|---|
| Bacteria / Archaea / Prokarya | Pass to further analysis. |
| Eukarya / organelle, coding density >40% | Pass to further analysis. |
| Eukarya / organelle, coding density ≤40% | Excluded from fruther analysis |


Prodigal is used to predict open reading frames (nucleotide and protein sequences), and DIAMOND searches a representative set of proteins against a taxonomic reference database. Each ORF is a taxonomic vote, and by plurality, these assign each contig it's predicted taxonomy.


<a id="binning"></a>

## 3. Binning tools

A bin is a group of contigs that may belong to one genome. MetaHopper has available four binning methods, which group contigs using different information. When multiple methods are selected, their results are kept as separate candidate bin sets. The same contig can therefore appear in more than one set. By default, MetaHopper runs SprayNPray-binning, which works performs best in samples where there is low species/strain-level diversity. MetaHopper also runs, by default, MetaBAT with three levels of clustering sensitivity/specificity.

Because TaxVAMB and COMEbin are deep-learning tools optimized for high-complixity and high-biomass samples, they have a tendency to stall in low microbial-biomass samples.

### SprayNPray (taxonomic binning)

[SprayNPray](https://link.springer.com/article/10.1186/s12864-022-08382-2) groups contigs by their predicted genus, using DIAMOND matches to proteins predicted by Prodigal. Contigs without a reliable genus assignment receive a broader taxonomic label or remain unclassified. This method does not require reads or coverage information. However, different species within the same genus can end up in the same bin. These partitions can be used as starting points for manual curation or targeted reassembly.

### MetaBAT2

[MetaBAT2](https://peerj.com/articles/7359/) groups contigs using read coverage and tetranucleotide frequencies. MetaHopper runs MetaBAT2 with sensitive, standard and specific presets. These produce three alternative bin sets for comparison during manual curation.

### COMEbin

[COMEbin](https://github.com/ziyewang/COMEBin) uses a neural network to combine sequence composition and read coverage. During training, it compares multiple sequence fragments derived from each contig, then clusters contigs with similar learned patterns. If there are too few marker seeds for COMEbin to run, MetaHopper skips COMEbin and continues with the remaining methods.

### TaxVAMB

[TaxVAMB](https://vamb.readthedocs.io/en/stable/how_to_run.html#taxvamb) combines sequence composition and read coverage with taxonomic information. SprayNPray supplies its genus-level per-contig taxonomic assignments. Unlike SprayNPray, TaxVAMB does not simply put all contigs with the same genus label into one bin, but attempts to use this information along with sequencing composition and read coverage.

### Choosing binning methods

The supervised workflow uses all four methods by default and provides assignments as aids during the BinaRena-like manual bin curation. The unsupervised workflow uses SprayNPray taxonomic bins by default, with genus-level bins as seeds for bin expansion and careful reassembly.

| Option | Binning performed |
| --- | --- |
| `--binning all` | SprayNPray, MetaBAT2, COMEbin and TaxVAMB |
| `--binning spraynpray` | Genus-level taxonomic partitioning |
| `--binning metabat` | MetaBAT2 only; `metabat2` is also accepted |
| `--binning comebin` | COMEbin only |
| `--binning taxvamb` | TaxVAMB only |
| `--binning metabat,spraynpray` | MetaBAT2 and SprayNPray (default configuration)|
| `--binning none` | No automatic binning |

Multiple methods can be supplied as a comma-separated list. For example:

```bash
--binning metabat,comebin,taxvamb
```

Read coverage is obtained by mapping retained reads back to the contigs. If an assembly is supplied without reads, MetaHopper skips MetaBAT2, COMEbin and TaxVAMB, regardless of the --binning flag. SprayNPray remains available without reads.

With `--binning none`, the BinaRena-style plot is still generated for manual curation, but it contains no automatic bin assignments or bin-quality scores. When reads are absent, coverage is unavailable.

### Checking bin quality

The unsupervised workflow runs CheckM and QUAST on named final bins by default. CheckM estimates completeness and contamination. QUAST reports contig count, total length, N50, L50 and other assembly statistics. In the supervised workflow, candidate-bin assessment can be requested with `--checkm`.


<a id="manual-analysis"></a>

## 4. Running an analysis


### A fresh de novo MetaHopper run on a new sample

```bash
MetaHopper.py -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  -o Sample01 -t 24 --memory 128 \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json
```

### Supplying trusted contigs to be used as seeds for read recruitment and analysis


```bash
MetaHopper.py  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  --trusted-contigs Sample01/bins/combined_bins.fasta \
  -o Sample01 -t 24 --memory 128 \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json
```


### Supplying an existing assembly

You can provide a previously generated assembly via --assembly flag. This will bypass assembly with megahit and proceed directly to binning. Reads are still required for composition/coverage-dependent binners TaxVMBP, COMEbin, and MetaBAT. If reads are not available and assembly is provided, MetaHopper with automatically skip TaxVMBP, COMEbin, and MetaBAT. 

```bash
MetaHopper.py -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  --assembly assembly.fasta \
  -o Sample01 -t 24 --memory 128 \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json
```

### Supplying an existing assembly with existing DIAMOND output


```bash
MetaHopper.py  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  --assembly Sample01/assembly/assembly.fasta \
  --diamond-hits Sample01/diamond/hits.tsv \
  -o Sample01 -t 24 --memory 128 \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json
```


### Continuing or reusing previous analysis

To continue an interrupted analysis, supply the previous run directory. The original analysis remains intact. Compatible completed stages are reused. No need to provide other parameters - those are automatically extracted from files already present in the output directory

```bash
MetaHopper.py  --resume -o Sample01  -t 24 --memory 128 \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json
```


## 5. Output directories and files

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

### Viewing and saving bins

Open Sample01.html in a web browser. Bin Summary shows assembly statistics, average coverage, circular contig counts, CheckM scores and the separate completeness/redundancy estimates from the 104 bacterial marker HMMs. Average coverage is weighted by contig length. Circularity is reported when supported by the assembler; missing calls are shown as unknown.

CheckM/QUAST run automatically for eligible prokaryotic candidate bins. Viral, eukaryotic and catch-all taxonomic groups do not receive CheckM scores. The bacterial marker estimates should not be interpreted as completeness estimates for viruses or eukaryotes.

In BinaRena, select contigs, provide a bin name and save the selection. The saved bin list shows sequence length and marker-based completeness/redundancy. Saving another selection under the same name adds those contigs to that bin. **Undo last bin change** reverses the most recent saved selection or other bin edit.

Export the saved bins as a TSV file to retain your selections after closing the report. The HTML does not automatically write edited bin FASTAs to the server.

If PhyloFlash fails, MetaHopper records the failure and continues with the remaining analysis. Its report tab shows the error and the path to logs/phyloflash.log.

Existing runs with an `initial/` directory can still be resumed; their saved layout is retained.

## 6. Downstream genome analysis

The commands below can be run from any directory. Relative input and output paths are interpreted from your current directory. These examples assume Sample01 and the exported TSV are in the locations shown.

### Recover sequences from TSVs exported from interactive binning

Convert the saved bin assignments into a directory containing one FASTA per bin:

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_export.py \
  -i Sample01 --bins Sample01/metahopper_saved_bins.tsv \
  -o Sample01_bins
```

The FASTAs are written to Sample01_bins/bins/. Keep Sample01 available so the helper can retrieve the exact sequences used in the report.

For an ordered graph path exported from the graph viewer:

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_export.py \
  -i Sample01 --path graph_path.tsv -o graph_path.fasta
```

The helper resolves graph segment names against the saved graph, including segment orientation and overlap. The original matching run and graph files must remain available.

### Genome expansion

The expansion helper uses the selected bin FASTAs and the retained reads from the original MetaHopper run. Reads do not need to be supplied again.

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_expand.py \
  -i Sample01 --bins Sample01_bins/bins \
  -o Sample01_expanded \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json \
  -t 24 --memory 128 --skip-annotation
```

Expansion recruits reads competitively against the matching full assembly, then assembles each selected bin's read pool with Unicycler. Conservative, normal and bold assemblies are evaluated against the original bin. Candidates must retain at least 95% of the seed sequence, stay within the permitted size range, and improve assembly contiguity without materially worsening CheckM scores. The original bin is retained if none passes.

CheckM and QUAST run automatically. The `--skip-annotation` flag stops after expansion and quality assessment; omitting it also runs the configured Bakta and PathwayGenie analyses.

| Output | Contents |
| --- | --- |
| `Sample01_expanded/Sample01_expanded.html` | New interactive report for the chosen assemblies |
| `Sample01_expanded/bins/curated/` | Chosen bin FASTAs |
| `Sample01_expanded/quality/` | CheckM and QUAST results for assessed versions |
| `Sample01_expanded/chosen_bins.json` | Selected version for each bin |
| `Sample01_expanded/final/` | Chosen assembly, taxonomy, contig metrics, new PCA coordinates and freshly calculated marker estimates |

The expanded report uses the chosen sequences and recalculated coverage, composition and marker profiles. Keep its exported selections with the expanded run; contig identifiers may differ from the original run.

Use a separate expansion output directory, such as Sample01_expanded alongside Sample01. Repeat the same command to continue an interrupted expansion. No separate quality-assessment helper is needed.

### Metabolic reconstruction with PathwayGenie

Provide a directory of bin FASTAs. This analysis uses Bakta annotations, searches the predicted proteins against the pathway HMMs, uses GenBank coordinates for gene proximity, and retains Bakta pseudogene flags.

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_pathways.py \
  -i Sample01_expanded/bins/curated -o pathways/Sample01 \
  -c /mnt/storage/users/symbio/software/metahopper-config/config.json \
  -t 24 -j 3
```

Open pathways/Sample01/Sample01.html to explore pathways and individual gene components. The heatmap distinguishes detected genes, pseudogenes and genes not detected. A missing hit may reflect an incomplete assembly or a divergent gene rather than true absence. Pathway completeness describes the assayed components, not pathway activity.

### Compare pathway results across samples

Place each sample's pathway output directory under one parent directory, such as pathways/. Then run:

```bash
python /mnt/storage/users/symbio/software/MetaHopper/helper_scripts/metahopper_summary.py \
  -i pathways -o Pathway_summary
```

This produces Pathway_summary/pathway_master.xlsx and Pathway_summary/Pathway_summary.html, with pathway completeness across samples and symbionts and an interactive heatmap for exploring the underlying gene evidence.
