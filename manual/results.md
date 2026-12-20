# Output directories and files

## Supervised output

| Path within the run | Contents |
| --- | --- |
| `<output-directory-name>.html` | Interactive candidate bins and BinaRena |
| `v2_run.json` | Saved run metadata and status |
| `initial/qc/` | Read quality and retained reads |
| `initial/megahit/` or `initial/assembly/` | Preliminary assembly and matching graph |
| `initial/classification/` | ORFs, Tiara evidence and contig taxonomy |
| `initial/diamond/hits.tsv` | Protein homology search results |
| `initial/final/assembly/consolidated_contigs.fasta` | Catalogue for converting saved bin TSVs |
| `initial/final/bins/<rank>/` | Taxonomic bin FASTAs |
| `binning/<method>/bins/` | Additional candidate FASTAs |
| `quality/quality.tsv` | Optional CheckM and QUAST results |

## Unsupervised output

| Path within the run | Contents |
| --- | --- |
| `run.json`, `pipeline.log` | Saved settings and analysis log |
| `qc/` | Read QC and retained reads |
| `megahit/` or `assembly/` | Preliminary assembly and graph |
| `classification/` | ORFs, Tiara evidence and contig taxonomy |
| `diamond/hits.tsv` | Protein homology search results |
| `bins/<rank>/` | Preliminary taxonomic bins |
| `reassembly/` | Targeted reassembly candidates |
| `final/assembly/consolidated_contigs.fasta` | Final retained assembly |
| `final/bins/<rank>/` | Final genome FASTAs and bin summaries |
| `final/classification/contig_classification.tsv` | Final contig taxonomy and metrics |
| `final/checkm.tsv` | Optional CheckM results |
| `final/annotation/<rank>/` | Bakta genome annotations |
| `final/pathways/<rank>/` | PathwayGenie results |
| `<output-directory-name>.html` | Interactive report |

Optional analysis directories exist only after their respective modules have been run.
