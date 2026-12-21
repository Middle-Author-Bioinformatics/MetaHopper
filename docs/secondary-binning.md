# MetaBAT2, COMEbin and TaxVAMB

## Choose what runs

| `--binning` value | Methods |
| --- | --- |
| Omitted | MetaBAT2 and SprayNPray |
| `metabat,spraynpray` | Same as default; `metabat` aliases `metabat2` |
| `spraynpray` | Genus-level taxonomic partitions only |
| `all` | SprayNPray, MetaBAT2, COMEbin and TaxVAMB |
| `metabat,spraynpray,comebin` | Listed methods only |
| `none` | Skip all final binning |

Comma-separated or space-separated methods are accepted. Without reads, MetaBAT2, COMEbin and TaxVAMB are skipped with a warning. A supplied FASTA can still produce taxonomy, marker profiles and a contig report.

## Curation workflow defaults

MetaBAT2 runs sensitive, standard and specific presets. These are alternatives, not quality rankings. Prokaryotic genus partitions and exported composition-binner candidates receive CheckM/QUAST by default. The independent 104-HMM marker estimates remain visible alongside CheckM.

| Method | Clustering evidence |
| --- | --- |
| SprayNPray | Protein-based taxonomy |
| MetaBAT2 | Composition and mapped depth/variance |
| COMEbin | Composition and coverage, multiple augmented views |
| TaxVAMB | Composition, abundance and taxonomy |

COMEbin and TaxVAMB can be slow on CPUs and are optional. Install/configure their environments before selecting them; see the [installation checklist](installation.md#2-install-all-tools).

## Install all three backends on an existing server

Use the [central installation checklist](installation.md#2-install-all-tools) and the configured shared environments. COMEbin and TaxVAMB remain optional.

## Inputs, reuse and results

Composition/coverage binners use retained prokaryotic contigs of at least 2,500 bp, including unresolved contigs with positive prokaryotic Tiara support. One biological library provides one BAM combining retained paired/single streams. Verified prepared inputs and mapping are reused on resume.

Public FASTAs and memberships are under `bins/<method>/`; native caches, mapping and training intermediates are under `work/binning/`. A minimum exported bin size of 50,000 bp applies to the composition-binner adapters.

COMEbin's verified insufficient-marker-seed condition is recorded as a skip. Other tool failures stop candidate binning and preserve diagnostics for resume. Completed sets are reused.

See [reviewing bins](v2.md) and [outputs](results.md).
