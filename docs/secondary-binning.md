# MetaBAT2, COMEbin and TaxVAMB

For assembling and reviewing candidate bins, start with the
[curation workflow](v2.md). This page explains the methods and retains the
one-shot integration reference below.

Choose binning directly in **`MetaHopper-unsupervised.py`**. It is off by default and runs
after the core analysis; the main invocation and taxonomic partitions stay familiar.

```bash
python "$HOME/bin/MetaHopper/MetaHopper-unsupervised.py" --resume /data/project/Sample01 \
  --binning metabat2
```

For neural alternatives after installing/configuring their environments:

```bash
python "$HOME/bin/MetaHopper/MetaHopper-unsupervised.py" --resume /data/project/Sample01 \
  --binning comebin taxvamb
```

The same options work on a new run alongside `-1`, `-2`, `-o` and `-c`.
Resume remembers selected methods; use `--binning none` to disable them.

| Method | Clustering evidence | Role |
| --- | --- | --- |
| MetaBAT2 | Composition and mapped-read depth/variance | Simpler CPU baseline |
| COMEbin | Composition and coverage, multiple augmented views | Unsupervised neural alternative |
| TaxVAMB | Composition, abundance and taxonomy | Semi-supervised taxonomy-aware alternative |

Taxonomy filtering does not make MetaBAT2 or COMEbin taxonomy-constrained.
TaxVAMB receives saved MetaHopper lineages and normally refines them with
Taxometer. This integration is not a reproduction of the papers' benchmarks.

## Install all three backends on an existing server

Use the [single installation checklist](installation.md#2-install-all-tools):
step 2 installs QUAST, MetaBAT2, COMEbin and Vamb/TaxVAMB on CPUs; step 5 connects
COMEbin to CheckM data; step 7 writes/updates the launchers and runs diagnostics.
There is no second installation sequence to follow here.

The relevant environments are `mh-quast`, `mh-metabat2`, `mh-comebin` and
`mh-taxvamb`. COMEbin has its own CPU PyTorch runtime; TaxVAMB uses Vamb 5.0.4
and CPU PyTorch 2.6.0. Neither needs a second NR/GTDB/MMseqs taxonomy download.
COMEbin uses bundled markers and the existing CheckM 1 data.

## Curation workflow defaults

`MetaHopper-supervised.py` runs all three backends by default, alongside six taxonomic
ranks. MetaBAT2 produces sensitive, standard and specific presets. These are
alternative partitions of the **same original contigs**, not separate organisms.
With `--checkm`, prokaryotic genus taxonomy bins and exported additional-binner
bins receive QUAST and CheckM evaluation before the report opens. This candidate
quality assessment is optional; the default run stops after binning and the report.

One biological library yields one BAM combining retained paired/single streams.
Saved mean coverage is reused for the plot, but a new sorted mapping is needed
for the binners' prepared reference and is cached for resume.

COMEbin may report **insufficient marker seeds** on small/fragmented inputs.
The known, verified seed-initialization failure is recorded as a skip; TaxVAMB
and other completed sets remain available. Other tool failures stop the run.
CPU neural binning can take hours or longer; use a prepared run for a short
teaching demonstration. See [curation commands and presets](v2.md).

## One-shot workflow with MetaHopper-unsupervised.py

The sections below describe the existing one-shot integration, where additional
binning is off by default and uses the consolidated final assembly. Its behavior
has not changed.

## Choose what runs

| Main pipeline option | Backends requested |
| --- | --- |
| No `--binning` on a new run | None |
| `--binning metabat2` | MetaBAT2 only |
| `--binning comebin taxvamb` | COMEbin and TaxVAMB |
| `--binning metabat2 comebin taxvamb` | All three, sequentially, sharing prepared inputs/BAMs |
| `--binning none` on resume | Clear saved binning choices |

A bare `--binning` needs method names; there is no implicit all-methods mode.
Resume otherwise remembers the prior selection.

For example, from the directory containing a completed `APHALN_SEG35A` run:

```bash
git -C "$repo" pull --ff-only
python "$repo/MetaHopper-unsupervised.py" --resume APHALN_SEG35A \
  -c "$config" -t 24 --memory 128 \
  --binning metabat2 comebin taxvamb
```

A compatible full run contains `run.json`, final consolidated FASTA,
`final/classification/contig_classification.tsv`, source provenance,
`qc/read_manifest.json`, retained QC FASTQs (or retained host-filtered reads),
and the original checkpoints. A directory listing shows the layout, not the
integrity of those files. The saved raw input/configuration paths must remain
accessible for the normal main-pipeline validation. Use the full run directory,
not the extracted portable ZIP. Do not use `--force-overwrite` for reuse.

## Inputs, reuse and results

All methods use the current consolidated final assembly, restricted to positively
classified **Bacteria/Archaea contigs of at least 2,500 bp**. Eukaryotic, viral and
unresolved contigs are excluded; `selection.tsv` records every decision. Retained
original and accepted reassembled contigs can both qualify.

The first binning invocation maps the retained QC reads (paired, merged and
orphan streams, or post-host-subtraction reads) to that exact contig set. Core
coverage mappings are streamed and do not leave the position-sorted BAMs these
backends require. This extra mapping is necessary once; compatible BAMs and
completed method results are verified and reused. It does not require repeating
QC, assembly or taxonomy when their checkpoints still match.

| Output under `RUN/binning/` | Contents |
| --- | --- |
| `selection.tsv`, `contigs.tsv`, `taxonomy.tsv` | Input filtering and saved taxonomy |
| `source_provenance.tsv` | Original/reassembled source records, if available |
| `<method>/bins/*.fasta` | Additional candidate genome bins |
| `<method>/membership.tsv`, `summary.tsv`, `unbinned.fasta` | Assignments, statistics and unexported contigs |
| `<method>/result.json`, `run.log` | Completion, checksums, commands and diagnostic output |
| `bams/`, `<method>/raw/` | Local mapping/training intermediates; excluded from portable ZIP |

Candidate bins remain separate from the main taxonomic partitions. Quality
values are unassessed until separately evaluated; mixed-genus flags are review
hints, not contamination estimates. Minimum bin export size is 50,000 bp.
Native backends can suppress small clusters, so `unbinned.fasta` means not in an
exported candidate bin, not necessarily never assigned internally.

The main portable ZIP includes verified current candidate FASTAs, membership,
summary and provenance files. Incomplete/stale candidates are explicitly omitted
with a note in the portable manifest. Previous incompatible binning versions are
retained in `.previous-*` folders and excluded from that ZIP.

Failures exit nonzero, preserve diagnostics and leave core results available.
Resume retries failed methods and reuses compatible prepared inputs/mapping.
A changed input/configuration or `--force-overwrite` preserves the old version
and creates current results. Neural runs can require substantial RAM/GPU time;
CPU mode is supported but can be slow.

Adapters are regression-tested with synthetic command-contract fixtures and
real BAM sorting/indexing. Biological accuracy, full neural training and GPU
compatibility still require validation with your installed backends and data.

Installation sources: [COMEbin package dependencies](https://bioconda.github.io/recipes/comebin/README.html),
[Vamb 5.0.4 dependency pins](https://github.com/RasmussenLab/vamb/blob/v5.0.4/pyproject.toml),
[CheckM reference-data configuration](https://ecogenomics.github.io/CheckM/installing/reference_data.html).

Upstream references: [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/),
[COMEbin](https://github.com/ziyewang/COMEBin),
[Vamb/TaxVAMB](https://vamb.readthedocs.io/en/stable/).
