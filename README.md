# MetaHopper

**Pre-shipment development version · Python/Conda · Linux backend**

MetaHopper assembles short-read metagenomes, generates candidate genome bins and
provides a local interactive report for reviewing them. The main documentation
follows **assemble → curate → expand**, using `MetaHopper-supervised.py`.

1. Run read QC, MEGAHIT, taxonomy, MetaBAT2 presets, COMEbin and TaxVAMB.
2. Compare QUAST/CheckM scores and review contigs in the standalone **Bins/BinaRena** HTML.
3. Export the bins you saved as a small TSV; expand and annotate that chosen set on the backend.

The existing **`MetaHopper-unsupervised.py` one-shot workflow is unchanged**. It remains available
for continuous analyses and existing automation. Both routes accept raw reads
with a supplied assembly/GFA; reads are still required.

A bin can contain multiple genomes or strains. Labels, graph connections and
quality estimates should be considered together during review.

## Documentation

The [full manual](docs/index.md) is organized for installation, analysis,
interpretation and server operation. It is readable here on GitHub and configured
as a searchable **MkDocs / Read the Docs** site. The hosted manual is [metahopper.readthedocs.io](https://metahopper.readthedocs.io/en/latest/).

The [single-file user manual](manual/MetaHopper_User_Manual.md) is also available
for reading or editing in Markdown.

| Task | Guide |
| --- | --- |
| Install all tools and reuse or download databases | [Full installation](docs/installation.md) |
| Prepare databases and tool environments | [Configuration](docs/configuration.md) |
| Assemble, curate and expand chosen bins | [Curation workflow](docs/v2.md) |
| Analyze reads or supply an assembly + GFA | [Usage](docs/usage.md) |
| Work with saved runs and collections | [Helpers and collections](docs/helpers.md) |
| Generate separate MetaBAT2, COMEbin or TaxVAMB candidate bins | [Secondary binning](docs/secondary-binning.md) |
| Retain passing pairs, merged fragments and orphans | [Read QC](docs/read-qc.md) |
| Optional Kraken2 cleanup and reference updates | [Kraken2](docs/host-filtering.md) |
| Remove reference-matching host reads before assembly | [Host subtraction](docs/host-filtering.md) |
| Review guarded reassembly and experimental bounded recruitment | [Reassembly](docs/reassembly.md) |
| Understand outputs and evidence | [Results](docs/results.md) |
| Explore bins, annotations and downloads | [Report guide](docs/viewer.md) |
| Share HTML, graphs and sequences offline | [Portable sharing](docs/sharing.md) |
| Review graph coverage and export nodes | [Assembly graphs](docs/graphs.md) |
| Annotate bacterial bins | [Bakta](docs/annotation.md) |
| Assess HMM pathway evidence | [PathwayGenie](docs/pathways.md) |
| Create barcode-style gene-content matrices | [Comparative matrices](docs/gene-content.md) |
| Run jobs and update client reports | [Backend operations](docs/backend.md) |
| Resume work or troubleshoot | [Reuse](docs/resume.md) · [Troubleshooting](docs/troubleshooting.md) |

## Install

Follow the eight numbered tasks in the [full installation guide](docs/installation.md).
It covers the server prerequisites, **all** tool environments, taxonomy-enabled
DIAMOND NR, NCBI taxdump, phyloFlash/SILVA, CheckM 1, the full Bakta database,
configuration and verification. PathwayGenie's HMM panel is bundled.
Existing compatible databases can be reused independently of the new software
environments; see [database setup](docs/installation.md#required-databases).
The repository and recommended checkout are both named `MetaHopper`; the
local clone destination remains configurable.

Install everything once; choose analyses per sample. Separate environments avoid
dependency conflicts. Keep the complete checkout together, including report
JavaScript/CSS and `pathwaygenie/`. Keep your site configuration outside Git and
preserve existing working databases when updating the code.

## Run, review and export

The two active pipeline commands are `MetaHopper-supervised.py` and
`MetaHopper-unsupervised.py`. Both show all supported flags with `--help`
(`--help_all` is an alias), using one shared parser. Workflow-only options are
explicitly grouped. Old launchers are under `deprecated/`; shared implementation
is under `helper_script/_internal/`.

```bash
conda activate metahopper-lean

python "$HOME/bin/MetaHopper/MetaHopper-supervised.py" \
  -1 /data/reads/Sample01_R1.fq.gz -2 /data/reads/Sample01_R2.fq.gz \
  -o /data/project/Sample01 -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 --rescue-eukarya \
  --binning metabat2 comebin taxvamb
```

This stops at the candidate-bin report. Copy `metahopper_report.html` to your
computer, review bins, and choose **Export saved bins (.tsv)**. See the
[curation workflow](docs/v2.md) for expansion, annotation, graph loading and resume.
Optional [Kraken2 cleanup](docs/host-filtering.md) runs before MEGAHIT when requested.

Standalone tools remain in `helper_script/`; required shared code and report
assets are in `helper_script/_internal/`. There is no additional CLI dispatcher.
See [helpers and collections](docs/helpers.md).

For the existing one-shot analysis:

```bash
python "$HOME/bin/MetaHopper/MetaHopper-unsupervised.py" \
  -1 /data/reads/Sample01_R1.fq.gz -2 /data/reads/Sample01_R2.fq.gz \
  -o /data/project/Sample01_onepass -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 --checkm --annotate bakta --pathways pathwaygenie
```

This retains its existing reassembly/inspection defaults and portable ZIP.
See [usage](docs/usage.md#one-shot-workflow-with-metahopperpy) for that route.

## Local report sharing

For curation, share the standalone HTML and return the exported TSV to the backend.
For the one-shot workflow, share `RUN/metahopper_portable.zip` through your project’s shared folder.
Recipients extract the entire ZIP and open `metahopper_report.html`.
See [server use and local reports](docs/backend.md) for refresh commands.

## Current capabilities and versioning

The current code includes length/coverage-scaled assembly graphs, hover evidence,
selected-node TSV/FASTA exports, BinaRena zoom/pan, per-bin Bakta freshness checks,
Vidania translation table 11, bundled PathwayGenie and comparative gene-content
matrices. Matrices are separate cohort reports. Missing annotations/HMM hits do not prove gene absence.

The one-shot runtime uses **1.227**, retaining its pre-shipment 1.XXX numbering.
The curation entry point records its own V2 development version in each run.
The one-shot report includes a portable results ZIP, sequence
copy/BLAST actions, explicit scatter zoom controls and component-level graph
exploration. [Bounded k-mer recruitment](docs/reassembly.md) is experimental and
off by default.
Historical run manifests remain unchanged.
Record the chosen entry point's `--version` and `git rev-parse HEAD` for provenance.
See [version history](docs/releases.md) and [historical changes](CHANGES.md).

## Build the manual

```bash
python3 -m venv .venv-docs
. .venv-docs/bin/activate
python -m pip install -r requirements-docs.txt
python -m mkdocs build --strict
python -m mkdocs serve
```

Documentation CI checks the build and internal links. The
[documentation guide](docs/documentation.md) defines the standard for new pages,
hosting and maintenance. See [development validation](docs/reference.md#development-validation)
for pipeline tests and their limits.
