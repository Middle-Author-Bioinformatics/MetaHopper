# Bakta annotation

Bakta targets bacterial genomes and plasmids. Supply a folder containing one
FASTA file per bacterial genome. Select the bins before running annotation;
the helper processes all supplied FASTAs. An explicit non-bacterial `domain` in
annotation metadata causes that bin to be skipped.

Add the standard prepared Bakta database to your existing configuration:

```json
{
  "bakta_db": "/data/databases/bakta/db",
  "bakta_args": ["--skip-plot"]
}
```

These are additions to the complete existing JSON object. They do not replace
`diamond_db`, `taxdump` or your other settings. To invoke Bakta in a separate
conda environment, merge this entry into `tools`:

```json
"bakta": ["conda", "run", "--no-capture-output", "-n", "bakta_env", "bakta"]
```

## Annotate a folder of genomes

```bash
python helper_scripts/metahopper_annotate.py \
  -i /data/project/Sample01/bins/curated -o /data/pathways/Sample01 \
  -c /path/to/config.json -t 24 -j 3
```

This runs Bakta followed by bundled PathwayGenie on every supplied genome. It
writes a separate pathway report and preserves the main dashboard. PathwayGenie
uses the active Python environment and bundled HMMs and rules automatically.
The only analysis options are `-i`, `-o`, `-c`, `-t` and `-j`.

The main pipeline stops for curation. Run annotation after exporting or expanding
the chosen bins. Repeat the same command to continue after a failure; valid
completed results are reused. Choose a new output folder to start a fresh analysis.

Bakta uses metagenome CDS prediction by default (`--meta`), preserves contig
headers, and does not mark all contigs complete or circular.
The default translation table is 11, including for Vidania. Nasuia, Zinderia and
Spiroplasma labels provide code-4 hints. Conflicting code hints require explicit metadata.
Verify code choices for your genomes; taxon hints do not prove the genetic code.

For per-bin overrides, add `"annotation_metadata": "annotation_metadata.tsv"`
to the config. Relative database and metadata paths resolve from that config.

```tsv
rank	bin	translation_table
curated	Spiroplasma	4
curated	Sodalis	11
```

Create this as a tab-delimited file.
The bin value is the input filename stem. The helper uses the internal partition
name `curated`; use that value in `rank`, or leave `rank` blank. An optional
`domain` column can override the assumption that supplied genomes are bacterial.
Codes 4, 11 and 25 are supported; the general default is 11. Managed parameters
cannot be replaced through `bakta_args`; other Bakta options can be supplied as
an array. The standard Bakta database is required now; additional specialist
databases are not required by this integration.

## Outputs and later modules

Bakta outputs are under `OUT/annotation/curated/`:

| Output | Contents |
| --- | --- |
| `summary.tsv` | Per-bin status, reason, genetic code, sequence size and feature counts |
| `annotation_manifest.json` | Tool/database identity, bin results and module status |
| `<bin>/bakta/annotation.*` | Raw Bakta GenBank, GFF3, proteins, feature DNA, JSON, TSV and other outputs |
| `<bin>/features.tsv` | Normalized contig/locus IDs, feature type, 1-based inclusive coordinates, strand, gene, product and db cross-references |
| `<bin>/result.json` | Input/configuration fingerprint and completed/failed/skipped state |
| `<bin>/modules.json` | Per-bin entry points and status for downstream modules |

The helper writes a separate HTML pathway report. Raw Bakta outputs and
normalized features remain under `OUT/annotation/curated/`. See
[pathway analysis](https://metahopper.readthedocs.io/en/latest/pathways/) for the
heatmap, pseudogene states and evidence downloads.

The cache considers input bytes, Bakta version, command prefix, database version
metadata, selected code, mode and extra options. Database content is not hashed
in full; choose a new output folder if a database was changed in place without
updating its version metadata. Previous successful outputs remain available until a new
annotation completes, while a failed rerun is marked failed rather than current.

The annotation helper runs both Bakta and PathwayGenie. Dedicated BGC and
virulence screens are separate analyses. Unrun modules remain `not_run`.
[PathwayGenie](pathways.md) provides the HMM pathway evidence. Future modules can consume the same
`.faa`, `.gbff`, coordinates and locus IDs through `modules.json`. Bakta's own
expert annotations are retained in its raw output; they are separate from a
future dedicated screening workflow.
