# Getting started

MetaHopper is a workflow for recovering microbial genomes from metagenomic sequencing libraries. It combines protein-based taxonomy, sequence composition and read coverage to identify candidate genomes, including those of low-abundance and genome-reduced endosymbionts.

MetaHopper generates candidate bins for manual curation. Export chosen bins for separate genome expansion or pathway analysis.

Use the shared installation and configuration supplied by your administrator.

```bash
conda activate metahopper-lean
cd /path/to/shared/MetaHopper
python MetaHopper.py --version
```

The examples use `config.json` for the prepared configuration; replace it with its actual path. See the [installation guide](https://metahopper.readthedocs.io/en/latest/installation/) for setup.
