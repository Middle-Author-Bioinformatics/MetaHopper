# Getting started

MetaHopper recovers microbial genome bins from metagenomic reads. The main workflow is assemble, review bins, then expand the chosen bins.

Use the shared installation and configuration provided by your administrator. You do not need to install software or download databases individually.

```bash
conda activate metahopper-lean
cd /path/to/shared/MetaHopper
config=/path/to/shared/config.json
python MetaHopper-supervised.py --version
```

Replace the paths with your shared locations. Keep these variables in the same shell for the following commands.

For installation or configuration details, see the [online documentation](https://metahopper.readthedocs.io/en/latest/installation/).
