# Getting started

MetaHopper recovers microbial genome bins from metagenomic reads. The main workflow is assemble, review bins, then expand the chosen bins.

Use the shared installation and configuration provided by your administrator. You do not need to install software or download databases individually.

```bash
conda activate metahopper-lean
repo=/path/to/shared/MetaHopper
config=/path/to/shared/config.json
python "$repo/MetaHopperV2.py" --version
```

Replace the two paths with your shared locations. Keep these variables in the same shell for the following commands.

For installation or configuration details, see the [online documentation](https://metahopper.readthedocs.io/en/latest/installation/).
