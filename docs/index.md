# MetaHopper

MetaHopper.py assembles metagenomic reads, classifies contigs and produces candidate bins for manual curation. CheckM/QUAST and the separate 104-HMM estimates support review in Bin Summary and BinaRena. Default binning is MetaBAT2 and SprayNPray. Optional pooled Unicycler assembly is enabled with `--add-unicycler`.

Start with [running an analysis](usage.md), [reviewing bins](v2.md#2-review-and-save-bins) and [downstream helpers](helpers.md). New run outputs have one layout and one named HTML report. Retired workflow entry points are under `deprecated/`.
