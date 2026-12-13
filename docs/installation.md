# Full installation

Follow steps 1–8 on a **Linux x86-64 server**, using the same Bash session.
Install the tools once, then choose which analyses to run for each sample.
For an existing installation, see [Update an existing server](#update-an-existing-server).

## Installation at a glance

Activate **metahopper-lean** for your work. MetaHopper calls the other tool
environments automatically through one configuration file. Separate environments
keep their Python and PyTorch requirements from conflicting.

The steps below install the tools for both the curation workflow and the existing
one-shot workflow. **CPU operation is the default**; no GPU or CUDA installation
is needed. Install once; the command you run determines which analyses happen.

### Software

| Software | Purpose |
| --- | --- |
| fastp | Read preprocessing and quality control |
| MEGAHIT | Metagenomic assembly |
| Prodigal | Gene prediction |
| DIAMOND | Protein searches and taxonomic assignment |
| Tiara | Prokaryotic and eukaryotic sequence classification |
| phyloFlash | SSU rRNA profiling and assembly |
| BWA | Read mapping |
| Bowtie2 | Read mapping and recruitment |
| Minimap2 | Sequence alignment |
| SAMtools | Alignment processing |
| Unicycler | Targeted bin reassembly |
| CheckM (1.2.3) | Genome quality assessment |
| Bakta (1.10.3) | Bacterial genome annotation |
| HMMER | Protein family searches |
| PathwayGenie (bundled) | Metabolic pathway reconstruction |
| MAFFT | Multiple sequence alignment |
| IQ-TREE | Phylogenetic reconstruction |
| QUAST | Assembly size, fragmentation and N50 |
| MetaBAT2, COMEbin and TaxVAMB | Candidate genome bins for comparison |
| Kraken2 | Optional removal of classified eukaryotic reads before assembly |

See [software installation](#2-install-all-tools) for commands and supporting
dependencies.

## 1. Prepare the server

On Ubuntu/Debian, install the basic utilities:

```bash
sudo apt-get update
sudo apt-get install -y git wget tar gzip bzip2 ca-certificates
```

If Conda/Mamba is already installed, skip the Miniforge installation below.
If Conda is installed without Mamba, use `conda install -n base -c conda-forge mamba`.

For a new installation, download and install
[Miniforge](https://github.com/conda-forge/miniforge#install):

```bash
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init bash
```

Examples keep software under `$HOME/bin/MetaHopper` and databases under
`$HOME/databases/metahopper`. These are directory paths, not additional setup
variables. If your group has prepared databases, use their full paths in step 7
and skip those downloads. A new NR download/build needs terabyte-scale free space.

```bash
mkdir -p "$HOME/bin" "$HOME/databases/metahopper" "$HOME/.config/metahopper"
```

## 2. Install all tools

Download MetaHopper:

```bash
git clone https://github.com/Middle-Author-Bioinformatics/MetaHopper.git \
  "$HOME/bin/MetaHopper"

cd "$HOME/bin/MetaHopper"
```

Create the main environment and add plotting and reference-tree tools:

```bash
mamba env create -f environment.yml

mamba install -y -n metahopper-lean --override-channels \
  -c conda-forge -c bioconda matplotlib umap-learn mafft iqtree
```

Install Tiara for prokaryotic/eukaryotic sequence classification:

```bash
mamba create -y -n mh-tiara --override-channels \
  -c conda-forge -c bioconda tiara
```

Install phyloFlash for SSU rRNA profiling:

```bash
mamba create -y -n mh-phyloflash --override-channels \
  -c conda-forge -c bioconda 'phyloflash>=3.4' \
  r-ggdendro r-gtable r-reshape2 r-ggplot2 r-optparse
```

Install Unicycler for targeted bin reassembly:

```bash
mamba create -y -n unicycler_env --override-channels \
  -c conda-forge -c bioconda unicycler
```

Install CheckM 1 for genome quality assessment:

```bash
mamba create -y -n checkm_env --override-channels \
  -c conda-forge -c bioconda python=3.9 checkm-genome=1.2.3 'setuptools<81'
```

Install Bakta for bacterial genome annotation:

```bash
mamba create -y -n bakta_env --override-channels \
  -c conda-forge -c bioconda bakta=1.10.3 pyhmmer=0.10.15
```

Install QUAST and the three CPU binning backends:

```bash
mamba create -y -n mh-quast --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda quast=5.3.0

mamba create -y -n mh-metabat2 --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda 'metabat2>=2.18'

mamba create -y -n mh-comebin --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda python=3.12 comebin=1.1.0 pytorch-cpu \
  checkm-genome=1.2.3 'setuptools<81'

mamba create -y -n mh-taxvamb --override-channels --strict-channel-priority \
  -c conda-forge python=3.12 pip

conda run --no-capture-output -n mh-taxvamb \
  python -m pip install 'torch==2.6.0' --index-url https://download.pytorch.org/whl/cpu

conda run --no-capture-output -n mh-taxvamb \
  python -m pip install 'vamb==5.0.4'
```

MetaBAT2 includes its coverage-summary executable. COMEbin includes its marker
libraries and dependencies; it shares the CheckM data registered in step 5.
TaxVAMB is included in **Vamb**, rather than installed as a separate package.
The two neural tools use different PyTorch environments; keep the commands above
in that order. Their supporting packages are resolved automatically.

Install Kraken2 and its low-complexity masking tools. Read cleanup remains off
until a run explicitly supplies `--kraken2-db`:

```bash
mamba create -y -n mh-kraken2 --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda kraken2 blast
```

Activate the main environment for the remaining steps:

```bash
conda activate metahopper-lean
```

These commands create new environments. If one already exists, check
`conda env list` before rerunning its installation.
Keep all downloaded MetaHopper files and subfolders together, including `pathwaygenie/`.

## Required databases

Steps 3–6 download and prepare these four resources:

| Database | Used for |
| --- | --- |
| NCBI NR + accession-to-taxid mapping + taxdump | Protein searches and taxonomy |
| SILVA 144, preformatted for phyloFlash | SSU rRNA profiling |
| CheckM 1 reference data | Genome quality assessment |
| Bakta full database, schema 5 | Bacterial genome annotation |

Kraken2 uses a separate optional database described below.

Tiara models and PathwayGenie's HMM libraries are bundled with their software.
The Bakta downloader also initializes AMRFinderPlus data.

The download commands use `$HOME/databases/metahopper`. Existing compatible
copies can be reused; supply their full paths to the configuration helper in
step 7. CheckM also needs its registration in step 5.

## 3. Download taxonomy and build the NR database

Download and extract NCBI Taxonomy:

```bash
mkdir -p "$HOME/databases/metahopper/taxdump"
cd "$HOME/databases/metahopper/taxdump"

wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
tar -xzf taxdump.tar.gz
```

Download NR and its protein-to-taxonomy mapping:

```bash
mkdir -p "$HOME/databases/metahopper/nr/tmp"
cd "$HOME/databases/metahopper/nr"

wget -c https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz

wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz
```

Build the DIAMOND database with taxonomy support. Keep all three `--taxon*`
options; MetaHopper needs them for taxonomic assignment.

```bash
diamond makedb --in nr.gz --db "$HOME/databases/metahopper/nr/nr" \
  --taxonmap prot.accession2taxid.FULL.gz \
  --taxonnodes "$HOME/databases/metahopper/taxdump/nodes.dmp" \
  --taxonnames "$HOME/databases/metahopper/taxdump/names.dmp" \
  --threads 24 \
  --tmpdir "$HOME/databases/metahopper/nr/tmp"
```

The output is `$HOME/databases/metahopper/nr/nr.dmnd`.

## 4. Download the prepared phyloFlash database

Download the preformatted [SILVA 144 database](https://doi.org/10.5281/zenodo.23525549):

```bash
mkdir -p "$HOME/databases/metahopper/phyloflash"
cd "$HOME/databases/metahopper/phyloflash"

wget -c https://zenodo.org/records/23525549/files/144.tar.gz
tar -xzf 144.tar.gz
```

The database directory is `$HOME/databases/metahopper/phyloflash/144`.

## 5. Download and register CheckM 1 data

Download the [CheckM 1 reference data](https://doi.org/10.5281/zenodo.7401545).
Use CheckM 1; CheckM2 is not a substitute for this integration.

```bash
mkdir -p "$HOME/databases/metahopper/checkm"
cd "$HOME/databases/metahopper/checkm"

wget -c https://zenodo.org/records/7401545/files/checkm_data_2015_01_16.tar.gz
tar -xzf checkm_data_2015_01_16.tar.gz
```

Register the database with CheckM:

```bash
conda run --no-capture-output -n checkm_env \
  checkm data setRoot "$HOME/databases/metahopper/checkm"

conda env config vars set -n mh-comebin \
  CHECKM_DATA_PATH="$HOME/databases/metahopper/checkm"
```

## 6. Download the full Bakta database

Run the downloader inside `bakta_env` to get a database compatible with the
installed Bakta version:

```bash
mkdir -p "$HOME/databases/metahopper/bakta"

conda run --no-capture-output -n bakta_env bakta_db download \
  --output "$HOME/databases/metahopper/bakta" \
  --type full
```

The database directory is `$HOME/databases/metahopper/bakta/db`.

For optional Kraken2 cleanup, prepare a mixed database with relevant eukaryotic
and prokaryotic references; see [Kraken2 database setup](host-filtering.md#prepare-a-database).
A human-only host reference does not provide broad insect-host coverage.

## 7. Write the configuration and verify the installation

Create your configuration with one command:

```bash
python "$HOME/bin/MetaHopper/helper_script/metahopper_config.py"
```

The script creates `~/.config/metahopper/config.json`, checks the database paths
and writes launchers for all installed environments, including QUAST, the three
binners and Kraken2. One configuration works for both entry points. Existing
configuration files are preserved.

For databases already available on a shared server, set their paths directly:

```bash
python "$HOME/bin/MetaHopper/helper_script/metahopper_config.py" \
  --nr /data/databases/nr/nr.dmnd \
  --taxdump /data/databases/taxdump \
  --phyloflash-db /data/databases/phyloflash/144 \
  --bakta-db /data/databases/bakta/db
```

Replace `/data/databases/` with the actual shared locations. Register the shared
CheckM path in **both** commands in step 5. PathwayGenie's HMM panel is bundled;
Kraken2's database is selected per run using `--kraken2-db`.

### Individual installation checks

Activate the main environment and run the checks below:

```bash
conda activate metahopper-lean
cd "$HOME/bin/MetaHopper"

python MetaHopperV2.py --version
python MetaHopper.py --version
python helper_script/metahopper_pathways.py check

diamond dbinfo --db "$HOME/databases/metahopper/nr/nr.dmnd"

conda run --no-capture-output -n mh-tiara tiara-test

conda run --no-capture-output -n mh-phyloflash \
  phyloFlash.pl -dbhome "$HOME/databases/metahopper/phyloflash/144" -check_env

conda run -n unicycler_env unicycler --version

conda run -n bakta_env bakta --version
conda run -n mh-quast quast --version
conda run -n mh-taxvamb python -m pip check
```

These are basic software checks. Follow with a representative sample run.

### Save a diagnostic log

To collect the checks and additional diagnostics in a file, replace `First Last` with your name:

```bash
python3 "$HOME/bin/MetaHopper/helper_script/metahopper_diagnostics.py" --name "First Last" --v2
```

The log is saved in your current folder as `First_Last_metahopper.log`.
The script prints the full filename when finished. Send that file to your
instructor, even if some checks fail. Repeated runs keep previous logs and
add a timestamp to the new filename.

The diagnostic checks the configuration file, database paths, Conda environments,
Python dependencies, core tool locations, bundled PathwayGenie and Tiara tests,
phyloFlash dependencies, Unicycler, CheckM's interface and registered database,
and Bakta's version and database compatibility. With `--v2` it also checks QUAST,
all three binner interfaces and key CPU model dependencies. Command output and errors are
recorded with a PASS/FAIL summary. It continues after failed checks and limits
each command to three minutes; use `--timeout 600` if a slower system needs longer.

You do not need to activate an environment first. The script uses Python's
standard library and calls the installed Conda environments itself. For a
configuration in another location, add `-c /path/to/config.json`.
It only collects diagnostics and runs bundled checks; it does not download or
repair software/databases or run a complete metagenome analysis.

## 8. Run a sample

```bash
conda activate metahopper-lean

python "$HOME/bin/MetaHopper/MetaHopperV2.py" \
  -1 /data/reads/Sample01_R1.fq.gz \
  -2 /data/reads/Sample01_R2.fq.gz \
  -o /data/project/Sample01 \
  -c "$HOME/.config/metahopper/config.json" \
  -t 24 --memory 128 --rescue-eukarya \
  --binning metabat2 comebin taxvamb --binning-device cpu
```

Choose threads/memory for your server and replace the sample paths. This stops
at the bins/BinaRena report, ready for [manual review](v2.md#2-review-and-save-bins).
See [usage](usage.md) for supplied assemblies, one-shot analyses and reuse.

## Update an existing server

Pull software updates from your existing checkout:

```bash
git -C "$HOME/bin/MetaHopper" status --short
git -C "$HOME/bin/MetaHopper" pull --ff-only origin main

python "$HOME/bin/MetaHopper/helper_script/metahopper_config.py" \
  --add-tools --output "$HOME/.config/metahopper/config.json"

python "$HOME/bin/MetaHopper/helper_script/metahopper_diagnostics.py" \
  --name "First Last" --v2
```

`--add-tools` adds missing launchers, preserves custom launchers/database paths
and saves a backup beside the config. If you use `config.v2.json`, pass that path
with `--output` and use it with `-c` in the diagnostic and analysis commands.
Install only missing environments from step 2, then register COMEbin's CheckM
path from step 5. Existing working environments and databases can stay in place.
A previously configured `quast_env` launcher is preserved; use `mh-quast` if the
old environment is broken. See [report refresh](backend.md#refresh-a-local-report)
after updating the code.
