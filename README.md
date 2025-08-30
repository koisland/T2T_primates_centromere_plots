# T2T Primates Centromere Plots

## Setup
```bash
conda env create -f env.yaml --name primate_plots
conda activate primate_plots
```

Also need repaired regions and assembly.

## Usage
Download data.
```bash
snakemake -np download_data
```

Generate plots.
```bash
snakemake -np
```