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

### Manual changes

#### CenDetectHOR
Annotations from Google Drive so renamed manually.

Removed invalid records for mPanPan v2:
```
chr11_mat_hsa9	56220641	56216925	C11_mat_hsa9_M4	0	-	56220641	56216925	244,220,120 # HERE
```

Removed invalid records for mPanTro v2:
```
chr10_hap1_hsa12	60290136	60286404	C10_hap1_hsa12_M2	0	+	60290136	60286404	214,108,84 # HERE
chr21_hap1_hsa20	33110147	33077216	C21_hap1_hsa20_M2	0	+	33110147	33077216	214,108,84
```

#### CENP-A CUT&RUN
Our standard MAPQ 1 filter did not work with chr22 mPonPyg2. Removing this filter successfully showed normalized CENP-A peaks intersecting DiMelo-seq data.
```bash
bamCompare \
    -b1 Borang_CENPA_cutnrun.mPonPyg2_hap1hap2_v3.bam \
    -b2 Borang_IgG_cutnrun.mPonPyg2_hap1hap2_v3.bam \
    --operation ratio \
    --binSize 5000 \
    -p 20 \
    -o Borang_CAvsIgG.mPonPyg2_hap1hap2_v3.readcount.ratio.5kbp.bw
```

Rename to original bigWig.
```bash
mv Borang_CAvsIgG.mPonPyg2_hap1hap2_v3.readcount.ratio.5kbp.bw mPonPyg2_CAvsIgG.mPonPyg2_hap1hap2_v3.readcount.ratio.5kbp.minQ1.bw
```
