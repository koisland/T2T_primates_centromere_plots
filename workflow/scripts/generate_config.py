"""
CenSat
ASat_SF
ASat_strand
ASat_HOR
CDR
CENP-A DiMeLo
CENP-A CR 5 kbp
ModDotPlot
"""
import os
import sys
import glob
import yaml
import subprocess

import polars as pl

from concurrent.futures import Future, ProcessPoolExecutor

SCRIPT_DIR = os.path.dirname(__file__)
SRC_SUBSET_BED = os.path.join(SCRIPT_DIR, "subset_bed.sh")
SRC_SUBSET_BW = os.path.join(SCRIPT_DIR, "subset_bw_to_bedgraph.sh")
SRC_MDP = os.path.join(SCRIPT_DIR, "run_mdp.sh")

NAME_MAPPING_CENDETECTHOR = {
    "mGorGor1.matpat.v2": "GorGor",
    "mPanPan1.matpat.v1": "PanPan",
    "mPanTro3.hap1hap2.v1": "PanTro",
    "mPonAbe1.hap1hap2.v3": "PonAbe",
    "mPonPyg2.hap1hap2.v3": "PonPyg",
}
NAME_MAPPING_CDR = {
    "mGorGor1.matpat.v2": "mGorGor1",
    "mPanPan1.matpat.v1": "mPanPan1",
    "mPanTro3.hap1hap2.v1": "mPanTro3",
    "mPonAbe1.hap1hap2.v3": "mPonAbe1",
    "mPonPyg2.hap1hap2.v3": "mPonPyg2",
}
def track_label(path: str, **kwargs):
    return {
        "position": "relative",
        "type": "label",
        "proportion": 0.1,
        "path": os.path.abspath(path),
        "options": {"legend": False, "hide_x": True },
        **kwargs,
    }

def track_mdp(path: str, **kwargs):
    return {
        "position": "relative",
        "type": "selfident",
        "proportion": 1.0,
        "path": os.path.abspath(path),
        "options": { "legend": True, "hide_x": False, "invert": True, "legend_asp_ratio": 1.0, "colorscale": "config/colorscale.tsv" },
        **kwargs
    }

def track_value(path: str, **kwargs):
    return {
        "position": "relative",
        "type": "bar",
        "proportion": 0.15,
        "path": os.path.abspath(path),
        "options": { "legend": False, "hide_x": True, },
        **kwargs
    }

def subset_to_rgn(infile: str, chrom: str, st: int, end: int, outfile: str) -> str:
    cmd = [
        "bash", SRC_SUBSET_BED, infile, chrom, st, end, outfile
    ]
    print(" ".join(cmd))
    subprocess.run(cmd, check=True)
    return outfile

def create_cfg(file: str, asm_dir: str, cfg_dir: str):
    with open(file) as fh:
        sample = os.path.basename(file).replace(".centromeric_regions.bed", "")
        asm = os.path.join(asm_dir, f"{sample}.fa")
        legend_names = (
            "Centromere structure",
            "Alpha-satellite SF",
            "Alpha-satellite SF\nstrand orientation",
            "CENdetectHOR\nannotation"
        )

        for line in fh:
            chrom, st, end, *_ = line.strip().split("\t")
            region_str = f"{chrom}:{st}-{end}"

            bed_strand = os.path.join("data", "asat_strand", f"{sample}.strand.bed")
            bed_renamed_strand = os.path.join("data", "asat_strand", f"{sample}.renamed.strand.bed")
            if not os.path.exists(bed_renamed_strand):
                pl.read_csv(
                    bed_strand,
                    separator="\t",
                    has_header=False,
                    new_columns=("chrom", "st", "end", "name", "score", "strand", "tst", "tend", "item_rgb")
                ).with_columns(
                    name=pl.when(pl.col("strand") == "+")
                    .then(pl.lit("Forward"))
                    .otherwise(pl.lit("Reverse"))
                ).write_csv(
                    bed_renamed_strand,
                    separator="\t",
                    include_header=False
                )

            tracks = [
                track_label(
                    subset_to_rgn(
                        os.path.join("data", "censat", f"{sample}.cenSatv1.0.bed"),
                        chrom, st, end,
                        os.path.join("data", "censat", f"{sample}.{region_str}.cenSatv1.0.bed")
                    ),
                    title=legend_names[0]
                ),
                track_label(
                    subset_to_rgn(
                        os.path.join("data", "asat_sf", f"{sample}.sf.bed"),
                        chrom, st, end,
                        os.path.join("data", "asat_sf", f"{sample}.{region_str}.sf.bed")
                    ),
                    title=legend_names[1]
                ),
                track_label(
                    subset_to_rgn(
                        bed_renamed_strand,
                        chrom, st, end,
                        os.path.join("data", "asat_strand", f"{sample}.{region_str}.strand.bed")
                    ),
                    title=legend_names[2]
                ),
                track_label(
                    subset_to_rgn(
                        os.path.join("data", "asat_hor_CENdetectHOR", f"{NAME_MAPPING_CENDETECTHOR[sample]}_HORannotation_v2.bed"),
                        chrom, st, end,
                        os.path.join("data", "asat_hor_CENdetectHOR", f"{NAME_MAPPING_CENDETECTHOR[sample]}_HORannotation_v2.{region_str}.bed")
                    ),
                    title=legend_names[3]
                ),
                track_label(
                    subset_to_rgn(
                        os.path.join("data", "cdr", f"{NAME_MAPPING_CDR[sample]}_CDR_v1.2.bed"),
                        chrom, st, end,
                        os.path.join("data", "cdr", f"{NAME_MAPPING_CDR[sample]}_CDR_v1.2.{region_str}.bed"),
                    ),
                    proportion = 0.01,
                    title="CDR"
                )
            ]

            # 5mC methylation
            bw_5mc = glob.glob(os.path.join("data", "ont5mc", f"{NAME_MAPPING_CDR[sample]}_ont2patched*.bw"))[0]
            bg_5mc = os.path.join("data", "ont5mc", f"{NAME_MAPPING_CDR[sample]}.{region_str}.bg")
            if not os.path.exists(bg_5mc):
                subprocess.run(["bash", SRC_SUBSET_BW, bw_5mc, chrom, st, end, bg_5mc, "5000"], check=True)
            tracks.append(
                track_value(bg_5mc, title=r"Average CpG methylation\n(% over 5 kbp window)")
            )

            # CENP-A DiMeLo
            # Subset 
            bw_dimelo = glob.glob(os.path.join("data", "cenpa_dimelo", f"{NAME_MAPPING_CDR[sample]}*.bw"))[0]
            bg_dimelo = os.path.join("data", "cenpa_dimelo", f"{NAME_MAPPING_CDR[sample]}.{region_str}.bg")
            if not os.path.exists(bg_dimelo):
                subprocess.run(["bash", SRC_SUBSET_BW, bw_dimelo, chrom, st, end, bg_dimelo, "5000"], check=True)
            tracks.append(
                track_value(bg_dimelo, title="Normalized CENP-A DiMeLo-seq signal\n(relative to IgG over 5 kbp window)")
            )

            # CENP-A CR 5 kbp
            bw_cr = glob.glob(os.path.join("data", "cenpa_cr_5kb", f"{NAME_MAPPING_CDR[sample]}*.bw"))[0]
            bg_cr = os.path.join("data", "cenpa_cr_5kb", f"{NAME_MAPPING_CDR[sample]}.{region_str}.bg")
            if not os.path.exists(bg_cr):
                subprocess.run(["bash", SRC_SUBSET_BW, bw_cr, chrom, st, end, bg_cr, ""], check=True)
            tracks.append(
                track_value(bg_cr, title="Fold enrichment of CENP-A CUT&RUN data\n(relative to IgG over 5 kbp window)")
            )

            # ModDotPlot
            outdir_mdp = os.path.join("data", "moddotplot", sample, region_str)
            if not os.path.exists(outdir_mdp):
                cmd_mdp = ["bash", SRC_MDP, asm, chrom, st, end, outdir_mdp]
                print(" ".join(cmd_mdp))
                subprocess.run(cmd_mdp, check=True)

            tracks.append(
                track_mdp(os.path.join(outdir_mdp, f"{region_str}_abs.bed"))
            )

            config = {
                "settings": dict(
                    format = ["png", "pdf"],
                    transparent = True,
                    dim = [17.0, 17.0],
                    axis_h_pad = 0.1,
                    dpi = 300,
                    layout = "constrained",
                    title = f"{sample}_{region_str}"
                ),
                "tracks": tracks
            }
            tracks.append(
                {
                    "position": "relative",
                    "type": "spacer",
                    "proportion": 0.1,
                }
            )

            for i in range(0,4):
                # censat
                if i == 0:
                    ncols = 2
                # cendetecthor
                elif i == 3:
                    ncols = 4
                # others
                else:
                    ncols = 6
                title=legend_names[i]
                tracks.append(
                    {
                        "title": title,
                        "position": "relative",
                        "type": "legend",
                        "proportion": 0.1,
                        "options": { "index": i, "legend_ncols": ncols },
                    }
                )

            with open(os.path.join(cfg_dir, f"{sample}.{region_str}.yaml"), "wt") as fh:
                yaml.safe_dump(config, fh, allow_unicode=True)

def main():
    # "/project/logsdon_shared/data/PrimateT2T/assemblies"
    asm_dir = sys.argv[1]
    # "/project/logsdon_shared/data/PrimateT2T/regions/"
    regions_dir = sys.argv[2]
    # data/cfg
    outdir = sys.argv[3]
    os.makedirs(outdir, exist_ok=True)

    with ProcessPoolExecutor(max_workers=12, max_tasks_per_child=1) as pool:
        futures: list[Future] =[]
        for file in glob.glob(os.path.join(regions_dir, "*.centromeric_regions.bed")):
            futures.append(pool.submit(create_cfg, file, asm_dir, outdir))

        for f in futures:
            if f.cancelled():
                print(f.exception())
            else:
                _ = f.result()

if __name__ == "__main__":
    raise SystemExit(main())
