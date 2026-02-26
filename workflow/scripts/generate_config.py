"""
CenSat
ASat_SF
ASat_strand
CenDetectHOR
ASat_HOR
CDR
CENP-A CR 5 kbp
CENP-A DiMeLo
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
LEGEND_NCOLS = {
    "Centromere structure": 2,
    "Alpha-satellite SF": 6,
    "Alpha-satellite SF\nstrand orientation": 6,
    "Alpha-satellite HOR": 4,
    "CENdetectHOR\nannotation": 4,
}


def track_label(path: str, **kwargs):
    return {
        "position": "relative",
        "type": "label",
        "proportion": 0.1,
        "path": os.path.abspath(path),
        "options": {"legend": False, "hide_x": True},
        **kwargs,
    }


def track_mdp(path: str, **kwargs):
    return {
        "position": "relative",
        "type": "selfident",
        "proportion": 1.0,
        "path": os.path.abspath(path),
        "options": {
            "legend": True,
            "hide_x": False,
            "invert": True,
            "legend_asp_ratio": 1.0,
            "colorscale": "config/colorscale.tsv",
        },
        **kwargs,
    }


def track_value(path: str, **kwargs):
    return {
        "position": "relative",
        "type": "bar",
        "proportion": 0.15,
        "path": os.path.abspath(path),
        "options": {
            "legend": False,
            "hide_x": True,
        },
        **kwargs,
    }


def subset_to_rgn(infile: str, chrom: str, st: int, end: int, outfile: str) -> str:
    cmd = ["bash", SRC_SUBSET_BED, infile, chrom, st, end, outfile]
    print(" ".join(cmd))
    subprocess.run(cmd, check=True)
    return outfile


def format_sf_bed(infile: str, outfile: str, sf_key: str) -> None:
    if not os.path.exists(outfile):
        df_sf = pl.read_csv(
            infile,
            separator="\t",
            has_header=False,
            new_columns=(
                "chrom",
                "st",
                "end",
                "name",
                "score",
                "strand",
                "tst",
                "tend",
                "item_rgb",
            ),
        )
        df_sf_key = pl.read_csv(
            sf_key,
            separator="\t",
            has_header=False,
            columns=(0, 1),
            new_columns=("sf", "mon"),
        )

        (
            df_sf.join(
                df_sf_key,
                left_on="name",
                right_on="mon",
                how="left",
            )
            .with_columns(name=pl.col("sf") + "_" + pl.col("name"))
            .drop("sf")
            .write_csv(outfile, separator="\t", include_header=False)
        )


def format_sf_strand_bed(infile: str, outfile: str) -> None:
    if not os.path.exists(outfile):
        pl.read_csv(
            infile,
            separator="\t",
            has_header=False,
            new_columns=(
                "chrom",
                "st",
                "end",
                "name",
                "score",
                "strand",
                "tst",
                "tend",
                "item_rgb",
            ),
        ).with_columns(
            name=pl.when(pl.col("strand") == "+")
            .then(pl.lit("Forward"))
            .otherwise(pl.lit("Reverse"))
        ).write_csv(outfile, separator="\t", include_header=False)


def format_hor_bed(infile: str, outfile: str) -> None:
     if not os.path.exists(outfile):
        pl.read_csv(
            infile,
            separator="\t",
            has_header=False,
            new_columns=(
                "chrom",
                "st",
                "end",
                "name",
                "score",
                "strand",
                "tst",
                "tend",
                "item_rgb",
            ),
        ).with_columns(
            name=pl.col("name").str.extract(r"^(.+)\.")
        ).write_csv(outfile, separator="\t", include_header=False)


def create_cfg(file: str, asm_dir: str, cfg_dir: str):
    with open(file) as fh:
        sample = os.path.basename(file).replace(".centromeric_regions.bed", "")
        asm = os.path.join(asm_dir, f"{sample}.fa")
        legend_names = (
            "Centromere structure",
            "Alpha-satellite SF",
            "Alpha-satellite SF\nstrand orientation",
            "Alpha-satellite HOR",
            "CENdetectHOR\nannotation",
        )

        for line in fh:
            chrom, st, end, *_ = line.strip().split("\t")
            region_str = f"{chrom}:{st}-{end}"
            print(f"On {region_str}")
            bed_strand = os.path.join("data", "asat_strand", f"{sample}.strand.bed")
            bed_renamed_strand = os.path.join(
                "data", "asat_strand", f"{sample}.renamed.strand.bed"
            )
            format_sf_strand_bed(bed_strand, bed_renamed_strand)

            bed_sf = os.path.join("data", "asat_sf", f"{sample}.sf.bed")
            bed_sf_formatted = os.path.join(
                "data", "asat_sf", f"{sample}.sf.formatted.bed"
            )
            format_sf_bed(bed_sf, bed_sf_formatted, sf_key="config/sf_key.tsv")

            tracks = [
                track_label(
                    subset_to_rgn(
                        os.path.join("data", "censat", f"{sample}.cenSatv1.0.bed"),
                        chrom,
                        st,
                        end,
                        os.path.join(
                            "data", "censat", f"{sample}.{region_str}.cenSatv1.0.bed"
                        ),
                    ),
                    title=legend_names[0],
                ),
                track_label(
                    subset_to_rgn(
                        bed_sf_formatted,
                        chrom,
                        st,
                        end,
                        os.path.join(
                            "data", "asat_sf", f"{sample}.{region_str}.sf.formatted.bed"
                        ),
                    ),
                    title=legend_names[1],
                ),
                track_label(
                    subset_to_rgn(
                        bed_renamed_strand,
                        chrom,
                        st,
                        end,
                        os.path.join(
                            "data", "asat_strand", f"{sample}.{region_str}.strand.bed"
                        ),
                    ),
                    title=legend_names[2],
                ),
                # Goes here
                track_label(
                    subset_to_rgn(
                        os.path.join(
                            "data",
                            "asat_hor_CENdetectHOR",
                            f"{NAME_MAPPING_CENDETECTHOR[sample]}_HORannotation_v2.bed",
                        ),
                        chrom,
                        st,
                        end,
                        os.path.join(
                            "data",
                            "asat_hor_CENdetectHOR",
                            f"{NAME_MAPPING_CENDETECTHOR[sample]}_HORannotation_v2.{region_str}.bed",
                        ),
                    ),
                    title=legend_names[4],
                ),
                track_label(
                    subset_to_rgn(
                        os.path.join(
                            "data", "cdr", f"{NAME_MAPPING_CDR[sample]}_CDR_v1.3.bed"
                        ),
                        chrom,
                        st,
                        end,
                        os.path.join(
                            "data",
                            "cdr",
                            f"{NAME_MAPPING_CDR[sample]}_CDR_v1.3.{region_str}.bed",
                        ),
                    ),
                    proportion=0.01,
                    title="CDR",
                ),
            ]

            # mGorGor1 does not have HOR data.
            hor_beds = glob.glob(os.path.join("data", "asat_hor", f"{NAME_MAPPING_CDR[sample]}.*header.bed"))
            if hor_beds:
                interm_fmt_hor_bed = os.path.join(
                    "data", "asat_hor", f"{sample}.formatted.bed"
                )
                format_hor_bed(hor_beds[0], interm_fmt_hor_bed)
                tracks.insert(
                    4,
                    track_label(
                        subset_to_rgn(
                            interm_fmt_hor_bed,
                            chrom,
                            st,
                            end,
                            os.path.join(
                                "data", "asat_hor", f"{sample}.{region_str}.bed"
                            ),
                        ),
                        title=legend_names[3],
                    ),
                )

            # 5mC methylation
            bw_5mc = glob.glob(
                os.path.join(
                    "data", "ont5mc", f"{NAME_MAPPING_CDR[sample]}_ont2patched*.bw"
                )
            )[0]
            bg_5mc = os.path.join(
                "data", "ont5mc", f"{NAME_MAPPING_CDR[sample]}.{region_str}.bg"
            )
            if not os.path.exists(bg_5mc):
                subprocess.run(
                    ["bash", SRC_SUBSET_BW, bw_5mc, chrom, st, end, bg_5mc, "5000"],
                    check=True,
                )
            tracks.append(
                track_value(
                    bg_5mc, title=r"Average CpG methylation\n(% over 5 kbp window)"
                )
            )

            # CENP-A CR 5 kbp
            bw_cr = glob.glob(
                os.path.join("data", "cenpa_cr_5kb", f"{NAME_MAPPING_CDR[sample]}*.bw")
            )[0]
            bg_cr = os.path.join(
                "data", "cenpa_cr_5kb", f"{NAME_MAPPING_CDR[sample]}.{region_str}.bg"
            )
            if not os.path.exists(bg_cr):
                subprocess.run(
                    ["bash", SRC_SUBSET_BW, bw_cr, chrom, st, end, bg_cr, ""],
                    check=True,
                )
            tracks.append(
                track_value(
                    bg_cr,
                    title="Fold enrichment of CENP-A CUT&RUN data\n(relative to IgG over 5 kbp window)",
                )
            )

            # CENP-A DiMeLo
            # Subset
            bw_dimelo = glob.glob(
                os.path.join("data", "cenpa_dimelo", f"{NAME_MAPPING_CDR[sample]}*.bw")
            )[0]
            bg_dimelo = os.path.join(
                "data", "cenpa_dimelo", f"{NAME_MAPPING_CDR[sample]}.{region_str}.bg"
            )
            if not os.path.exists(bg_dimelo):
                subprocess.run(
                    [
                        "bash",
                        SRC_SUBSET_BW,
                        bw_dimelo,
                        chrom,
                        st,
                        end,
                        bg_dimelo,
                        "5000",
                    ],
                    check=True,
                )
            tracks.append(
                track_value(
                    bg_dimelo,
                    title="Normalized CENP-A DiMeLo-seq signal\n(relative to no-antibody control over 5 kbp window)",
                )
            )

            # ModDotPlot
            outdir_mdp = os.path.join("data", "moddotplot", sample, region_str)
            if not os.path.exists(outdir_mdp):
                cmd_mdp = ["bash", SRC_MDP, asm, chrom, st, end, outdir_mdp]
                print(" ".join(cmd_mdp))
                subprocess.run(cmd_mdp, check=True)

            tracks.append(track_mdp(os.path.join(outdir_mdp, f"{region_str}_abs.bed")))

            config = {
                "settings": dict(
                    format=["png", "pdf"],
                    transparent=True,
                    dim=[17.0, 17.0],
                    axis_h_pad=0.1,
                    dpi=300,
                    layout="constrained",
                    title=f"{sample}_{region_str}",
                ),
                "tracks": tracks,
            }
            tracks.append(
                {
                    "position": "relative",
                    "type": "spacer",
                    "proportion": 0.1,
                }
            )

            print(f"Add legend for {region_str}.")
            legend_tracks = []
            for i, track in enumerate(tracks):
                title = track.get("title")
                if not title:
                    continue
                try:
                    ncols = LEGEND_NCOLS[title]
                except KeyError:
                    continue
                legend_tracks.append(
                    {
                        "title": title,
                        "position": "relative",
                        "type": "legend",
                        "proportion": 0.1,
                        "options": {"index": i, "legend_ncols": ncols},
                    }
                )
            tracks.extend(legend_tracks)

            out_cfg = os.path.join(cfg_dir, f"{sample}.{region_str}.yaml")
            with open(out_cfg, "wt") as fh:
                yaml.safe_dump(config, fh, allow_unicode=True)
                print(f"Saved file to {out_cfg}.")


def main():
    # "/project/logsdon_shared/data/PrimateT2T/assemblies"
    asm_dir = sys.argv[1]
    # "/project/logsdon_shared/data/PrimateT2T/regions/"
    regions_dir = sys.argv[2]
    # data/cfg
    outdir = sys.argv[3]
    os.makedirs(outdir, exist_ok=True)

    with ProcessPoolExecutor(max_workers=12, max_tasks_per_child=1) as pool:
        futures: list[Future] = []
        for file in glob.glob(os.path.join(regions_dir, "*.centromeric_regions.bed")):
            futures.append(pool.submit(create_cfg, file, asm_dir, outdir))
            # create_cfg(file, asm_dir, outdir)

        for f in futures:
            if f.cancelled():
                print(f.exception())
            else:
                _ = f.result()


if __name__ == "__main__":
    raise SystemExit(main())
