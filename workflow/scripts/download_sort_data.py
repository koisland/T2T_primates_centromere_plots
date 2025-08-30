import os, sys
import subprocess
import polars as pl
import urllib.request

def main():
    # "/project/logsdon_shared/projects/PrimateT2T/CenPlot/config/T2T-Primates_CenSat_hub_trackDB_data.csv"
    data_sheet = sys.argv[1]
    df = pl.read_csv(data_sheet, truncate_ragged_lines=True)
    
    for line in df.iter_rows(named=True):
        track = line["track"]
        outdir = os.path.join("data", track)
        os.makedirs(outdir, exist_ok=True)

        if not line["bigDataUrl"]:
            continue
        for url in line["bigDataUrl"].split():
            bname = os.path.basename(url)
            output_path = os.path.join(outdir, bname)

            if not os.path.exists(output_path):
                try:
                    _ = urllib.request.urlretrieve(url, output_path)
                except Exception as err:
                    print(f"Error for {url}: {err}", file=sys.stderr)
                    continue
            fname, ext = os.path.splitext(output_path)
            if url.endswith("bb"):
                subprocess.run(["bigbedtobed", output_path, f"{fname}.bed"], check=True)
            print(url)

if __name__ == "__main__":
    raise SystemExit(main())
