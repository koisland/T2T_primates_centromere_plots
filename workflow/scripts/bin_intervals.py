import sys
import argparse
import statistics
from typing import Generator
from collections import defaultdict
from intervaltree import Interval, IntervalTree


def bin_freq(
    chrom: str, start: int, stop: int, intervals: IntervalTree, window_size: int
) -> Generator[tuple[str, int, int, float], None, None]:
    interval_overlap = IntervalTree(intervals.overlap(start, stop))

    # Removed slide and just kept window size as effectively the same.
    # ex. seq=[0:10_001] and slide = 5000 and window size = 10_000 -> window=(0, 10_000)
    # Why have slide when can just have window size?
    # Window size only altered index so would produce unexpected behavior.
    # ex. seq=[0:10_001] and slide = 2000 and window size = 5000 -> window=[0]
    window_ends = tuple(range(start, stop + window_size, window_size))
    window_intervals = [
        Interval(window_ends[i], window_ends[i + 1])
        for i in range(len(window_ends) - 1)
    ]

    for window in window_intervals:
        window_overlap: set[Interval] = interval_overlap.overlap(window)

        if len(window_overlap) == 0:
            continue

        # Use bin start/stop rather than absolute start/stop
        bin_start, bin_stop = window.begin, window.end
        values = [i.data for i in window_overlap]
        avg_value = round(statistics.mean(values), 2)

        yield (chrom, bin_start, bin_stop, avg_value)


def main():
    ap = argparse.ArgumentParser()
    path = "/project/logsdon_shared/projects/PrimateT2T/CenPlot/data/cenpa_dimelo/mPonAbe1.chr9_hap2_hsa11:46684016-53638753.bg"
    ap.add_argument("-i", "--input_bedgraph", type=str, required=True)
    ap.add_argument("-w", "--window", type=int, default=5000)
    ap.add_argument("-o", "--output_bedgraph", type=str, default=sys.stdout)

    args = ap.parse_args()

    itrees = defaultdict(IntervalTree)
    minmax = defaultdict(lambda: (sys.maxsize, 0))
    with open(args.input_bedgraph) as fh:
        for i, line in enumerate(fh):
            if i % 10000 == 0:
                print(f"On line {i}", file=sys.stderr)

            chrom, st, end, value = line.strip().split("\t")
            st, end = int(st), int(end)
            itv = Interval(st, end, float(value))

            itrees[chrom].add(itv)
            min_st, max_end = minmax[chrom]
            minmax[chrom] = (min(min_st, st), max(max_end, end))
    print(f"Stored intervals. Binning by {args.window}.", file=sys.stderr)
    for chrom, itree in itrees.items():
        min_st, max_end = minmax.get(chrom)
        for itv in bin_freq(chrom, min_st, max_end, itree, args.window):
            print("\t".join(str(e) for e in itv), file=args.output_bedgraph)


if __name__ == "__main__":
    raise SystemExit(main())
