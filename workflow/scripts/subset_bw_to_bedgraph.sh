#!/bin/bash

set -euo pipefail

wd=$(dirname $0)
bigwigtobedgraph $1 $5 <(printf "$2\t$3\t$4")

# Window
if [ ! -z "${6}" ]; then
    tmp_output="/tmp/$2_$3_$4.bg"
    python $wd/bin_intervals.py -i $5 -w $6 > $tmp_output
    mv $tmp_output $5
fi