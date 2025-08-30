#!/bin/bash

set -euo pipefail

region="$2:$3-$4"
tmp_fa="/tmp/${region}.fa"

seqtk subseq $1 <(printf "$2\t$3\t$4") > "${tmp_fa}"

# singularity exec \
#     --bind '/project/logsdon_shared' \
#     /project/logsdon_shared/tools/moddotplot.sif \
#     moddotplot static \
#     -id 70.0 -w 5000 -f "${tmp_fa}" -o $5

moddotplot static \
    -id 70.0 -w 5000 -f "${tmp_fa}" -o $5

awk -v OFS="\t" 'FNR > 1 { match($1,"^(.+):(.+)-", mtchs); print mtchs[1], $2+mtchs[2], $3+mtchs[2], mtchs[1], $5+mtchs[2], $6+mtchs[2], $7 }' $5/*.bed > "$5/${region}_abs.bed"
rm $tmp_fa
