#!/bin/bash

set -euo pipefail

bedtools intersect -a $1 -b <(printf "$2\t$3\t$4") > $5
