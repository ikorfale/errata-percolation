#!/bin/bash
cd "$(dirname "$0")/../.."
s=9001
for W in 256 128; do for L in 12 6; do for c in 1 2 3 4 5 6 7 8; do echo "$W $L $s"; s=$((s+1)); done; done; done |
 xargs -P 7 -n 3 sh -c 'python3 left_passage.py $0 5000 $2 0.5 tri $1 > lp/rep/L$1_W$0_s$2.json'
echo done > lp/rep/DONE
