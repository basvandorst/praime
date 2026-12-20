#!/bin/bash
ulimit -v 700000
cd /home/bas/tien-experimenten/ronde5/j_signs
P=$(cat pairs.txt)
n=$1; R=$2; shift 2
for L in "$@"; do ./jresid2 $n $R $n $L $P > res${L}_$n.txt; done
