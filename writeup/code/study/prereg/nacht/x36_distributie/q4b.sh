#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x36_distributie
ulimit -v 1500000
run() { q=$1; n=$2; NP=$3; cnt=$4; a=0; while [ $a -lt $cnt ]; do timeout 300 nice ./fqw $q $n 1 $NP $a | grep '^WIN' >> d4b_${q}_${n}.txt; a=$((a+1)); done; }
for n in 5 7 8; do run 3 $n $n 1; run 3 $n $((n+1)) 3; run 3 $n $((n+2)) 9; run 3 $n $((n+4)) 81; done
run 3 10 10 1; run 3 10 11 3; run 3 10 12 9
run 3 11 11 1; run 3 11 12 3; run 3 11 13 9
date -u > d4b_done.txt
