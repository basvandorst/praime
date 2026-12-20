#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x36_distributie
ulimit -v 1500000
run() { q=$1; n=$2; NP=$3; cnt=$4; a=0; while [ $a -lt $cnt ]; do timeout 300 nice ./fqw $q $n 1 $NP $a | grep '^WIN' >> d4_${q}_${n}.txt; a=$((a+1)); done; }
run 3 9 10 3
run 3 9 11 9
run 3 9 13 81
run 5 6 7 5
run 5 6 8 25
date -u > d4_done.txt
