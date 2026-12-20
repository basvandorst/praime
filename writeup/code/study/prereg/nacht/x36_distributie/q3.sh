#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x36_distributie
ulimit -v 1500000
i=0
for x in 1048576 4194304; do for c in 0.34 0.37 0.40 0.45 0.48; do i=$((i+1)); timeout 600 nice ./coin36 $x $c 200 $((3600+i)) > d3_${x}_${c}.txt; done; done
date -u > d3_done.txt
