#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x36_distributie
ulimit -v 1500000
for x in 65536 131072 262144; do for fr in 8 4 2; do y=$(( 2310 * ( (x / fr + 1155) / 2310 ) )); YABS=$y timeout 300 nice ./win36 $x 0 0 > d2b_${x}_${fr}.txt; done; done
date -u > d2b_done.txt
