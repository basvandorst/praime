#!/bin/bash
ulimit -v 700000
cd /home/bas/tien-experimenten/ronde5/j_signs
for n in 16 18 20 22; do ./jresid $n -16 1 0 a:6 > top_raw_$n.txt; done
