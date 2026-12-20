#!/bin/bash
ulimit -v 700000
cd /home/bas/tien-experimenten/ronde5/j_signs
PAIRS=$(cat pairs.txt)
for n in "$@"; do ./hlpred $n 1 $PAIRS; done
