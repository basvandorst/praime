#!/bin/bash
ulimit -v 700000
cd /home/bas/tien-experimenten/ronde5/j_signs
PAIRS=$(cat pairs.txt)
for n in "$@"; do /usr/bin/time -f "n $n maxrss_kb %M sec %e" ./hlpred2 $n 0 $PAIRS; done
