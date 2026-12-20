#!/bin/bash
ulimit -v 700000
cd /home/bas/tien-experimenten/ronde5/j_signs
P=$(cat pairs.txt)
for n in 16 17 18 19 20 21; do /usr/bin/time -f "n $n sec %e rss_kb %M" ./jmeasure $n 200 $n $P > meas_$n.txt; done
for n in 22 23 24; do /usr/bin/time -f "n $n sec %e rss_kb %M" ./jmeasure $n 100 $n $P > meas_$n.txt; done
