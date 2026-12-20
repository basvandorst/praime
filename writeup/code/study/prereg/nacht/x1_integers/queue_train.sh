#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x1_integers
while kill -0 $(cat pid_h18.txt) 2>/dev/null; do sleep 5; done
for k in 18 19 20 21 22; do ./run.sh ./hl4b $((1<<k)) 4096 $k > train/hs$k.txt; done
