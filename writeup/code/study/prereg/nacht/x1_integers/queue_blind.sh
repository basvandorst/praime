#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x1_integers
while kill -0 $(cat pid_queue.txt) 2>/dev/null; do sleep 5; done
for k in 23 24 25; do ./run.sh ./hl4c $((1<<k)) 4096 $k > blind/hl$k.txt; done
