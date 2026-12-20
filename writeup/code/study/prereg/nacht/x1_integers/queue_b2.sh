#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x1_integers
while kill -0 $(cat pid_trc.txt) 2>/dev/null; do sleep 5; done
for x in 10000000 20000000 30000000; do ./run.sh ./hl4e $x 4096 $((x/1000000+7)) > blind2/hl$x.txt; done
