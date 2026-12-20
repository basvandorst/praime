#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x1_integers
for k in 16 17 18 19 20 21 22; do ./run.sh ./energy2 $((1<<k)) trainc/e$k; ./run.sh ./hl4e $((1<<k)) 4096 $((k+100)) > trainc/h$k.txt; done
