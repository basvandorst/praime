#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x30_gaps
ulimit -v 700000
LY=$(awk '{printf "%s ", $2}' data/heights.txt)
nice -n 10 src/gmodel_big 2003 13000000000000000000 4000000000 $LY > data/model_z2003_H13.txt
echo "model z2003 H13 done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel_big 2003 16500000000000000000 4000000000 $LY > data/model_z2003_H165.txt
echo "model z2003 H165 done $(date -u)" >> logs/calib.log
bash src/gate_below.sh >> logs/calib.log
