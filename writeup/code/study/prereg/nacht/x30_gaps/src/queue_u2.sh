#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x30_gaps
ulimit -v 700000
while kill -0 $(cat logs/queue_u.pid) 2>/dev/null; do sleep 5; done
LY=$(awk '{printf "%s ", $2}' data/heights.txt)
nice -n 10 src/gmodel_big 4001 12000000000000000000 4000000000 $LY > data/model_z4001_H12.txt
echo "model z4001 H12 done $(date -u)" >> logs/calib.log
