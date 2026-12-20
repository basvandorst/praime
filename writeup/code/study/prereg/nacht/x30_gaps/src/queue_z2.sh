#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x30_gaps
ulimit -v 700000
while kill -0 $(cat logs/queue_z.pid) 2>/dev/null; do sleep 5; done
LY=$(awk '{printf "%s ", $2}' data/heights.txt)
nice -n 10 src/gmodel_big 100003 1000000000000 4000000000 $LY > data/model_z100003_A.txt
echo "model z100003 A done $(date -u)" >> logs/calib.log
