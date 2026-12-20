#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x30_gaps
ulimit -v 700000
while kill -0 $(cat logs/queue_calib.pid) 2>/dev/null; do sleep 5; done
LY=$(awk '{printf "%s ", $2}' data/heights.txt)
nice -n 10 src/gmodel 1009 1000000000000 4000000000 $LY > data/model_z1009_A.txt
echo "model z1009 A done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel 10007 1000000000000 4000000000 $LY > data/model_z10007_A.txt
echo "model z10007 A done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel 10007 3140000000000 4000000000 $LY > data/model_z10007_B.txt
echo "model z10007 B done $(date -u)" >> logs/calib.log
