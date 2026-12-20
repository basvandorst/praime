#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x30_gaps
ulimit -v 700000
LY=$(awk '{printf "%s ", $2}' data/heights.txt)
nice -n 10 src/gmodel_big 1009 1000000000000000000 4000000000 $LY > data/model_z1009_H18.txt
echo "model z1009 H18 done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel_big 2003 17000000000000000000 4000000000 $LY > data/model_z2003_H17.txt
echo "model z2003 H17 done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel_big 1009 17000000000000000000 4000000000 $LY > data/model_z1009_H17.txt
echo "model z1009 H17 done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel_big 4001 17000000000000000000 4000000000 $LY > data/model_z4001_H17.txt
echo "model z4001 H17 done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel_big 2003 12000000000000000000 4000000000 $LY > data/model_z2003_H12.txt
echo "model z2003 H12 done $(date -u)" >> logs/calib.log
