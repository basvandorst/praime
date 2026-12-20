#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x30_gaps
ulimit -v 700000
LY=$(awk '{printf "%s ", $2}' data/heights.txt)
echo "start $(date -u)" >> logs/calib.log
nice -n 10 src/gcnt 0 10000000000 > data/gate_pi1e10.txt
echo "gate done $(date -u)" >> logs/calib.log
for X in 10000000000000 1000000000000000 100000000000000000 1000000000000000000 10000000000000000000; do
  H=$(python3 -c "print($X + 10000000000)")
  nice -n 10 src/gcnt $X $H > data/calib_$X.txt
  echo "calib $X done $(date -u)" >> logs/calib.log
done
nice -n 10 src/gmodel 113 1000000000000 4000000000 $LY > data/model_z113_A.txt
echo "model z113 A done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel 71 1000000000000 4000000000 $LY > data/model_z71_A.txt
echo "model z71 A done $(date -u)" >> logs/calib.log
nice -n 10 src/gmodel 113 3140000000000 4000000000 $LY > data/model_z113_B.txt
echo "model z113 B done $(date -u)" >> logs/calib.log
X=10000000000000000000
H=$(python3 -c "print($X + 100000000000)")
nice -n 10 src/gcnt $X $H > data/calib_full_1e19.txt
echo "calib full 1e19 done $(date -u)" >> logs/calib.log
