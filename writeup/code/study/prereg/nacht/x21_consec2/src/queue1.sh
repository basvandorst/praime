#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x21_consec2
ulimit -v 700000
while kill -0 291946 2>/dev/null; do sleep 5; done
H="41.4465317239 42.8328260475 43.7491167719"
HA="29.9356042116,32.2363912819,34.5387963947,36.8413634879,39.1439467809,41.4465317239,42.8328260475,43.7491167719"
run() { echo "$1 start $(date -u)" >> logs/model.log; shift; "$@"; echo "done $(date -u)" >> logs/model.log; }
run B sh -c "nice -n 10 src/model3 71 8 1000000000000 2000000000 $H > data/modelB_z71_n1e12.txt"
run PT sh -c "for z in 23 71 113 inf; do nice -n 10 python3 src/pairtail.py \$z $HA data/pair_z\$z.json 3,4,5,7,8,9,11,16; done"
run LOS sh -c "nice -n 10 python3 src/los2.py data/los_constants_new.json 9,11,16 > logs/los2.out"
run C sh -c "nice -n 10 src/model3 71 8 3141592653589 2000000000 $H > data/modelC_z71_n3e12.txt"
run E sh -c "nice -n 10 src/model3 23 8 1000000000000 2000000000 $H > data/modelE_z23_n1e12.txt"
run D sh -c "nice -n 10 src/model3 113 8 1000000000000 2000000000 $H > data/modelD_z113_n1e12.txt"
echo "queue1 finished $(date -u)" >> logs/model.log
