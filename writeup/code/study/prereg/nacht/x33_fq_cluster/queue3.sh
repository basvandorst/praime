#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x33_fq_cluster
ulimit -v 700000
left(){ echo $(( $(date -u -d "14:40:00" +%s) - $(date -u +%s) )); }
for a in "11 6" "17 5" "19 5"; do set -- $a
  [ $(left) -gt 60 ] || { echo "C4 q=$1 n=$2 not started $(date -u +%H:%M:%S)" >> queue3.log; continue; }
  s=$(date +%s.%N); nice -n 10 timeout $(left) ./fqi $1 $2 2 > val_$1_$2.txt 2> verr_$1_$2.txt; rc=$?; e=$(date +%s.%N)
  echo "C4 q=$1 n=$2 rc=$rc $(echo "$e - $s" | bc)s $(date -u +%H:%M:%S)" >> queue3.log
done
echo done >> queue3.log
