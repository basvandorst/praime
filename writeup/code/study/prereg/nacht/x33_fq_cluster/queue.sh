#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x33_fq_cluster
ulimit -v 700000
while ! grep -q '^done' rundev.log; do sleep 5; done
left(){ echo $(( $(date -u -d "14:50:00" +%s) - $(date -u +%s) )); }
for a in "17 3" "19 3" "23 3" "25 3" "27 3" "49 3" "9 5" "17 4" "19 4" "23 4"; do set -- $a
  s=$(date +%s.%N); nice -n 10 timeout $(left) ./fqg $1 $2 1 > val_$1_$2.txt 2> verr_$1_$2.txt; rc=$?; e=$(date +%s.%N)
  echo "Q q=$1 n=$2 rc=$rc $(echo "$e - $s" | bc)s $(date -u +%H:%M:%S)" >> queue.log
done
s=$(date +%s.%N); nice -n 10 timeout $(left) ./fqi 3 13 2 > val_3_13.txt 2> verr_3_13.txt; rc=$?; e=$(date +%s.%N)
echo "C2 q=3 n=13 rc=$rc $(echo "$e - $s" | bc)s $(date -u +%H:%M:%S)" >> queue.log
for a in "9 6" "27 4" "25 4"; do set -- $a
  [ $(left) -gt 60 ] || { echo "L q=$1 n=$2 not started $(date -u +%H:%M:%S)" >> queue.log; continue; }
  s=$(date +%s.%N); nice -n 10 timeout $(left) ./fqg $1 $2 1 > val_$1_$2.txt 2> verr_$1_$2.txt; rc=$?; e=$(date +%s.%N)
  echo "L q=$1 n=$2 rc=$rc $(echo "$e - $s" | bc)s $(date -u +%H:%M:%S)" >> queue.log
done
echo done >> queue.log
