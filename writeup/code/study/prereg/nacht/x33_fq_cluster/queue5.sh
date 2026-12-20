#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x33_fq_cluster
ulimit -v 700000
for a in "17 5" "19 5"; do set -- $a
  s=$(date +%s.%N); nice -n 10 timeout 720 ./fqj $1 $2 2 > val_$1_$2.txt 2> verr_$1_$2.txt; rc=$?; e=$(date +%s.%N)
  echo "C4 fqj q=$1 n=$2 rc=$rc $(echo "$e - $s" | bc)s $(date -u +%H:%M:%S)" >> queue5.log
done
echo done >> queue5.log
