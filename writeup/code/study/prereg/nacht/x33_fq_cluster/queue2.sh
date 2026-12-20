#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x33_fq_cluster
ulimit -v 700000
while ! grep -q '^done' queue.log; do sleep 5; done
left(){ echo $(( $(date -u -d "14:50:00" +%s) - $(date -u +%s) )); }
[ $(left) -gt 120 ] || { echo "C3 not started $(date -u +%H:%M:%S)" >> queue2.log; echo done >> queue2.log; exit; }
s=$(date +%s.%N); nice -n 10 timeout $(left) ./fqi 5 9 2 > val_5_9.txt 2> verr_5_9.txt; rc=$?; e=$(date +%s.%N)
echo "C3 q=5 n=9 rc=$rc $(echo "$e - $s" | bc)s $(date -u +%H:%M:%S)" >> queue2.log
echo done >> queue2.log
