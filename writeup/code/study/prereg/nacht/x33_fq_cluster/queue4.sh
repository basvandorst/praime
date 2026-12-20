#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x33_fq_cluster
ulimit -v 700000
left(){ echo $(( $(date -u -d "14:46:00" +%s) - $(date -u +%s) )); }
s=$(date +%s.%N); nice -n 10 timeout $(left) ./fqg 17 5 1 > val_17_5.txt 2> verr_17_5.txt; rc=$?; e=$(date +%s.%N)
echo "C4 rerun fqg q=17 n=5 rc=$rc $(echo "$e - $s" | bc)s $(date -u +%H:%M:%S)" >> queue4.log
echo done >> queue4.log
