#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x33_fq_cluster
ulimit -v 700000
for a in "3 5" "3 6" "5 4" "7 3" "11 3" "13 3" "3 9" "3 10" "5 6" "5 7" "7 5" "11 4" "13 4" "7 6" "11 5" "3 11" "5 8" "13 5" "3 12" "7 7"; do set -- $a
  s=$(date +%s.%N); nice -n 10 ./fqr $1 $2 1 rows_$1_$2.txt > out_$1_$2.txt 2> err_$1_$2.txt; e=$(date +%s.%N)
  echo "q=$1 n=$2 $(echo "$e - $s" | bc)s $(date -u +%H:%M:%S)" >> rundev.log
done
echo done >> rundev.log
