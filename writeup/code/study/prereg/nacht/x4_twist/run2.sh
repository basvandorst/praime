#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x4_twist
ulimit -v 700000
for spec in "19 3 1000000 5 4" "23 3 1000000 10 4" "17 4 1000000 400 197" "7 6 1000000 400 7"; do
  set -- $spec
  echo "$(date -u +%T.%N) start q=$1 d=$2" >> times.txt
  nice -n 10 ./eng $1 $2 $3 0 $4 $5 2>> run.err | gzip > fresh2_q$1_d$2.txt.gz
  echo "$(date -u +%T.%N) end q=$1 d=$2" >> times.txt
done
