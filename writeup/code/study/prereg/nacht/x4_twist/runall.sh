#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x4_twist
ulimit -v 700000
for spec in "25 3 60 40 2" "11 4 1000000 5 2" "13 4 1000000 10 6" "9 5 1000000 59 3" "4 8 1000000 80 50" "3 10 1000000 60 11" "5 7 1000000 100 95" "25 4 1000000 4800 2701" "27 4 1000000 11000 9240" "8 6 1000000 1700 170"; do
  set -- $spec
  echo "$(date -u +%T.%N) start q=$1 d=$2" >> times.txt
  nice -n 10 ./eng $1 $2 $3 0 $4 $5 > fresh_q$1_d$2.txt 2>> run.err
  echo "$(date -u +%T.%N) end q=$1 d=$2" >> times.txt
done
