#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x21_consec2
ulimit -v 700000
for w in 1e18 4e18 1e19; do
  case $w in 1e18) X=1000000000000000000;; 4e18) X=4000000000000000000;; 1e19) X=10000000000000000000;; esac
  H=$(python3 -c "print($X + 100000000000)")
  G=$(python3 -c "print($X + 1000000)")
  echo "start $w $(date -u)" >> logs/blind.log
  nice -n 10 src/mr2 $X $G > data/blind_gate_mr_$w.txt
  nice -n 10 src/cnt $X $G > data/blind_gate_sieve_$w.txt
  nice -n 10 src/cnt $X $H > data/blind_$w.txt &
  echo "cnt_$w $!" >> logs/pids.txt
  wait
  echo "done $w $(date -u)" >> logs/blind.log
done
echo "all done $(date -u)" >> logs/blind.log
