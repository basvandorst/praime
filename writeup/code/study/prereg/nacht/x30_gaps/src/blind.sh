#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x30_gaps
ulimit -v 700000
for w in 2e17 7e18 1.5e19; do
  case $w in 2e17) X=200000000000000000;; 7e18) X=7000000000000000000;; 1.5e19) X=15000000000000000000;; esac
  H=$(python3 -c "print($X + 100000000000)")
  G=$(python3 -c "print($X + 1000000)")
  echo "start $w $(date -u)" >> logs/blind.log
  nice -n 10 src/mrg $X $G > data/blind_gate_mr_$w.txt
  nice -n 10 src/gcnt $X $G > data/blind_gate_sieve_$w.txt
  if diff <(grep -v '^C' data/blind_gate_mr_$w.txt) <(grep -v '^C' data/blind_gate_sieve_$w.txt) > /dev/null; then echo "gate $w PASS $(date -u)" >> logs/blind.log; else echo "gate $w FAIL $(date -u)" >> logs/blind.log; fi
  nice -n 10 src/gcnt $X $H > data/blind_$w.txt
  echo "done $w $(date -u)" >> logs/blind.log
done
echo "all done $(date -u)" >> logs/blind.log
