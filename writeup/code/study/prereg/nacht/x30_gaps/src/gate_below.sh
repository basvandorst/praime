#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x30_gaps
ulimit -v 700000
for X in 200000000000000000 7000000000000000000 15000000000000000000; do
  A=$(python3 -c "print($X - 2000000)"); B=$(python3 -c "print($X - 1000000)")
  nice -n 10 src/mrg $A $B > data/gate_below_mr_$X.txt
  nice -n 10 src/gcnt $A $B > data/gate_below_sieve_$X.txt
  if diff <(grep -v '^C' data/gate_below_mr_$X.txt) <(grep -v '^C' data/gate_below_sieve_$X.txt) > /dev/null; then echo "gate_below $X PASS"; else echo "gate_below $X FAIL"; fi
done
