#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x21_consec2
ulimit -v 700000
for X in 1000000000000000000 4000000000000000000 10000000000000000000; do
  A=$(python3 -c "print($X - 2000000)"); B=$(python3 -c "print($X - 1000000)")
  nice -n 10 src/mr2 $A $B > data/gate_below_mr_$X.txt
  nice -n 10 src/cnt $A $B > data/gate_below_sieve_$X.txt
done
nice -n 10 src/cnt 0 10000000000 > data/gate_pi1e10.txt
echo "gates done $(date -u)" >> logs/model.log
