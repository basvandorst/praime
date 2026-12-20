#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x20_consecutive
ulimit -v 700000
for k in 13 14 15 16 17; do
  X=$(python3 -c "print(10**$k)")
  H=$(python3 -c "print(10**$k + 40000000000)")
  G=$(python3 -c "print(10**$k + 1000000)")
  echo "start $k $(date -u)" >> logs/blind.log
  nice -n 10 src/mr $X $G > data/blind_gate_mr_1e$k.txt
  nice -n 10 src/pairs $X $G 0 > data/blind_gate_sieve_1e$k.txt
  nice -n 10 src/pairs $X $H 0 > data/blind_1e$k.txt &
  echo $! >> logs/pids.txt
  wait
  echo "done $k $(date -u)" >> logs/blind.log
done
