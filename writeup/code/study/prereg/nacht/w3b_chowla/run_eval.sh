#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w3b_chowla
NS="$1"; shift
for n in $NS; do (ulimit -v 700000; nice -n 10 ./chow $n z zt/Cz_$n.bin zt/Lz_$n.bin 2>&1 | grep -v summu); done
for n in $NS; do for m in $NS; do
  d=$((m-n))
  if [ $d -eq 1 ]; then ./cross $n $m 2 C; ./cross $n $m 2 L; fi
  if [ $d -eq 2 ]; then ./cross $n $m 7 C; ./cross $n $m 6 C; ./cross $n $m 7 L; fi
  if [ $d -eq 3 ]; then ./cross $n $m 11 C; ./cross $n $m 11 L; fi
done; done
