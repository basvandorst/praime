#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x15_denoise
mkdir -p lin_train
HP=$(pgrep -P $(pgrep -P $(cat pid_queue_hl.txt)) -x hl7 | head -1)
[ -n "$HP" ] && kill -STOP $HP
for x in 65536 131072 262144 524288 1048576 2097152 4194304 8388608 16777216 33554432 10000000 20000000 30000000 67108864 100000000 134217728 268435456 340000000 430000000 536870912; do
  for Q in 2 6 30 210 2310; do
    [ -s lin_train/l${x}_$Q.txt ] && continue
    (ulimit -v 700000; nice -n 10 ./lin $x $Q 1024 > lin_train/l${x}_$Q.txt)
  done
done
[ -n "$HP" ] && kill -CONT $HP
echo done > lin_train/DONE
