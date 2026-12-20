#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x5_cdecay
ulimit -v 700000
run() {
    while [ -e pause ]; do sleep 5; done
    nice -n 10 ./hl6 $1 $2 $3 > hl/hl$1.tmp 2>/dev/null && mv hl/hl$1.tmp hl/hl$1.txt
    echo "$(date -u +%T) done $1" >> hl/queue.log
}
for e in 16 17 18 19 20 21 22; do run $((1<<e)) 2048 $((e+100)); done
for x in 8388608 16777216 33554432 10000000 20000000 30000000; do run $x 2048 $((x/1000000+200)); done
run 67108864 4096 326
run 100000000 4096 327
run 134217728 4096 328
echo "$(date -u +%T) all" >> hl/queue.log
