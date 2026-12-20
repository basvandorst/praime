#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x5_cdecay
ulimit -v 700000
for x in "$@"; do
    nice -n 10 ./energy5 $x data/e$x 22 2> data/e$x.err
    echo "$(date -u +%T) done $x" >> data/queue.log
done
echo "$(date -u +%T) all" >> data/queue.log
