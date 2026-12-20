#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x16_ctheory
for a in "$@"; do
    x=${a%:*}; s=${a#*:}
    echo "$(date -u +%T) start $x" >> hl/queue.log
    (ulimit -v 1300000; nice -n 10 ./hl7 $x 2048 $s > hl/hl$x.tmp 2> hl/hl$x.err) && mv hl/hl$x.tmp hl/hl$x.txt
    echo "$(date -u +%T) done $x" >> hl/queue.log
done
