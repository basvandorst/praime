#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x14_c3more
for a in "$@"; do
    x=${a%:*}; s=${a#*:}
    (ulimit -v 700000; nice -n 10 ./hl7 $x 2048 $s > hl/hl$x.tmp 2> hl/hl$x.err) && mv hl/hl$x.tmp hl/hl$x.txt
    echo "$(date -u +%T) done $x" >> hl/queue.log
done
