#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x18_cfinite
for a in 140000000:601 180000000:602 320000000:603; do
    x=${a%:*}; s=${a#*:}
    lim=700000; [ $x -ge 300000000 ] && lim=1300000
    echo "$(date -u +%T) start $x" >> hl/queue.log
    (ulimit -v $lim; nice -n 10 ./hl7 $x 2048 $s > hl/hl$x.tmp 2> hl/hl$x.err) && mv hl/hl$x.tmp hl/hl$x.txt && sha256sum hl/hl$x.txt > hl/hl$x.sha256
    echo "$(date -u +%T) done $x" >> hl/queue.log
done
echo "$(date -u +%T) all" >> hl/queue.log
