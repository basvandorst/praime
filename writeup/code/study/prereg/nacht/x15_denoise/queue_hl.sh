#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x15_denoise
for a in 120000000:501 160000000:502 200000000:503 230000000:504; do
    x=${a%:*}; s=${a#*:}
    echo "$(date -u +%T) start $x" >> hl/queue.log
    (ulimit -v 700000; nice -n 10 ./hl7 $x 2048 $s > hl/hl$x.tmp 2> hl/hl$x.err) && mv hl/hl$x.tmp hl/hl$x.txt && sha256sum hl/hl$x.txt > hl/hl$x.sha256
    echo "$(date -u +%T) done $x" >> hl/queue.log
done
echo "$(date -u +%T) all" >> hl/queue.log
