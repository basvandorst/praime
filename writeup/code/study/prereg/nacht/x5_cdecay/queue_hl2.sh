#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x5_cdecay
ulimit -v 700000
while kill -0 $(cat pid_queue_hl.txt) 2>/dev/null; do sleep 5; done
nice -n 10 ./hl7 268435456 2048 329 > hl/hl268435456.tmp 2>hl/hl268435456.err && mv hl/hl268435456.tmp hl/hl268435456.txt
echo "$(date -u +%T) done 268435456" >> hl/queue.log
