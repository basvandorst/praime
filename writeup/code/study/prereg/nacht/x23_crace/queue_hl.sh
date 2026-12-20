#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x23_crace
log() { echo "$(date -u +%T) $*" >> pipeline.log; }
for x in 140000000 180000000 250000000 320000000 360000000 400000000; do
    if [ $(date -u +%H%M) -ge 0415 ]; then log "hl not started $x (stopping rule)"; continue; fi
    log "hl start $x"
    (ulimit -v 1300000; nice -n 10 ./hl17 $x 1024 $((x % 1000003 + 1717)) > hl/hl17_$x.tmp 2> hl/hl17_$x.err) || { log "hl FAILED $x"; exit 1; }
    grep -q d4cf_se hl/hl17_$x.tmp || { log "hl incomplete $x"; exit 1; }
    mv hl/hl17_$x.tmp hl/hl17_$x.txt
    sha256sum hl/hl17_$x.txt > hl/hl17_$x.sha256
    log "hl done $x"
done
log "hl queue end"
