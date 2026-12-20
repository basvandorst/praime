#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x16_ctheory
log() { echo "$(date -u +%T) $*" >> pipeline.log; }
sha256sum -c PRED16.sha256 >> pipeline.log 2>&1 || { log "PRED16 hash FAILED"; exit 1; }
for x in 300000000 380000000 480000000; do
    log "data start $x"
    (ulimit -v 700000; nice -n 10 ./energy5 $x data/e$x 22 2> data/e$x.err) && log "data done $x" || { log "data FAILED $x"; exit 1; }
done
log "all data done"
