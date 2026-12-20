#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x23_crace
log() { echo "$(date -u +%T) $*" >> pipeline.log; }
for x in 140000000 180000000 250000000 320000000 360000000 400000000; do
    while [ ! -f hl/hl17_$x.sha256 ]; do
        grep -q "hl queue end\|hl FAILED\|hl incomplete" pipeline.log && { log "no hl for $x"; break 2; }
        sleep 10
    done
    python3 mkpred23.py $x > /dev/null || { log "pred FAILED $x"; exit 1; }
    sha256sum PRED_$x.json > PRED_$x.sha256
    chmod a-w PRED_$x.json PRED_$x.sha256
    log "registered PRED $x"
    if [ $(date -u +%H%M) -ge 0435 ]; then log "data not started $x (stopping rule)"; continue; fi
    log "data start $x"
    (ulimit -v 700000; nice -n 10 ./energy5 $x data/e$x 22 2> data/e$x.err) && log "energy done $x" || { log "energy FAILED $x"; exit 1; }
    (ulimit -v 700000; nice -n 10 ./lin $x 2310 1024 > data/l${x}_2310.txt) && log "lin done $x" || { log "lin FAILED $x"; exit 1; }
done
python3 verdict23.py > /dev/null && log "verdict written"
log "data queue end"
