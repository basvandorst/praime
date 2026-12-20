#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x15_denoise
log() { echo "$(date -u +%T) $*" >> pipeline.log; }
XS="120000000 160000000 200000000 230000000"
for x in $XS; do
    while [ ! -s hl/hl$x.txt ]; do sleep 20; done
    python3 mkpred15.py $x > /dev/null || { log "pred FAILED $x"; exit 1; }
    sha256sum PRED_$x.json > PRED_$x.sha256
    chmod a-w PRED_$x.json
    log "registered $x"
done
while kill -0 $(cat pid_queue_hl.txt) 2>/dev/null; do sleep 10; done
for x in $XS; do
    log "data start $x"
    (ulimit -v 700000; nice -n 10 ./energy5 $x data/e$x 22 2> data/e$x.err) && log "energy done $x" || { log "energy FAILED $x"; exit 1; }
    (ulimit -v 700000; nice -n 10 ./lin $x 2310 1024 > data/l${x}_2310.txt) && log "lin done $x" || { log "lin FAILED $x"; exit 1; }
done
python3 verdict15.py > /dev/null && log "verdict written"
log "all"
