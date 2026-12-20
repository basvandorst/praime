#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x14_c3more
log() { echo "$(date -u +%T) $*" >> pipeline.log; }
prev=0
for a in 340000000:411 430000000:412 536870912:413; do
    x=${a%:*}; s=${a#*:}
    log "hl start $x"
    (ulimit -v 1300000; nice -n 10 ./hl7 $x 2048 $s > hl/hl$x.tmp 2> hl/hl$x.err) || { log "hl FAILED $x"; exit 1; }
    mv hl/hl$x.tmp hl/hl$x.txt
    sha256sum hl/hl$x.txt > hl/hl$x.sha256
    python3 mkpred14.py $x > /dev/null || { log "pred FAILED $x"; exit 1; }
    sha256sum PRED_$x.json > PRED_$x.sha256
    chmod a-w PRED_$x.json
    log "registered $x"
    (
        while [ $prev -gt 0 ] && kill -0 $prev 2>/dev/null; do sleep 10; done
        log "data start $x"
        (ulimit -v 700000; nice -n 10 ./energy5 $x data/e$x 22 2> data/e$x.err) && log "data done $x" || log "data FAILED $x"
    ) &
    prev=$!
done
wait
log "all"
