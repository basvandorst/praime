#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x29_cbands
log() { echo "$(date -u +%T) $*" >> pipeline.log; }
until grep -q "queue end" pipeline.log; do sleep 10; done
for x in 240000000 150000000 190000000; do
    if [ $(date -u +%H%M) -ge 1140 ]; then log "hl not started $x (stopping rule)"; continue; fi
    log "hl start $x"
    (ulimit -v 1300000; nice -n 10 ./hl29 $x 1024 $((x % 1000003 + 2929)) > fresh/hl$x.tmp 2> /dev/null) || { log "hl FAILED $x"; exit 1; }
    grep -q d4cf_se fresh/hl$x.tmp || { log "hl incomplete $x"; exit 1; }
    mv fresh/hl$x.tmp fresh/hl$x.txt
    sha256sum fresh/hl$x.txt > fresh/hl$x.sha256
    chmod a-w fresh/hl$x.txt fresh/hl$x.sha256
    log "hl done $x"
    until [ -f REG_x29_2.sha256 ]; do sleep 5; done
    python3 mkpred29.py $x > /dev/null 2>> pipeline.log || { log "pred FAILED $x"; exit 1; }
    sha256sum fresh/PRED_$x.json > fresh/PRED_$x.sha256
    chmod a-w fresh/PRED_$x.json fresh/PRED_$x.sha256
    log "registered PRED $x"
    if [ $(date -u +%H%M) -ge 1150 ]; then log "data not started $x (stopping rule)"; continue; fi
    log "data start $x"
    (ulimit -v 700000; nice -n 10 ./energy5 $x fresh/e$x 22 2> /dev/null) && log "energy done $x" || { log "energy FAILED $x"; exit 1; }
    (ulimit -v 700000; nice -n 10 ./lin29 $x 2310 1024 > fresh/l$x.txt) && log "lin done $x" || { log "lin FAILED $x"; exit 1; }
    chmod a-w fresh/e$x.txt fresh/l$x.txt
done
python3 verdict29_2.py > /dev/null 2>> pipeline.log && log "verdict2 written"
log "queue2 end"
