#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x15_denoise
log() { echo "$(date -u +%T) $*" >> pipeline.log; }
seed() { case $1 in 120000000) echo 501;; 160000000) echo 502;; 200000000) echo 503;; 230000000) echo 504;; esac; }
reg() {
    x=$1
    python3 mkpred15.py $x > /dev/null || { log "pred FAILED $x"; exit 1; }
    sha256sum PRED_$x.json > PRED_$x.sha256
    chmod a-w PRED_$x.json
    log "registered $x"
}
data() {
    x=$1
    log "data start $x"
    (ulimit -v 700000; nice -n 10 ./energy5 $x data/e$x 22 2> data/e$x.err) && log "energy done $x" || { log "energy FAILED $x"; exit 1; }
    (ulimit -v 700000; nice -n 10 ./lin $x 2310 1024 > data/l${x}_2310.txt) && log "lin done $x" || { log "lin FAILED $x"; exit 1; }
}
while kill -0 261357 2>/dev/null; do sleep 5; done
grep -q d4_se hl/hl120000000.tmp || { log "hl 120000000 incomplete"; exit 1; }
mv hl/hl120000000.tmp hl/hl120000000.txt
sha256sum hl/hl120000000.txt > hl/hl120000000.sha256
log "hl done 120000000"
reg 120000000
data 120000000
for x in 160000000 200000000 230000000; do
    if [ $(date -u +%H%M) -ge 2350 ] || [ $(date -u +%H) -lt 12 ]; then log "not started $x (stopping rule)"; continue; fi
    log "hl start $x"
    (ulimit -v 700000; nice -n 10 ./hl7 $x 2048 $(seed $x) > hl/hl$x.tmp 2> hl/hl$x.err) || { log "hl FAILED $x"; exit 1; }
    mv hl/hl$x.tmp hl/hl$x.txt
    sha256sum hl/hl$x.txt > hl/hl$x.sha256
    log "hl done $x"
    reg $x
    data $x
done
python3 verdict15b.py > /dev/null && log "verdict written"
log "all"
