#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
mkdir -p c6
log() { echo "$(date -u +%T) $*" >> c6/q6.log; }
(ulimit -v 1300000; LOGW=1 ZT=31 nice -n 10 ./hl29zl 262144 0 > c6/hl_262144_31.txt 2>/dev/null)
log "engine done"
(ulimit -v 700000; for s in $(seq 1 1500); do ZPIN=31 PMODE=L ZFIX=31 FIXSEED=$s nice -n 10 ./null35b 262144 - 17 31 $s; done > c6/r_262144_31.txt)
log "q6 end"
