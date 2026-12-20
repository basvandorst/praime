#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x29_cbands
log() { echo "$(date -u +%T) $*" >> cal/cal.log; }
for x in 1048576 1482880 2097152 2965824 4194304 5931648 8388608 11863296 16777216; do
  (ulimit -v 700000; nice -n 10 ./energy5 $x cal/e$x 20 2>/dev/null)
  (ulimit -v 700000; nice -n 10 ./lin29 $x 2310 1024 > cal/l$x.txt)
  (ulimit -v 1300000; nice -n 10 ./hl29 $x 2048 $((x % 1000003 + 2929)) > cal/hl$x.txt 2>/dev/null)
  log "done $x"
done
for x in 131072 262144; do
  (ulimit -v 1300000; nice -n 10 ./hl29 $x 0 > cal/hlex$x.txt 2>/dev/null)
  for s in $(seq 1 20); do (ulimit -v 1300000; nice -n 10 ./hl29 $x 1024 $((s*7919+x)) > cal/hls${x}_$s.txt 2>/dev/null); done
  (ulimit -v 700000; nice -n 10 ./energy5 $x cal/e$x 14 2>/dev/null)
  (ulimit -v 700000; nice -n 10 ./lin29 $x 2310 1024 > cal/l$x.txt)
  log "done exact $x"
done
log "cal end"
