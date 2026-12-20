#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x34_z_cluster
log() { echo "$(date -u +%T) $*" >> c2/q2.log; }
for x in 32768 46340 65536 92682 185364 370728; do
  (ulimit -v 700000; nice -n 10 ./energy5 $x c2/e$x 14 2>/dev/null)
  (ulimit -v 700000; nice -n 10 ./lin29 $x 2310 1024 > c2/l$x.txt)
  (ulimit -v 700000; nice -n 10 ./tr $x 2 6 30 210 2310 > c2/t$x.txt)
  (ulimit -v 1300000; nice -n 10 ./hl29 $x 0 > c2/hl$x.txt 2>/dev/null)
  log "done exact $x"
done
for x in 131072 262144; do
  (ulimit -v 700000; nice -n 10 ./tr $x 2 6 30 210 2310 > c2/t$x.txt)
  log "done tr $x"
done
for x in 24000000 34000000 48000000; do
  (ulimit -v 700000; nice -n 10 ./energy5 $x c2/e$x 22 2>/dev/null)
  (ulimit -v 700000; nice -n 10 ./lin29 $x 2310 1024 > c2/l$x.txt)
  (ulimit -v 1300000; nice -n 10 ./hl29 $x 2048 $((x % 1000003 + 3434)) > c2/hl$x.txt 2>/dev/null)
  log "done mc $x"
done
log "q2 end"
