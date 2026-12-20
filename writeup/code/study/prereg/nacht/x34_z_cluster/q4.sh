#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x34_z_cluster
log() { echo "$(date -u +%T) $*" >> c4/q4.log; }
for x in 600000 850000; do
  (ulimit -v 700000; nice -n 10 ./tr2 $x 2 6 30 210 > c4/t$x.txt)
  (ulimit -v 1300000; nice -n 10 ./hl29c $x 0 > c4/hl$x.txt 2>/dev/null)
  log "done $x"
done
log "q4 end"
