#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x34_z_cluster
log() { echo "$(date -u +%T) $*" >> c3/q3.log; }
for x in 40000 56000 80000 112000 160000 224000 320000 448000; do
  (ulimit -v 700000; nice -n 10 ./tr2 $x 2 6 30 210 > c3/t$x.txt)
  (ulimit -v 1300000; nice -n 10 ./hl29c $x 0 > c3/hl$x.txt 2>/dev/null)
  log "done $x"
done
log "q3 end"
