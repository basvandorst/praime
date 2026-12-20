#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x34_z_cluster
log() { echo "$(date -u +%T) $*" >> c5/q5.log; }
for x in 70000000 100000000; do
  (ulimit -v 700000; nice -n 10 ./energy5 $x c5/e$x 22 2>/dev/null)
  (ulimit -v 700000; nice -n 10 ./lin29 $x 2310 1024 > c5/l$x.txt)
  (ulimit -v 1300000; nice -n 10 ./hl29 $x 2048 $((x % 1000003 + 3434)) > c5/hl$x.txt 2>/dev/null)
  log "done mc $x"
done
log "q5 end"
