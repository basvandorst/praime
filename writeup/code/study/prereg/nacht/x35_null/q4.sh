#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
mkdir -p c4
log() { echo "$(date -u +%T) $*" >> c4/q4.log; }
bern() {
  x=$1; lb=$2; z0=$3; n=$4
  (ulimit -v 700000
   ZFIX=$z0 FIXSEED=0 nice -n 10 ./null35b $x - $lb $z0 1 > c4/bpin_${x}_${z0}.txt
   for s in $(seq 1 $n); do nice -n 10 ./null35b $x - $lb $z0 $s; done > c4/btr_${x}_${z0}.txt)
  log "done x=$x z0=$z0 translates=$n"
}
for z0 in 23 29 37 41 43 53 59; do bern 1048576 19 $z0 200; done
for z0 in 61 71 37 83; do bern 4194304 21 $z0 120; done
log "q4 end"
