#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
mkdir -p c8
log() { echo "$(date -u +%T) $*" >> c8/q8.log; }
cells() {
  x=$1; lb=$2; z0=$3; n=$4
  (ulimit -v 700000
   CELLS=1 SELF=1 WL=2310 ZFIX=$z0 FIXSEED=0 nice -n 10 ./null35e $x - $lb $z0 1 > c8/pin_${x}_${z0}.txt
   for s in $(seq 1 $n); do CELLS=1 SELF=1 WL=2310 nice -n 10 ./null35e $x - $lb $z0 $s; done > c8/tr_${x}_${z0}.txt)
  log "done x=$x z0=$z0 translates=$n"
}
cells 262144 17 101 200
cells 1048576 19 101 120
cells 1048576 19 151 120
log "q8 end"
