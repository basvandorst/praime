#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
mkdir -p c7
log() { echo "$(date -u +%T) $*" >> c7/q7.log; }
wlev() {
  x=$1; lb=$2; z0=$3; n=$4
  (ulimit -v 700000
   WL=2,210,2310 ZFIX=$z0 FIXSEED=0 nice -n 10 ./null35c $x - $lb $z0 1 > c7/wpin_${x}_${z0}.txt
   for s in $(seq 1 $n); do WL=2,210,2310 nice -n 10 ./null35c $x - $lb $z0 $s; done > c7/wtr_${x}_${z0}.txt)
  log "done x=$x z0=$z0 translates=$n"
}
for z0 in 151 211 307 509; do wlev 262144 17 $z0 100; done
for z0 in 151 211; do wlev 1048576 19 $z0 80; done
log "q7 end"
