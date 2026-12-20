#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
mkdir -p c5
log() { echo "$(date -u +%T) $*" >> c5/q5.log; }
wlev() {
  x=$1; lb=$2; z0=$3; n=$4
  (ulimit -v 700000
   WL=2,210,2310 ZFIX=$z0 FIXSEED=0 nice -n 10 ./null35c $x - $lb $z0 1 > c5/wpin_${x}_${z0}.txt
   for s in $(seq 1 $n); do WL=2,210,2310 nice -n 10 ./null35c $x - $lb $z0 $s; done > c5/wtr_${x}_${z0}.txt)
  log "done x=$x z0=$z0 translates=$n"
}
for z0 in 19 31 47 61 101; do wlev 262144 17 $z0 200; done
for z0 in 31 41 47 61 101; do wlev 1048576 19 $z0 100; done
for z0 in 47 71; do wlev 4194304 21 $z0 60; done
log "q5 end"
