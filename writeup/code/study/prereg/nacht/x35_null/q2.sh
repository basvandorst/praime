#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
mkdir -p c2
log() { echo "$(date -u +%T) $*" >> c2/q2.log; }
bern() {
  x=$1; lb=$2; z0=$3; n=$4
  (ulimit -v 700000
   ZFIX=$z0 FIXSEED=0 nice -n 10 ./null35b $x - $lb $z0 1 > c2/bpin_${x}_${z0}.txt
   for s in $(seq 1 $n); do nice -n 10 ./null35b $x - $lb $z0 $s; done > c2/btr_${x}_${z0}.txt)
  log "bernoulli hybrid done x=$x z0=$z0 translates=$n"
}
for z0 in 13 19 31 47 61 101; do bern 262144 17 $z0 200; done
for z0 in 13 19 31 47 61 101; do bern 1048576 19 $z0 200; done
for z0 in 13 31 47 101; do bern 4194304 21 $z0 120; done
log "q2 part A end"
hyb() {
  x=$1; z=$2; lb=$3; z0=$4; npin=$5; T=$6; m=$7
  (ulimit -v 700000
   for s in $(seq 1 $npin); do ZFIX=$z0 FIXSEED=0 nice -n 10 ./null35b $x - $lb $z $s; done > c2/pin_${x}_${z0}.txt
   for t in $(seq 1 $T); do for i in $(seq 1 $m); do echo -n "$t "; ZFIX=$z0 FIXSEED=$t nice -n 10 ./null35b $x - $lb $z $((5000 + (t - 1) * m + i)); done; done > c2/tr_${x}_${z0}.txt)
  log "sieve hybrid done x=$x z0=$z0 pinned=$npin translates=${T}x$m"
}
hyb 1048576 2351 19 31 600 30 40
log "q2 end"
