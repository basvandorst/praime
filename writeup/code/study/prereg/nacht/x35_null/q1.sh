#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
mkdir -p c1
log() { echo "$(date -u +%T) $*" >> c1/q1.log; }
zmain() { case $1 in 131072) echo 719;; 262144) echo 1061;; 524288) echo 1579;; 1048576) echo 2351;; 4194304) echo 5153;; 8388608) echo 7621;; esac; }
lb() { case $1 in 131072) echo 16;; 262144) echo 17;; 524288) echo 18;; 1048576) echo 19;; 4194304) echo 21;; 8388608) echo 21;; esac; }
real() {
  x=$1; z=$2; n=$3; d=c1/r_${x}_${z}; mkdir -p $d
  (ulimit -v 700000; for s in $(seq 1 $n); do nice -n 10 ./null35 $x $d/s$s $(lb $x) $z $s; done)
  log "realisations done x=$x z=$z n=$n"
}
for x in 131072 262144 524288; do
  z=$(zmain $x)
  (ulimit -v 1300000; ZT=$z nice -n 10 ./hl29z $x 0 > c1/hlex_${x}_${z}.txt 2>/dev/null)
  log "exact engine done x=$x z=$z"
  real $x $z 1000
done
for x in 1048576 4194304; do
  z=$(zmain $x)
  for s in 1 2 3 4 5 6 7 8; do
    (ulimit -v 1300000; ZT=$z nice -n 10 ./hl29z $x 2048 $((x % 1000003 + 3500 + 7919 * s)) > c1/hlmc_${x}_${z}_$s.txt 2>/dev/null)
  done
  log "mc engine done x=$x z=$z"
done
real 1048576 2351 1000
real 4194304 5153 600
for s in 1 2 3 4 5 6 7 8; do
  (ulimit -v 1300000; ZT=1061 nice -n 10 ./hl29z 262144 2048 $((262144 % 1000003 + 3500 + 7919 * s)) > c1/hlmc_262144_1061_$s.txt 2>/dev/null)
done
log "P2 mc engine at 262144 done"
log "q1 core end"
(ulimit -v 1300000; ZT=31 nice -n 10 ./hl29z 262144 0 > c1/hlex_262144_31.txt 2>/dev/null)
real 262144 31 300
for s in 1 2 3 4 5 6 7 8; do
  (ulimit -v 1300000; ZT=31 nice -n 10 ./hl29z 4194304 2048 $((4194304 % 1000003 + 3500 + 7919 * s)) > c1/hlmc_4194304_31_$s.txt 2>/dev/null)
done
real 4194304 31 300
log "small z end"
for s in 1 2 3 4 5 6 7 8; do
  (ulimit -v 1300000; ZT=7621 nice -n 10 ./hl29z 8388608 2048 $((8388608 % 1000003 + 3500 + 7919 * s)) > c1/hlmc_8388608_7621_$s.txt 2>/dev/null)
done
real 8388608 7621 300
log "q1 end"
