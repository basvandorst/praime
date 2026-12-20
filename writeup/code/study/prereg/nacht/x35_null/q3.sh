#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
mkdir -p c3
log() { echo "$(date -u +%T) $*" >> c3/q3.log; }
one() {
  x=$1; lb=$2; z=$3
  (ulimit -v 1300000; ZT=$z nice -n 10 ./hl29z $x 0 > c3/hlex_${x}_${z}.txt 2>/dev/null)
  (ulimit -v 700000; nice -n 10 ./null35b $x - $lb $z 1 > c3/hl2_${x}_${z}.txt)
  log "done x=$x z=$z"
}
(ulimit -v 700000; nice -n 10 ./null35b 131072 - 16 719 1 > c3/hl2_131072_719.txt; nice -n 10 ./null35b 262144 - 17 1061 1 > c3/hl2_262144_1061.txt; nice -n 10 ./null35b 131072 - 16 10000000 1 > c3/hl2_131072_inf.txt; nice -n 10 ./null35b 262144 - 17 10000000 1 > c3/hl2_262144_inf.txt)
for z in 2879 11519 65521; do one 131072 16 $z; done
for z in 4243 16001 131071; do one 262144 17 $z; done
log "q3 end"
# part B: X34's hl3 (brute-force HL value of sum L_W^2), product cut at z, W = 2, 210, 2310
h3() {
  x=$1; z=$2; W=$3; doB=$4
  if [ "$z" = "inf" ]; then (ulimit -v 700000; nice -n 10 ./hl3z $x $W $doB > c3/h3_${x}_${W}_inf_$doB.txt); else (ulimit -v 700000; ZT=$z nice -n 10 ./hl3z $x $W $doB > c3/h3_${x}_${W}_${z}_$doB.txt); fi
}
for xz in "8192 149" "16384 223"; do
  set -- $xz; x=$1; z=$2
  (ulimit -v 700000; ZT=$z nice -n 10 ./hl29z $x 0 > c3/hlex_${x}_${z}.txt 2>/dev/null; ZT=$((x / 2 - 1)) nice -n 10 ./hl29z $x 0 > c3/hlex_${x}_big.txt 2>/dev/null; nice -n 10 ./hl29z $x 0 > c3/hlex_${x}_full.txt 2>/dev/null)
  for W in 2 210 2310; do h3 $x $z $W 0; h3 $x inf $W 0; done
  log "hl3z A done x=$x"
done
h3 8192 149 210 1; h3 8192 inf 210 1
log "hl3z B done x=8192 W=210"
log "q3 part B end"
