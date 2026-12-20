#!/bin/bash
# Puzzle 1230 sweep, version b: prioritise the productive degrees (4,5,6), all 8 classes, N rising.
cd /tmp/prime
for N in 30 31 32 33 34 35 36 37 38; do
 for cfg in "4 3e4" "5 2e4" "6 1e4" "3 3e4"; do set -- $cfg; d=$1; B=$2
  for c in 7 11 17 19 21 23 29 33; do
   name=p1230b_N${N}_c${c}_d${d}
   echo "$(date '+%F %T') START $name" >> puzzle1230.log
   timeout 480 ./psearch2 --threads 2 --run $name --N $N --d $d --scale 40 --shift $c --Bsup $B --rms $B --limit 27 --report $N > runs/$name.out 2>&1
   h=$(grep -c HIT runs/$name/hits.txt 2>/dev/null); echo "$(date '+%F %T') END $name hits=$h" >> puzzle1230.log
   [ "$h" != "0" ] && grep HIT runs/$name/hits.txt | cut -c1-240 >> puzzle1230_hits.txt
  done
 done
done
echo "$(date '+%F %T') SWEEP_DONE" >> puzzle1230.log
