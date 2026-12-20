#!/bin/bash
# Prime Puzzles 1230: longest run of consecutive distinct primes P(n) with even period of 1/p. Record listed: 29.
# Family: value = 40*Q(x) + c with c in classes where 10 is a quadratic non-residue -> period automatically even.
cd /tmp/prime
for N in 30 31 32 33 34 35 36; do
 for c in 7 11 17 19 21 23 29 33; do
  for cfg in "2 1e5" "3 1e5" "4 3e4"; do set -- $cfg; d=$1; B=$2
   name=p1230_N${N}_c${c}_d${d}
   echo "$(date '+%F %T') START $name" >> puzzle1230.log
   timeout 900 ./psearch2 --threads 2 --run $name --N $N --d $d --scale 40 --shift $c --Bsup $B --rms $B --limit 27 --report $N > runs/$name.out 2>&1
   h=$(grep -c HIT runs/$name/hits.txt 2>/dev/null); echo "$(date '+%F %T') END $name hits=$h" >> puzzle1230.log
   [ "$h" != "0" ] && grep HIT runs/$name/hits.txt | cut -c1-200 >> puzzle1230_hits.txt
  done
 done
done
echo "$(date '+%F %T') SWEEP_DONE" >> puzzle1230.log
