#!/bin/bash
# Puzzle 1230 sweep c: (1) all-positive runs of 30+ (unambiguous), degrees 2,4,5; (2) then longer |P| runs.
cd /tmp/prime
LOG=puzzle1230.log
go(){ name=$1; cap=$2; shift 2; echo "$(date '+%F %T') START $name" >> $LOG; timeout $cap ./psearch2 --threads 2 --run $name "$@" > runs/$name.out 2>&1; h=$(grep -c HIT runs/$name/hits.txt 2>/dev/null); echo "$(date '+%F %T') END $name hits=$h" >> $LOG; [ "$h" != "0" ] && grep HIT runs/$name/hits.txt | cut -c1-240 >> puzzle1230_hits.txt; }
for N in 30 31 32; do for cfg in "2 1e5 600" "4 3e4 480" "5 2e4 480"; do set -- $cfg; for c in 7 11 17 19 21 23 29 33; do
  go p1230pos_N${N}_c${c}_d$1 $3 --N $N --d $1 --scale 40 --shift $c --Bsup $2 --rms $2 --limit 27 --report $N --positive; done; done; done
for N in 32 33 34 35; do for cfg in "2 1e5 600" "4 3e4 480" "5 2e4 480"; do set -- $cfg; for c in 7 11 17 19 21 23 29 33; do
  go p1230_N${N}_c${c}_d$1 $3 --N $N --d $1 --scale 40 --shift $c --Bsup $2 --rms $2 --limit 27 --report $N; done; done; done
echo "$(date '+%F %T') SWEEP_DONE" >> $LOG
