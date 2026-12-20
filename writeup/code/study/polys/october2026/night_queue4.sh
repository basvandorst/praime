#!/bin/bash
# queue 4: waits for the running quadratic k-of-1000 job, then k-of-N targets with properly sized bodies, then the degree-5 lottery
cd /tmp/prime
while pgrep -f "run k1000_d2s" >/dev/null; do sleep 30; done
echo "$(date '+%F %T') END k1000_d2s (observed by queue4)" >> queue.log
run(){ name=$1; cap=$2; shift 2; echo "$(date '+%F %T') START $name cap=${cap}s :: $*" >> queue.log; timeout $cap ./psearch2 --threads 2 --run $name "$@" > runs/$name.out 2>&1; echo "$(date '+%F %T') END $name exit=$?" >> queue.log; }
run k200_d5s 2400 --N 200 --d 5 --mode count --mindeg --Bsup 1e8 --rms 3e7 --P1 199 --budget 66 --target 135 --report 126 --limit 31
run k100_d5m 3600 --N 100 --d 5 --mode count --mindeg --Bsup 3e7 --rms 1e7 --P1 97 --budget 16 --target 85 --report 79 --limit 30
run k100_d6m 3600 --N 100 --d 6 --mode count --mindeg --Bsup 3e7 --rms 1e7 --P1 97 --budget 17 --target 84 --report 78 --limit 30
echo "$(date '+%F %T') START lottery_d5_sup3e5 (no cap, resumable)" >> queue.log
./psearch2 --threads 2 --run lottery_d5_sup3e5 --N 59 --d 5 --Bsup 3e5 --rms 3e5 --limit 28 --report 45 > runs/lottery_d5_sup3e5.out 2>&1
echo "$(date '+%F %T') END lottery_d5_sup3e5 exit=$?" >> queue.log
echo "$(date '+%F %T') START lottery_d5_sup5e5" >> queue.log
./psearch2 --threads 2 --run lottery_d5_sup5e5 --N 59 --d 5 --Bsup 5e5 --rms 5e5 --limit 28 --report 45 > runs/lottery_d5_sup5e5.out 2>&1
echo "$(date '+%F %T') END lottery_d5_sup5e5 exit=$?" >> queue.log
echo "$(date '+%F %T') QUEUE_DONE" >> queue.log
