#!/bin/bash
cd /tmp/prime
run(){ name=$1; cap=$2; shift 2; echo "$(date '+%F %T') START $name cap=${cap}s :: $*" >> queue.log; timeout $cap ./psearch2 --threads 2 --run $name "$@" > runs/$name.out 2>&1; echo "$(date '+%F %T') END $name exit=$?" >> queue.log; }
run k100_d5s 2400 --N 100 --d 5 --mode count --mindeg --Bsup 2e6 --rms 2e6 --P1 97 --budget 16 --target 85 --report 79 --limit 28
run k100_d6s 2400 --N 100 --d 6 --mode count --mindeg --Bsup 2e6 --rms 2e6 --P1 97 --budget 17 --target 84 --report 78 --limit 28
run k1000_d2s 3600 --N 1000 --d 2 --mode count --mindeg --Bsup 2e6 --rms 2e6 --P1 251 --budget 230 --target 700 --report 685 --limit 28
run k200_d5s 2400 --N 200 --d 5 --mode count --mindeg --Bsup 1e7 --rms 1e7 --P1 199 --budget 66 --target 135 --report 126 --limit 30
echo "$(date '+%F %T') START lottery_d5_sup3e5 (no cap, resumable)" >> queue.log
./psearch2 --threads 2 --run lottery_d5_sup3e5 --N 59 --d 5 --Bsup 3e5 --rms 3e5 --limit 28 --report 45 > runs/lottery_d5_sup3e5.out 2>&1
echo "$(date '+%F %T') END lottery_d5_sup3e5 exit=$?" >> queue.log
echo "$(date '+%F %T') START lottery_d5_sup5e5" >> queue.log
./psearch2 --threads 2 --run lottery_d5_sup5e5 --N 59 --d 5 --Bsup 5e5 --rms 5e5 --limit 28 --report 45 > runs/lottery_d5_sup5e5.out 2>&1
echo "$(date '+%F %T') END lottery_d5_sup5e5 exit=$?" >> queue.log
echo "$(date '+%F %T') QUEUE_DONE" >> queue.log
