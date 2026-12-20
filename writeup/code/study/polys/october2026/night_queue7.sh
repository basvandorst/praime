#!/bin/bash
cd /tmp/prime
run(){ name=$1; cap=$2; shift 2; echo "$(date '+%F %T') START $name cap=${cap}s :: $*" >> queue.log; timeout $cap ./psearch2 --threads 2 --run $name "$@" > runs/$name.out 2>&1; echo "$(date '+%F %T') END $name exit=$?" >> queue.log; }
run k1000_d5 3600 --N 1000 --d 5 --mode count --mindeg --Bsup 1.5e12 --rms 1.5e12 --P1 251 --strictP 97 --budget 200 --target 430 --report 415 --limit 33
run k1000_d6 3600 --N 1000 --d 6 --mode count --mindeg --Bsup 1.5e13 --rms 1.5e13 --P1 251 --strictP 97 --budget 200 --target 405 --report 390 --limit 33
run k500_d5 2400 --N 500 --d 5 --mode count --mindeg --Bsup 5e10 --rms 5e10 --P1 251 --strictP 61 --budget 120 --target 259 --report 250 --limit 33
run k200_d5x 2400 --N 200 --d 5 --mode count --mindeg --Bsup 5e8 --rms 5e8 --P1 199 --strictP 61 --budget 50 --target 135 --report 126 --limit 30
echo "$(date '+%F %T') START lottery_d5_sup3e5 (no cap, resumable)" >> queue.log
./psearch2 --threads 2 --run lottery_d5_sup3e5 --N 59 --d 5 --Bsup 3e5 --rms 3e5 --limit 28 --report 45 > runs/lottery_d5_sup3e5.out 2>&1
echo "$(date '+%F %T') END lottery_d5_sup3e5 exit=$?" >> queue.log
echo "$(date '+%F %T') START lottery_d5_sup5e5" >> queue.log
./psearch2 --threads 2 --run lottery_d5_sup5e5 --N 59 --d 5 --Bsup 5e5 --rms 5e5 --limit 28 --report 45 > runs/lottery_d5_sup5e5.out 2>&1
echo "$(date '+%F %T') END lottery_d5_sup5e5 exit=$?" >> queue.log
echo "$(date '+%F %T') QUEUE_DONE" >> queue.log
