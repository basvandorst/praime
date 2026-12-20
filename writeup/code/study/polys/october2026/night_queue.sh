#!/bin/bash
# Overnight queue. Each run is checkpointed in /tmp/prime/runs/<name>/ (done.txt) and can be resumed by re-running the same command.
cd /tmp/prime
run(){ name=$1; cap=$2; shift 2; echo "$(date '+%F %T') START $name cap=${cap}s :: $*" >> queue.log; timeout $cap ./psearch2 --threads 2 --run $name "$@" > runs/$name.out 2>&1; echo "$(date '+%F %T') END $name exit=$?" >> queue.log; }
mkdir -p runs
# Q1 calibration (n-of-n, model predicts 2.2 / 24 / 22 / 141 hits)
run c_d3_n30 1200 --N 30 --d 3 --rms 1e4 --Bsup 8e4 --limit 28 --report 28
run c_d4_n30 1500 --N 30 --d 4 --rms 1e4 --Bsup 8e4 --limit 28 --report 28
run c_d5_n30 1500 --N 30 --d 5 --rms 1e4 --Bsup 8e4 --limit 28 --report 28
run c_d6_n30 1500 --N 30 --d 6 --rms 1e4 --Bsup 8e4 --limit 28 --report 28
# Q3/Q4 k-of-100 degree 5 and 6 (published 84 / 83, flagged non-optimal by Dress-Landreau)
run k100_d5 7200 --N 100 --d 5 --mode count --rms 3e7 --Bsup 2.4e8 --P1 97 --budget 16 --target 85 --report 81 --limit 31
run k100_d6 7200 --N 100 --d 6 --mode count --rms 3e7 --Bsup 2.4e8 --P1 97 --budget 17 --target 84 --report 80 --limit 31
# Q2 quadratic k-of-1000 (698/699 known, 628 cited)
run k1000_d2 7200 --N 1000 --d 2 --mode count --rms 1.3e6 --Bsup 1e7 --P1 251 --budget 230 --target 700 --report 690 --limit 28
# Q5 degree-5 k-of-200 (published 134)
run k200_d5 7200 --N 200 --d 5 --mode count --rms 1.5e8 --Bsup 1.2e9 --P1 199 --budget 66 --target 135 --report 128 --limit 32
# Q6 frontier n-of-n degree 7 (never searched), log best runs
run f_d7_n50 14400 --N 50 --d 7 --rms 1e6 --Bsup 8e6 --limit 30 --report 38
echo "$(date '+%F %T') QUEUE_DONE" >> queue.log
