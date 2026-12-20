#!/bin/bash
cd /tmp/prime
timeout 75 ./psearch2 --N 59 --d 6 --Bsup 4e7 --rms 1e7 --limit 28 --threads 2 --report 30 --run bench2_d6 > bench2_d6.out 2>&1
timeout 1500 ./psearch2 --N 100 --d 2 --Bsup 5e5 --rms 2.5e5 --limit 28 --threads 2 --mode count --report 80 --target 90 --run t_count100 > t_count100.out 2>&1
echo TESTS_DONE >> t_count100.out
