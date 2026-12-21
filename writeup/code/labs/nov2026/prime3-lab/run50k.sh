#!/bin/bash
cd ~/scratch/prime3-lab
OUT=$1; : > $OUT
for m in ratchet accel slip pattern fib double flip finder pascal duo tri wil luc np ec ch n2 sq sf cnt inh rc; do
  timeout 170 nice node tperf.js $PWD/prime3.html "[{\"q\":\"v=$m&n=50000&t=50000\",\"len\":60}]" >> $OUT 2>&1 || echo "$m KILLED_AFTER_170s" >> $OUT
  pkill -f 'remote-debugging-por[t]'
done
echo DONE >> $OUT
