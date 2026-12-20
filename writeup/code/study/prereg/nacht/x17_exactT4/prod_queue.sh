#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x17_exactT4
mkdir -p prod
STOP=$(date -u -d '2026-12-18 02:22:00' +%s)
for x in 536870912 480000000 430000000 380000000 340000000 300000000 268435456 230000000 200000000 160000000 134217728 120000000 100000000 67108864 33554432 30000000 20000000 16777216 10000000 8388608 4194304 2097152 1048576 524288 262144 131072 65536; do
  [ $(date -u +%s) -ge $STOP ] && break
  if [ $x -ge 300000000 ]; then lim=1300000; else lim=700000; fi
  ( ulimit -v $lim; exec nice -n 10 ./hl17 $x 1024 $((x % 1000003 + 1717)) > prod/hl17_$x.tmp 2> prod/hl17_$x.err ) &
  pid=$!
  echo $pid > prod/current_pid.txt
  while kill -0 $pid 2>/dev/null; do
    if [ $(date -u +%s) -ge $STOP ]; then kill $pid; echo "$(date -u +%T) killed $x at stop time" >> prod/queue.log; fi
    sleep 5
  done
  wait $pid && mv prod/hl17_$x.tmp prod/hl17_$x.txt && echo "$(date -u +%T) done $x" >> prod/queue.log
done
echo "$(date -u +%T) queue end" >> prod/queue.log
