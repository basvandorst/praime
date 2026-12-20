#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x17_exactT4
ulimit -v 700000
for x in 131072 262144 524288; do
  DUMP=dump_ex$x.txt nice -n 10 ./hl17x $x 0 > ex$x.txt
  echo "$(date -u +%T) exact $x" >> run.log
done
for x in 65536 131072 262144 524288; do
  for s in $(seq 1 60); do
    nice -n 10 ./hl7 $x 2048 $((s+5000)) 2>/dev/null | grep -E '^d4_(est|se|strat|strat_se) ' | tr '\n' ' ' | sed "s/^/$x $s /" >> seeds.txt
    echo >> seeds.txt
  done
  echo "$(date -u +%T) seeds $x" >> run.log
done
