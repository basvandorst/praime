#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x19_chowla
for x in 67108864 134217728 268435456; do
  for s in 0 1; do
    fam=mu; [ $s = 1 ] && fam=lam
    echo "start $x $fam $(date -u +%H:%M:%S)" >> data/b2_queue.log
    (ulimit -v 700000; exec nice -n 10 ./big $x $s data/b2_${fam}_$x.txt 24) >> data/b2_queue.log 2>&1 &
    echo $! > pid_b2_child.txt
    wait $!
    echo "done $x $fam rc $? $(date -u +%H:%M:%S)" >> data/b2_queue.log
  done
done
echo ALLDONE >> data/b2_queue.log
