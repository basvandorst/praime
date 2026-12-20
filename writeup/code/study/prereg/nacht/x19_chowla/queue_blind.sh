#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x19_chowla
for x in 8388608 12000000 16777216 25000000 33554432; do
  echo "start $x $(date -u +%H:%M:%S)" >> data/blind_queue.log
  (ulimit -v 700000; exec nice -n 10 ./blind $x data/blind_$x.txt) >> data/blind_queue.log 2>&1 &
  echo $! > pid_blind_child.txt
  wait $!
  echo "done $x rc $? $(date -u +%H:%M:%S)" >> data/blind_queue.log
done
echo ALLDONE >> data/blind_queue.log
