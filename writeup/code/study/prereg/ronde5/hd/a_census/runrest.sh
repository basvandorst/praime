#!/bin/bash
cd /home/bas/tien-experimenten/ronde5/hd/a_census
ulimit -v 700000
for e in 14 15 16; do
  /usr/bin/time -f "%es %MKB" nice -n 10 ./hd2 $e lift r${e}_lift > r${e}_lift.log 2>&1
done
/usr/bin/time -f "%es %MKB" nice -n 10 ./hd2 14 minus1 r14_minus1 > r14_minus1.log 2>&1
for e in 14 15 16; do
  /usr/bin/time -f "%es %MKB" nice -n 10 ./hd2 $e sample r${e}_sample 25000 > r${e}_sample.log 2>&1
done
/usr/bin/time -f "%es %MKB" nice -n 10 ./hd2 16 minus1 r16_minus1 > r16_minus1.log 2>&1
