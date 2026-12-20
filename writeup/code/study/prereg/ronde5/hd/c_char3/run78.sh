#!/bin/bash
cd /home/bas/tien-experimenten/ronde5/hd/c_char3
ulimit -v 700000
for e in 7 8; do /usr/bin/time -f "e=$e %es %MKB" nice -n 10 ./lq 3 $e 1.0 rat3_$e.txt > out3_$e.txt 2>>time.log; done
for e in 2 3 4 5; do /usr/bin/time -f "q5 e=$e %es %MKB" nice -n 10 ./lq 5 $e 1.0 rat5_$e.txt > out5_$e.txt 2>>time.log; done
