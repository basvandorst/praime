#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w8b_linnik
ulimit -v 700000
for D in 13 14 15 16; do
  /usr/bin/time -f "irr D=$D %es %MKB" nice -n 10 ./linnik 27 $D irr > test/irr_$D.txt 2>> test/log.txt
  /usr/bin/time -f "comp D=$D %es %MKB" nice -n 10 ./linnik 27 $D comp 60 $D > test/comp_$D.txt 2>> test/log.txt
done
echo DONE >> test/log.txt
