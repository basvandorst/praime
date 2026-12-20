#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w8b_linnik
ulimit -v 700000
/usr/bin/time -f "irr D=18 sample %es %MKB" nice -n 10 ./linnik2 28 18 irrsample 400 18 > test2/irr_18.txt 2>> test2/log.txt
/usr/bin/time -f "irr D=17 %es %MKB" nice -n 10 ./linnik2 27 17 irr > test2/irr_17.txt 2>> test2/log.txt
echo DONE >> test2/log.txt
