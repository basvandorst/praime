#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w8b_linnik
ulimit -v 700000
/usr/bin/time -f "maps D=18 sample %es %MKB" nice -n 10 ./linnik3c 28 18 irrsample 300 4242 > test3/maps_18.txt 2>> test3/log.txt
/usr/bin/time -f "maps D=16 %es %MKB" nice -n 10 ./linnik3c 27 16 irr > test3/maps_16.txt 2>> test3/log.txt
echo DONE >> test3/log.txt
