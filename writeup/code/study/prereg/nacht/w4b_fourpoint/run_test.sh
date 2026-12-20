#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w4b_fourpoint
ulimit -v 700000
W1=/home/bas/tien-experimenten/nacht/w1b_discovery/data
W2=/home/bas/tien-experimenten/nacht/w2a_twinlag/data
nice -n 10 ./ing 26 $W1/A_26.bin > test/ing_26.txt
nice -n 10 ./ing 27 $W2/A_27.bin > test/ing_27.txt
nice -n 10 ./ing 28 $W2/A_28.bin > test/ing_28.txt
nice -n 10 ./dec 26 12 $W1/A_26.bin > test/dec_26.txt
nice -n 10 ./dec 27 12 $W2/A_27.bin > test/dec_27.txt
nice -n 10 ./dec 28 13 $W2/A_28.bin > test/dec_28.txt
date -u > test/DONE
