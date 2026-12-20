#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x20_consecutive
ulimit -v 700000
nice -n 10 src/pairs 0 1000000000 100000000 > data/known_0_1e9_b1e8.txt
nice -n 10 src/pairs 100000000000 110000000000 0 > data/known_1e11_w1e10.txt
nice -n 10 src/pairs 1000000000000 1010000000000 0 > data/known_1e12_w1e10.txt
date -u > data/known_done.txt
