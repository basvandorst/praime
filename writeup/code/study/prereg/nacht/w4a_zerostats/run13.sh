#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w4a_zerostats
ulimit -v 700000
nice -n 10 ./zsp 13 13 test13p.txt 1 > run13p.log 2>&1
nice -n 10 ./zsp 13 13 test13c.txt 2 > run13c.log 2>&1
