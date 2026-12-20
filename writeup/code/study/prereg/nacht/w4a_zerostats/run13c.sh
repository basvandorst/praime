#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w4a_zerostats
ulimit -v 700000
nice -n 10 ./zsp3 13 13 test13c.txt 2 4 > run13c.log 2>&1
