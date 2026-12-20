#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w4a_zerostats
ulimit -v 700000
nice -n 10 ./zsp3 14 14 test14p.txt 1 12 > run14p.log 2>&1
