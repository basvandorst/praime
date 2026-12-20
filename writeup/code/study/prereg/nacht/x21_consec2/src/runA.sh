#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x21_consec2
ulimit -v 700000
echo "A start $(date -u)" >> logs/model.log
nice -n 10 src/model3 71 5 1000000000000 2000000000 29.9356042116 32.2363912819 34.5387963947 36.8413634879 39.1439467809 > data/modelA_z71_x20heights.txt
echo "A done $(date -u)" >> logs/model.log
