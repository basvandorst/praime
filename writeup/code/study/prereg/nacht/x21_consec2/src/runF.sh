#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x21_consec2
ulimit -v 700000
until grep -q "gates done" logs/model.log; do sleep 2; done
echo "F start $(date -u)" >> logs/model.log
nice -n 10 src/model3 113 5 1000000000000 2000000000 29.9356042116 32.2363912819 34.5387963947 36.8413634879 39.1439467809 > data/modelF_z113_x20heights.txt
echo "F done $(date -u)" >> logs/model.log
