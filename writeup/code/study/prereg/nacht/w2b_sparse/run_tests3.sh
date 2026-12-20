#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w2b_sparse
ulimit -v 700000
while [ ! -f tests2.done ]; do sleep 5; done
nice -n 10 ./fpat pentsample 341 380 1 4000 101 > test_psb.txt
date -u > tests3.done
