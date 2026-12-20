#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w2b_sparse
ulimit -v 700000
while [ ! -f tests4.done ]; do sleep 5; done
python3 gen_fixedg_test2.py > test_fg2_in.txt
nice -n 10 ./fpat stdin < test_fg2_in.txt > test_fg2_out.txt
date -u > tests5.done
