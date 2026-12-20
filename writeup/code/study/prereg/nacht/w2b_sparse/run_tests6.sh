#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w2b_sparse
ulimit -v 700000
while [ ! -f tests5.done ]; do sleep 5; done
python3 gen_hset_test.py > test_hs_in.txt
nice -n 10 ./fpat stdin < test_hs_in.txt > test_hs_out.txt
date -u > tests6.done
