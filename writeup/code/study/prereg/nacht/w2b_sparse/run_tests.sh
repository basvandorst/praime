#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w2b_sparse
ulimit -v 700000
nice -n 10 ./fpat tri 301 700 > test_tri.txt
nice -n 10 ./fpat pent 81 88 > test_pex.txt
nice -n 10 ./fpat pentsample 301 340 1 4000 99 > test_psa.txt
python3 gen_multi.py 777 201 400 3 > test_mul1_in.txt
nice -n 10 ./fpat stdin < test_mul1_in.txt > test_mul1_out.txt
python3 gen_multi2.py 778 202 402 4 > test_mul2_in.txt
nice -n 10 ./fpat stdin < test_mul2_in.txt > test_mul2_out.txt
date -u > tests.done
