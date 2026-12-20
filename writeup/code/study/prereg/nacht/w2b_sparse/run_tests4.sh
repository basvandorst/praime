#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w2b_sparse
ulimit -v 700000
while [ ! -f tests3.done ]; do sleep 5; done
python3 gen_multi.py 4242 500 1000 1 > test_pl1_in.txt
nice -n 10 ./fpat stdin < test_pl1_in.txt > test_pl1_out.txt
python3 gen_multi2.py 4243 502 1002 1 > test_pl2_in.txt
nice -n 10 ./fpat stdin < test_pl2_in.txt > test_pl2_out.txt
nice -n 10 ./fpat tri 701 1000 > test_tri2.txt
date -u > tests4.done
