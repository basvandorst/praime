#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w2b_sparse
ulimit -v 700000
while [ ! -f tests.done ]; do sleep 5; done
python3 gen_fixedg_test.py > test_fg_in.txt
nice -n 10 ./fpat stdin < test_fg_in.txt > test_fg_out.txt
for w in 5 7 9 15; do
  python3 gen_w.py 9$w 200 300 1000 $w > test_w${w}_in.txt
  nice -n 10 ./fpat stdin < test_w${w}_in.txt > test_w${w}_out.txt
done
date -u > tests2.done
