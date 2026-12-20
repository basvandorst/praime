#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w3b_chowla
date -u > test_run.log
./run_eval.sh "23 24 25" > eval_test.txt 2>>test_run.log
(ulimit -v 700000; nice -n 10 python3 sclass.py 23,24,25 > sclass_test.txt 2>>test_run.log)
rm -f zt/Lz_23.bin zt/Lz_24.bin zt/Lz_25.bin
(ulimit -v 700000; nice -n 10 ./chow 26 z zt/Cz_26.bin 2>&1 | grep -v summu) >> eval_test.txt
./cross 24 26 7 C >> eval_test.txt; ./cross 24 26 6 C >> eval_test.txt; ./cross 25 26 2 C >> eval_test.txt; ./cross 23 26 11 C >> eval_test.txt
(ulimit -v 700000; nice -n 10 python3 sclass.py 26 >> sclass_test.txt 2>>test_run.log)
date -u >> test_run.log
echo FULLDONE >> test_run.log
(ulimit -v 700000; nice -n 10 ./chow 27 pair hlist_27.txt > samp_27.txt 2>>test_run.log)
date -u >> test_run.log
echo ALLDONE >> test_run.log
