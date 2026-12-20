#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w3b_chowla
(ulimit -v 700000; nice -n 10 ./chow 26 bias bias26.txt >> test2_run.log 2>&1)
(ulimit -v 700000; nice -n 10 ./chow 28 asl 2>>test2_run.log) >> asl_test.txt
date -u >> test2_run.log; echo PART2 >> test2_run.log
