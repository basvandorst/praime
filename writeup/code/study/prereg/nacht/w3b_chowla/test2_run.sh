#!/bin/bash
cd /home/bas/tien-experimenten/nacht/w3b_chowla
date -u > test2_run.log
for n in 23 24 25; do (ulimit -v 700000; nice -n 10 ./chow $n bias bias$n.txt >> test2_run.log 2>&1); done
for n in 24 26; do (ulimit -v 700000; nice -n 10 ./chow $n asl 2>/dev/null) >> asl_test.txt; done
date -u >> test2_run.log; echo PART1 >> test2_run.log
