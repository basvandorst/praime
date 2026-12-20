#!/bin/bash
cd /home/bas/tien-experimenten/ronde5/hd/a_census
ulimit -v 700000
/usr/bin/time -f "%es %MKB" nice -n 10 ./hd2 13 all r13 > r13.log 2>&1
