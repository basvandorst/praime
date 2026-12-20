#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x20_consecutive
ulimit -v 700000
H=$(cat src/heights.txt)
nice -n 10 src/model 23 1 $H > data/model_z23.txt
date -u > data/model_z23_done.txt
