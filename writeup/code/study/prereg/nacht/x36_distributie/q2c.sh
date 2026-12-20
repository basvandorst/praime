#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x36_distributie
ulimit -v 1500000
timeout 600 nice ./win36 262144 1024 1087 > d2c_262144.txt
date -u > d2c_done.txt
