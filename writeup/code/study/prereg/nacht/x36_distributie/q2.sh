#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x36_distributie
ulimit -v 1500000
timeout 900 nice ./win36 262144 0 128 > d2_262144.txt
timeout 300 nice ./win36 131072 0 3 > d2_131072.txt
timeout 300 nice ./win36 65536 0 3 > d2_65536.txt
date -u > d2_done.txt
