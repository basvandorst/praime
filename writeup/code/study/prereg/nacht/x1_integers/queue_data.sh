#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x1_integers
./run.sh ./energy 4194304 blind/gate22
for k in 23 24 25; do ./run.sh ./energy $((1<<k)) blind/e$k; done
