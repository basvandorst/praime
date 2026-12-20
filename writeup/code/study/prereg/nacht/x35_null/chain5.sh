#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
tail --pid=395862 -f /dev/null
./q6.sh
./q7.sh
./q3.sh
if [ "$(date -u +%H%M)" -lt 1812 ]; then ./q4.sh; fi
