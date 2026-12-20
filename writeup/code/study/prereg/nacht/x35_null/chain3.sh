#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x35_null
tail --pid=389572 -f /dev/null
./q5.sh
./q3.sh
./q4.sh
if [ "$(date -u +%H%M)" -lt 1806 ]; then ./q1x.sh; fi
