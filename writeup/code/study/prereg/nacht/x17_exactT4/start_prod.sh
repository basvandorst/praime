#!/bin/bash
cd /home/bas/tien-experimenten/nacht/x17_exactT4
while kill -0 $(cat pid_run_val.txt) 2>/dev/null; do sleep 3; done
exec ./prod_queue.sh
