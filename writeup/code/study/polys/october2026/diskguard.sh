#!/bin/bash
# stop all psearch2 runs if the RAM-backed /tmp exceeds 1.2 GB
while true; do u=$(df --output=used -m /tmp | tail -1 | tr -d ' '); if [ "$u" -gt 1200 ]; then echo "$(date '+%F %T') DISKGUARD: /tmp at ${u}MB, killing searches" >> /tmp/prime/queue.log; for p in $(pgrep -f 'psearch2 --thread[s]'); do kill $p; done; fi; sleep 30; done
